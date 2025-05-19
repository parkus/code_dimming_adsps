#%% setup
from astropy.io import fits
from astropy import table
from astropy import time
from astropy import units as u
from datetime import datetime, timedelta
from tqdm import tqdm
from pathlib import Path

i202, i203 = 7, 43

data_dir= Path('../data')
start_date = '2010-05-01'
end_date = '2014-05-26'

start_dt = datetime.strptime(start_date, "%Y-%m-%d")
end_dt = datetime.strptime(end_date, "%Y-%m-%d")
delta = timedelta(days=1)

dates = []
current_dt = start_dt
while current_dt <= end_dt:
    dates.append(current_dt)
    current_dt += delta


#%% run
data = dict(t=[],
            f_202=[],
            f_203=[],
            flags=[],
            sc_flags=[])
for date in tqdm(dates):
    year = date.strftime("%Y")
    doy = date.strftime("%j")  # Day of year as 3-digit string

    filename = f'EVL_L2B_{year}{doy}_008_01.fit.gz'
    path_eve = data_dir / 'eve_level2b_lightcurves' / filename

    if not path_eve.exists():
        print(f'{filename} not found.')
        continue

    h = fits.open(path_eve)
    assert all(h[1].data['NAME'][i] == 'Fe XIII' for i in (i202, i203))
    _sod, f_lines, _flags, _sc_flags = [h[6].data[s] for s in ['sod', 'line_irradiance', 'flags', 'sc_flags']]
    _f_202, _f_203 = f_lines.T[[i202,i203]]
    _t = time.Time(date) + _sod*u.s
    data['t'].extend(_t.mjd)
    data['f_202'].extend(_f_202)
    data['f_203'].extend(_f_203)
    data['flags'].extend(_flags)
    data['sc_flags'].extend(_sc_flags)


#%% save as compressed fits

tbl = table.Table(data)
filename = 'eve_l2b_fe13_merged.fits.gz'
tbl.write(data_dir / filename)