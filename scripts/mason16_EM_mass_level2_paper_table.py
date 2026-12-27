#%% imports

# you must allow for interactive plots or the ChiantiPy G interpolation will fail
%matplotlib qt 

from datetime import timedelta
from pathlib import Path

import numpy as np
from matplotlib import pyplot as plt
from astropy.io import fits
from astropy import table
from astropy import units as u
import ChiantiPy.core as ch
from scipy import interpolate

from utils import days_in_window, event_sheet_duplicates, event_sheet_times, preflare_sod_window


#%% constants

data = Path('../data')
output = Path('output')
mu = 1.24 * u.u
d = 1 * u.AU


#%% parse mason16 event table

path_mason = data / 'mason_2016_list.txt'
names = 'num,date,time,location,goes,depth,slope,mass,speed,null'.split(',')
mason_paper_table = table.Table.read(path_mason, format='ascii.tab', header_start=None, data_start=5, data_end=-1,
                         fill_values=[('cdots', '0')], names=names)
mason_paper_table.remove_column('null')

# adopted times from the Event Details sheet; 'date' and 'time' stay as listed in M16
mason_paper_table['time obj'] = event_sheet_times(mason_paper_table['num'])

name_unit_pairs = (('depth', '%'), ('slope', '% s-1'), ('mass', 'g'), ('speed', 'km s-1'))
for name, unit in name_unit_pairs:
    mason_paper_table[name].unit = u.Unit(unit)


#%% parse table of lc data

path_all_depths = data / 'two-two-week-period-irradiance-data.csv'
mason_all_depths = table.Table.read(path_all_depths)

mason = table.join(mason_paper_table, mason_all_depths, keys_left='num', keys_right='event_num')


#%% set up chianti for density interpolation

path_n = data / 'fe13_202.04_203.83_density_curve.ecsv'
ntbl = table.Table.read(path_n)
plt.figure()
plt.semilogy(ntbl['log(ne)'], ntbl['ratio'])
plt.xlabel('log(ne)')
plt.ylabel('ratio')
plt.title('Fe XIII 202/203 Density-sensitive Pair')
logn_interp = interpolate.interp1d(ntbl['ratio'][::-1], ntbl['log(ne)'][::-1])


#%% set up G interpolation

plt.figure()
line = ch.ion('fe_13', temperature=10 ** 6.3, eDensity=10**ntbl['log(ne)'])
line.gofnt(wvlRange=[202, 203], top=1)
G = line.Gofnt['gofnt']
G_interp = interpolate.interp1d(ntbl['log(ne)'], G)

#%% a little more setup

i202, i203 = 7, 43

def load_eve_lines(event_time, sod0, sod1):
    """EVE line fluxes from the daily files covering a window. Times are in seconds
    from 0 h UT on the event's date; lines are on the 0th axis of the fluxes."""
    ts, fs, bad = [], [], []
    for year, day, offset in days_in_window(event_time, sod0, sod1):
        path_eve = data / 'eve_level2b_lightcurves' / f'EVL_L2B_{year}{day}_008_01.fit.gz'
        with fits.open(path_eve) as h:
            assert all(h[1].data['NAME'][i] == 'Fe XIII' for i in (i202, i203))
            t, f_lines, flags, sc_flags = [np.array(h[6].data[s]) for s in ['sod', 'line_irradiance', 'flags', 'sc_flags']]
        ts.append(t + offset)
        fs.append(f_lines.T)
        bad.append((flags > 0) | (sc_flags > 0))
    return np.concatenate(ts), np.concatenate(fs, axis=1), np.concatenate(bad)


full_table = mason.copy()
full_table['Fe XIII density'] = table.MaskedColumn(dtype=float, length=len(mason), mask=True)
# UT window used for the quiescent Fe XIII fluxes and density
for name in ('density window start', 'density window end'):
    full_table[name] = table.MaskedColumn(dtype='U19', length=len(mason), mask=True)
full_table['Fe XIII mass'] = table.MaskedColumn(dtype=float, length=len(mason), mask=True)
full_table['Fe XIII depth'] = table.MaskedColumn(dtype=float, length=len(mason), mask=True)
full_table['171/284 mass'] = table.MaskedColumn(dtype=float, length=len(mason), mask=True)


# duplicates of other events, per the Event Details sheet; their measurements are left blank
duplicates = event_sheet_duplicates()


#%% process events using just what is in the paper table

for idx, event in enumerate(full_table):
    event_time = event['time obj']
    if np.ma.is_masked(event['depth']) or event['num'] in duplicates:
        full_table['Fe XIII mass'][idx] = np.nan
        continue

    # fixed quiescent range relative to the adopted event time
    sod0, sod1 = preflare_sod_window(event_time)

    # load the relevant EVE line fluxes
    t, f_lines, any_flags = load_eve_lines(event_time, sod0, sod1)

    # estimate density from Fe XIII line ratio during quiescence
    Fs = []
    for i in (i202, i203):
        refmask = (t > sod0) & (t < sod1) & ~any_flags & ~(f_lines[i] <= 0)
        F = np.median(f_lines[i, refmask])
        Fs.append(F)
    F202, F203 = Fs
    ratio = F202 / F203
    logn = logn_interp(ratio)
    n = 10 ** logn
    full_table['Fe XIII density'][idx] = n

    # estimate mass
    G = G_interp(logn)
    F202cgs = (F202 * u.Unit('W m-2')).to_value('erg s-1 cm-2')
    EM = F202cgs / G * d.to_value('cm') ** 2  # cm3
    depth = event['depth'] * mason_paper_table['depth'].unit
    mass = EM / n * depth * mu
    mass = mass.to_value('g')
    full_table['171/284 mass'][idx] = mass


#%% version 2: again but using Fe XIII specific depths and pre flare flux from mason 16

for idx, event in enumerate(full_table):
    event_time = event['time obj']
    if np.ma.is_masked(event['depth']) or event['num'] in duplicates:
        full_table['Fe XIII mass'][idx] = np.nan
        continue

    # fixed quiescent range relative to the adopted event time
    sod0, sod1 = preflare_sod_window(event_time)

    # load the relevant EVE line fluxes
    t, f_lines, any_flags = load_eve_lines(event_time, sod0, sod1)

    # estimate density from Fe XIII line ratio during quiescence
    Fs = []
    for i in (i202, i203):
        refmask = (t > sod0) & (t < sod1) & ~any_flags & ~(f_lines[i] <= 0)
        F = np.median(f_lines[i, refmask])
        Fs.append(F)
    F202, F203 = Fs
    ratio = F202 / F203
    logn = logn_interp(ratio)
    n = 10 ** logn
    full_table['Fe XIII density'][idx] = n
    midnight = event_time.datetime.replace(hour=0, minute=0, second=0, microsecond=0)
    for name, sod in (('density window start', sod0), ('density window end', sod1)):
        full_table[name][idx] = (midnight + timedelta(seconds=sod)).isoformat(sep=' ')

    # estimate mass using Fe XIII 20.2 nm depth from irradiance table
    G = G_interp(logn)
    F202cgs = (F202 * u.Unit('W m-2')).to_value('erg s-1 cm-2')
    EM = F202cgs / G * d.to_value('cm') ** 2  # cm3
    depth = (event['preflare_20.2'] - event['min_20.2']) / event['preflare_20.2']
    mass = EM / n * depth * mu
    mass = mass.to_value('g')
    full_table['Fe XIII mass'][idx] = mass
    full_table['Fe XIII depth'][idx] = depth * 100


#%% mark which dimmings would have been identifiable without knowing CME happened by hand
identifiable = {
    1:0,
    2:0,
    3:0,
    4:0,
    5:1,
    6:0,
    7:0,
    8:0,
    10:0,
    11:0,
    12:0,
    13:0,
    14:0,
    15:1,
    16:0,
    17:0,
    18:0,
    19:1,
    20:1,
    23:0,
    26:0,
    27:0,
    30:0,
    32:1,
    34:0,
    35:0,
    36:0,
    37:0,
    38:1
}
full_table['identifiable'] = False
full_table.add_index('num')
i = full_table.loc_indices[list(identifiable.keys())]
full_table['identifiable'][i] = list(identifiable.values())


#%% plot

def comparison_figure(depthkey, masscolkey):
    mask = full_table[depthkey].filled(-1) > 0
    slim = full_table[mask]

    fig, ax = plt.subplots(1, 1)
    ax.set_xscale('log')
    ax.set_yscale('log')
    ax.set_xlabel('Dimming Depth (%)')
    ax.set_ylabel('Mass (g)')
    ax.set_ylim(1e13, 1e16)
    c = 'C2'

    ax.vlines(slim[depthkey], slim['mass'], slim[masscolkey], color=c, zorder=4)
    ax.scatter(slim[depthkey], slim['mass'], color=c,zorder=5)
    idbl = slim['identifiable']
    ax.scatter(slim[depthkey], slim[masscolkey], color='w', edgecolors=c, zorder=6)
    ax.scatter(slim[depthkey][idbl], slim[masscolkey][idbl], color=c, marker='+', zorder=7)

    # ax.set_xlim(slim[depthkey].min()/2, slim[depthkey].max()*2)
    ax.set_xticks([0.3, 1, 3])
    ax.set_xticklabels('0.3 1 3'.split())

    ax.set_title(masscolkey)

    return fig, ax

_, ax1 = comparison_figure('depth', '171/284 mass')
_, ax2 = comparison_figure('Fe XIII depth', 'Fe XIII mass')


#%% groom column formats before saving

full_table['mass'].format = '%.2e'
full_table['Fe XIII mass'].format = '%.2e'
full_table['Fe XIII density'].format = '%.1e'
full_table['Fe XIII depth'].format = '%.2f'
full_table['171/284 mass'].format = '%.2e'


#%% save table

path_table = output / 'mason16_EM_masses.ecsv'
full_table.write(path_table, overwrite=True)


# %%
