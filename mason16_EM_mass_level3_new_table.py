#%% imports
from pathlib import Path

import numpy as np
from matplotlib import pyplot as plt
from astropy import table
from astropy import units as u
from astropy import time
import ChiantiPy.core as ch
from scipy import interpolate
import pandas as pd
from matplotlib import pyplot as plt
from tqdm import tqdm


#%% constants
data = Path('../data')
mu = 1.24 * u.u
d = 1 * u.AU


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


#%% load JEDI

path_jedi = data / 'jedi_slim.h5'
jedi = pd.read_hdf(path_jedi)
jedi = table.Table.from_pandas(jedi)

timecols = 'Pre-Flare Start Time', 'Pre-Flare End Time'
for name in timecols:
    jedi[name] = time.Time(jedi[name])

# slim jedi table made with the "slim_jedi.py" script


#%% load merged eve l2b data

path_l2b = data / 'eve_l2b_fe13_merged.fits.gz'
eve = table.Table.read(path_l2b)
# eve data pulled from online with the "scrape_eve_data.py" script
# then the Fe XIII fluxes merged into a single file with "merge_eve_l2b.py" script


#%% process events

timecols = 'Pre-Flare Start Time', 'Pre-Flare End Time'
preflare_line_ratio = []
preflare_density = []
mass = []
for event in tqdm(jedi):
    # get preflare line flux means
    ta, tb = [event[name] for name in timecols]
    pf = (eve['t'] > ta.mjd) & (eve['t'] < tb.mjd)
    noflags = (eve['flags'] == 0) & (eve['sc_flags'] == 0)
    use = pf & noflags
    meds = []
    for key in ['f_202', 'f_203']:
        use = pf & noflags & ~(eve[key] <= 0)
        med = np.nanmedian(eve[key][use])
        meds.append(med)
    med202, med203 = meds

    # estimate density from Fe XIII line ratio during quiescence
    pf_ratio = med202 / med203
    preflare_line_ratio.append(pf_ratio)
    logn = logn_interp(pf_ratio)
    n = 10 ** logn
    preflare_density.append(n)

    # estimate mass now using params from JEDI
    F202 = event['20.2 Pre-Flare Irradiance [W/m2]']
    depth = event['20.2 Depth Max [%]']/100
    G = G_interp(logn)
    F202cgs = (F202 * u.Unit('W m-2')).to_value('erg s-1 cm-2')
    EM = F202cgs / G * d.to_value('cm') ** 2  # cm3
    _mass = EM / n * depth * mu
    _mass = _mass.to_value('g')
    mass.append(_mass)

jedi['20.2 Pre-Flare Ratio'] = preflare_line_ratio
jedi['20.2 Pre-Flare Fe XIII Density [cm-3]'] = preflare_density
jedi['20.2 Mass [g]'] = mass


#%% plot

fig, ax = plt.subplots(1,1)
plt.loglog(jedi['20.2 Depth Max [%]'], jedi['20.2 Mass [g]'], 'o', ms=3)
plt.xlabel('Fe XIII 20.2 nm Dimming Depth Max [%]')
plt.ylabel('Fe XIII 20.2 nm Estimated Mass [g]')