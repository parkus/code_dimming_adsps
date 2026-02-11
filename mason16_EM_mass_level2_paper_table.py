#%% imports
from pathlib import Path

import numpy as np
from matplotlib import pyplot as plt
from astropy import time
from astropy.io import fits
from astropy import table
from astropy import units as u
import ChiantiPy.core as ch
from scipy import interpolate

import utils


#%% constants
data = Path('../data')
mu = 1.24 * u.u
d = 1 * u.AU


#%% parse mason16 event table

path_mason = data / 'mason_2016_list.txt'
names = 'num,date,time,location,goes,depth,slope,mass,speed,null'.split(',')
mason = table.Table.read(path_mason, format='ascii.tab', header_start=None, data_start=5, data_end=-1,
                         fill_values=[('cdots', '0')], names=names)
mason.remove_column('null')

times = np.char.add(mason['date'], ' ')
times = np.char.add(times, mason['time'])
times = time.Time.strptime(times, '%Y %b %d %H:%M')
mason['time obj'] = times

name_unit_pairs = (('depth', '%'), ('slope', '% s-1'), ('mass', 'g'), ('speed', 'km s-1'))
for name, unit in name_unit_pairs:
    mason[name].unit = u.Unit(unit)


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


#%% process events

print('As each plot is shown, you will need to select a range to consider quiescence by hand.'
      'You can zoom and pan as much as you want, then make your last two clicks where you want the quiescence.'
      'Then click off of the axes to indicate you are finished.')

i202, i203 = 7, 43
new_rows = []
for event in mason:
    row = {}
    event_time = event['time obj']
    if np.ma.is_masked(event['depth']):
        new_rows.append({'qsct start':event_time, 'qsct end':event_time, 'Fe XIII mass':np.nan})
        continue

    # load the relevant eve spectra
    yday = event_time.yday
    year, day = yday.split(':')[:2]
    filename = f'EVL_L2B_{year}{day}_008_01.fit.gz'
    path_eve = data / 'eve_level2b_lightcurves' / filename
    h = fits.open(path_eve)
    assert all(h[1].data['NAME'][i] == 'Fe XIII' for i in (i202, i203))
    t, f_lines, flags, sc_flags = [h[6].data[s] for s in ['sod', 'line_irradiance', 'flags', 'sc_flags']]
    any_flags = (flags > 0) | (sc_flags > 0)
    f_lines = f_lines.T  # puts lines on the 0th axis

    # # plot a time series of the Fe XIII flux so I can see dimming
    # fig = plt.figure()
    # title = f'event {event['num']} | {event['date']} | EVE lightcurve {filename}'
    # fplt = f_lines[i202]/np.median(f_lines[i202])
    # fplt[any_flags] = np.nan
    # plt.plot(t, fplt)
    # plt.ylim(0.95, np.nanmax(fplt)*1.1)
    # plt.title(title)
    #
    # # plot time of event as in mason table
    hour = event_time.datetime.hour
    minute = event_time.datetime.minute
    second = event_time.datetime.second
    seconds_from_start_of_day = hour * 3600 + minute * 60 + second
    # plt.axvline(seconds_from_start_of_day, color='0.5')
    #
    # # select quiescent ranges by hand. store and plot
    # xy = utils.click_coords()
    # (sod0, _), (sod1, _) = xy[-2:]
    # tq0, tq1 = [event_time + sod*u.h for sod in (sod0, sod1)]
    # row['qsct start'] = tq0
    # row['qsct end'] = tq1
    # plt.axvspan(sod0, sod1, color='0.5', lw=0, alpha=0.5)

    # fixed quiescent range 3 - 2 h before time listed in mason
    sod0 = seconds_from_start_of_day - 3600*3
    if sod0 < 0:
        sod0 = seconds_from_start_of_day + 3600*12
    sod1 = sod0 + 3600

    # estimate density from Fe XIII line ratio during quiescence
    Fs = []
    for i in (i202,i203):
        refmask = (t > sod0) & (t < sod1) & ~any_flags & ~(f_lines[i] <= 0)
        F = np.median(f_lines[i, refmask])
        Fs.append(F)
    F202, F203 = Fs
    ratio = F202 / F203
    logn = logn_interp(ratio)
    n = 10 ** logn

    # estimate mass
    G = G_interp(logn)
    F202cgs = (F202 * u.Unit('W m-2')).to_value('erg s-1 cm-2')
    EM = F202cgs / G * d.to_value('cm') ** 2  # cm3
    depth = event['depth'] * mason['depth'].unit
    mass = EM / n * depth * mu
    mass = mass.to_value('g')
    row['Fe XIII mass'] = mass

    new_rows.append(row)

dimming_table = table.Table(new_rows)
full_table = table.hstack((mason, dimming_table))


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

fig, ax = plt.subplots(1, 1)
ax.set_xscale('log')
ax.set_yscale('log')
ax.set_xlabel('Dimming Depth (%)')
ax.set_ylabel('Mass (g)')
ax.set_xticks([0.3, 1, 3])
ax.set_xticklabels('0.3 1 3'.split())
ax.set_ylim(1e13, 1e16)
c = 'C2'
ax.vlines(full_table['depth'], full_table['mass'], full_table['Fe XIII mass'], color=c, zorder=4)
ax.scatter(full_table['depth'], full_table['mass'], color=c,zorder=5)
idbl = full_table['identifiable']
ax.scatter(full_table['depth'], full_table['Fe XIII mass'], color='w', edgecolors=c, zorder=6)
ax.scatter(full_table['depth'][idbl], full_table['Fe XIII mass'][idbl], color=c, marker='+', zorder=7)