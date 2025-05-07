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

wrng_fe13_202_nm = [20.16, 20.28]
wrng_fe13_203_nm = [20.32, 20.44]
wrng_fe13_202_AA = np.array(wrng_fe13_202_nm) * 10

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
    filename = f'EVE_L4_{year}{day}_008_01.fit'
    path_eve = data / 'eve_level4_spectra' / filename
    h = fits.open(path_eve)
    t, w, f = [h[1].data[s][0] for s in ['sod', 'wavelength', 'spectra']]
    f = f.T  # puts time on the 0th axis

    # plot a time series of the Fe XIII flux so I can see dimming
    # fig = plt.figure()
    # title = f'event {event['num']} | {event['date']} | EVE spec {filename}'
    F = utils.eve_integral(*wrng_fe13_202_nm, w, f)
    # plt.plot(t/3600, F/np.percentile(F, 10))
    # plt.title(title)

    # plot time of event as in mason table
    hour = event_time.datetime.hour
    minute = event_time.datetime.minute
    second = event_time.datetime.second
    seconds_from_start_of_day = hour * 3600 + minute * 60 + second
    # plt.axvline(seconds_from_start_of_day/3600, color='0.5')

    # select quiescent ranges by hand. store and plot
    # xy = utils.click_coords()
    # (h0, _), (h1, _) = xy[-2:]
    # sod0, sod1 = [hh*3600 for hh in (h0, h1)]
    # tq0, tq1 = [event_time + sod*u.h for sod in (sod0, sod1)]
    # row['qsct start'] = tq0
    # row['qsct end'] = tq1
    # plt.axvspan(h0, h1, color='0.5', lw=0, alpha=0.5)

    # fixed quiescent range 3 - 2 h before time listed in mason
    sod0 = seconds_from_start_of_day - 3600*3
    if sod0 < 0:
        sod0 = seconds_from_start_of_day + 3600*12
    sod1 = sod0 + 3600

    # estimate density from Fe XIII line ratio during quiescence
    refmask = (t > sod0) & (t < sod1)
    F202 = np.mean(F[refmask])
    F203vec = utils.eve_integral(*wrng_fe13_203_nm, w, f)
    F203 = np.mean(F203vec[refmask])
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

