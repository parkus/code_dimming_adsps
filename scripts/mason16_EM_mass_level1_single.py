#%% imports
from pathlib import Path

import numpy as np
from matplotlib import pyplot as plt
from astropy import time
from astropy.io import fits
from astropy import table
from astropy import units as u
import ChiantiPy.core as ch

import utils

data = Path('../data')


#%% constants

event_time = time.Time('2011-08-03T13:43')


#%% load relevant EVE spectra

yday = event_time.yday
year, day = yday.split(':')[:2]
filename = f'EVE_L4_{year}{day}_008_01.fit'
path_eve = data / 'eve_level4_spectra' / filename
h = fits.open(path_eve)
t,w,f = [h[1].data[s][0] for s in ['sod', 'wavelength', 'spectra']]
f = f.T # puts time on the 0th axis


#%% plot a time series of the Fe XII flux so I can see dimming

wrng_fe13_202 = [20.16, 20.28]
F = utils.eve_integral(*wrng_fe13_202, w, f)
plt.plot(t,F)

hour = event_time.datetime.hour
minute = event_time.datetime.minute
second = event_time.datetime.second

# Calculate number of seconds since start of the day
seconds_from_start_of_day = hour * 3600 + minute * 60 + second

plt.axvline(seconds_from_start_of_day, color='0.5')


#%% time interval to use for density msmt set by hand

ta = 41360
tb = 46660
refmask = (t > ta) & (t < tb)
plt.axvspan(ta, tb, color='k', alpha=0.2)


#%% estimate line ratio

F202 = np.mean(F[refmask])
wrng_fe13_203 = [20.32, 20.44]
F203vec = utils.eve_integral(*wrng_fe13_203, w, f)
F203 = np.mean(F203vec[refmask])
ratio = F202/F203


#%% interpolate desnity

path_n = data / 'fe13_202.04_203.83_density_curve.ecsv'
ntbl = table.Table.read(path_n)
plt.figure()
plt.semilogy(ntbl['log(ne)'], ntbl['ratio'])
plt.xlabel('log(ne)')
plt.ylabel('ratio')
plt.axhline(ratio, color='0.5')

logn = np.interp(ratio, ntbl['ratio'][::-1], ntbl['log(ne)'][::-1])
plt.axvline(logn, color='0.5')

n = 10**logn


#%% estimate mass

depth = 2.68/100 # from Mason+ 2016 table
mu = 1.24 * u.u
d = 1*u.AU
num = 11
line = ch.ion('fe_13', temperature=10**6.3, eDensity=np.logspace(logn-1, logn+1, num))
wrng_fe13_202_AA = np.array(wrng_fe13_202)*10
plt.figure()
line.gofnt(wvlRange=[202,203], top=1)
G = line.Gofnt['gofnt'][num//2]
F202cgs = (F202*u.Unit('W m-2')).to_value('erg s-1 cm-2')
EM = F202cgs/G*d.to_value('cm')**2 # cm3
mass = EM / n * depth * mu
mass = mass.to('g')