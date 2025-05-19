#%% imports
from pathlib import Path

import numpy as np
from matplotlib import pyplot as plt
from astropy import table
from astropy import units as u
import ChiantiPy.core as ch
from scipy import interpolate
import pandas as pd

import utils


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


#%% process events

