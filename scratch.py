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


#%% looking at alternative line pairs as possible density sensitive ones

def density_curve(ion, wrng0, wrng1, T, logne_rng=(5,13)):
    ne = np.logspace(*logne_rng, num=50)
    ion = ch.ion(ion, temperature=T, eDensity=ne)
    ion.intensityRatio(wvlRanges=[wrng0, wrng1])

    log_ne_grid = np.log10(ne)
    ratio_grid = ion.IntensityRatio['ratio']

    return log_ne_grid, ratio_grid

logne, ratio = density_curve('mg_10', (609.3, 610.5), (624.5, 625.7),
                                 T=10**6.075, logne_rng=(4,12))

"""
select 609.793 and 624.941 in plot

conclusion: probably won't work as it doesn't get density sensitive until log(ne) > 11, 
much higher than the 8.5-9 I'm getting from Fe XIII
"""

logne, ratio = density_curve('si_12', (499.3, 499.5), (520.0, 522.0),
                                 T=10**6.29, logne_rng=(7,13))

"""
select most of the stuff

conclusion: nope same problem as mg 10
"""

logne, ratio = density_curve('fe_16', (334.9, 336.1), (360.3, 361.5),
                                 T=10**6.43, logne_rng=(7,13))

"""
select most of the stuff

conclusion: samesies

I think that's it for possible pairs in the level 2b data above 33 nm.
"""

logne, ratio = density_curve('he_2', (303.7, 303.9), (256.2, 256.4),
                                 T=10**4.725, logne_rng=(7,13))

"""
Figured I would try out He II
select most of the stuff

conclusion: interesting. sensitive between about 8.5 and 11. Maybe worth just seeing what happens if I used He II
to attempt mass measurements. 
"""



#%% exploring James' raw eve data file

from scipy.io import readsav

path = '/Users/parke/Google Drive/Research/dimming sun-as-star ADSPS/data/eve_lines_2010121-2014146 MEGS-A Mission Bare Bones.sav'
h = readsav(path)
