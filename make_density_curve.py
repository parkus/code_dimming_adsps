#%% imports
import numpy as np

from astropy import table
import ChiantiPy.core as ch


#%% general function to get density curvves

def density_curve(ion, wrng0, wrng1, T, logne_rng=(5,13)):
    ne = np.logspace(*logne_rng, num=50)
    ion = ch.ion(ion, temperature=T, eDensity=ne)
    ion.intensityRatio(wvlRanges=[wrng0, wrng1])

    log_ne_grid = np.log10(ne)
    ratio_grid = ion.IntensityRatio['ratio']

    return log_ne_grid, ratio_grid


#%% compute density curve for Fe XIII pair in EVE and save


logne, ratio = density_curve('fe_13', (202.043, 202.045), (203.825, 203.827),
                             T=10**6.275, logne_rng=(4,11))
tbl = table.Table([logne, ratio], names='log(ne) ratio'.split())
tbl.write('../data/fe13_202.04_203.83_density_curve.ecsv')