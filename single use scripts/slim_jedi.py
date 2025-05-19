from pathlib import Path

import pandas as pd

#%%
data = Path('../data')

keep_cols = """
Event #
Pre-Flare Start Time
Pre-Flare End Time
20.2 Pre-Flare Irradiance [W/m2]
20.2 Slope Mean [%/s]
20.2 Depth Max [%]
"""
keep_cols = keep_cols.split('\n')[1:-1]

#%%
path_jedi = data / 'jedi_v2.h5'
jedi = pd.read_hdf(path_jedi)

#%%
usable = jedi['20.2 Depth Max [%]'].notna()
slim = jedi[keep_cols][usable]
slim.to_hdf(data / 'jedi_slim.h5', key='df')