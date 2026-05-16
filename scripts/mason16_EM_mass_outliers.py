#%% imports

%matplotlib qt

from pathlib import Path

from astropy import table

#%% settings

outlier_factor = 3

#%% paths

output = Path('../output')

#%% load table

path_table = output / 'mason16_EM_masses.ecsv'
full_table = table.Table.read(path_table)

#%% identify outliers based on mass ratio

mass_ratio = full_table['Fe XIII mass'] / full_table['mass']
outlier_mask = (mass_ratio > outlier_factor) | (mass_ratio < 1/outlier_factor)
full_table['mass ratio'] = mass_ratio
full_table['mass ratio'].format = '%.1f'
full_table['outlier'] = outlier_mask

print(f'{sum(outlier_mask.filled(False))} out of {sum(~outlier_mask.mask)} events are outliers')


#%% print outliers

full_table[outlier_mask.filled(False)].pprint(-1,-1)
# %% print non-outliers

full_table[~outlier_mask.filled(True)].pprint(-1,-1)

# %%
