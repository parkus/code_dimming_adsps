"""Correct mason16_EM_masses (event 8 CDAW match) and join structured event notes."""

from pathlib import Path

import numpy as np
from astropy import table

REPO = Path(__file__).resolve().parents[1]
OUTPUT = REPO / 'output'
INPUT = REPO / 'input'

OUTLIER_FACTOR = 3
EVENT_8_NUM = 8
EVENT_8_GOES = 'M2.2'
EVENT_8_MASS_G = 8.6e14
EVENT_8_SPEED_KM_S = 326


def _recalculate_derived_columns(tbl):
  fe = np.ma.asarray(tbl['Fe XIII mass'], dtype=float)
  cdaw = np.ma.asarray(tbl['mass'], dtype=float)
  has_both = ~fe.mask & ~cdaw.mask
  ratio = np.ma.masked_all(len(tbl), dtype=float)
  ratio[has_both] = fe[has_both] / cdaw[has_both]
  tbl['mass ratio'] = ratio
  tbl['mass ratio'].format = '%.1f'

  outlier = np.ma.masked_all(len(tbl), dtype=bool)
  outlier[has_both] = (ratio[has_both] > OUTLIER_FACTOR) | (ratio[has_both] < 1 / OUTLIER_FACTOR)
  tbl['outlier'] = outlier


def main():
  masses = table.Table.read(OUTPUT / 'mason16_EM_masses.ecsv')
  notes = table.Table.read(INPUT / 'mason16_event_notes_structured.ecsv')

  mask = masses['num'] == EVENT_8_NUM
  masses['goes'][mask] = EVENT_8_GOES
  masses['mass'][mask] = EVENT_8_MASS_G
  masses['speed'][mask] = EVENT_8_SPEED_KM_S

  _recalculate_derived_columns(masses)

  mass_cols = set(masses.colnames)
  note_cols = [c for c in notes.colnames if c not in mass_cols or c == 'event_num']
  notes_slim = notes[note_cols]
  augmented = table.join(
    masses,
    notes_slim,
    keys_left='num',
    keys_right='event_num',
    join_type='left',
  )

  augmented['mass'].format = '%.2e'
  augmented['Fe XIII mass'].format = '%.2e'

  out_path = OUTPUT / 'mason16_EM_masses_corrected_augmented.ecsv'
  augmented.write(out_path, overwrite=True)
  print(f'Wrote {out_path} ({len(augmented)} rows)')


if __name__ == '__main__':
  main()
