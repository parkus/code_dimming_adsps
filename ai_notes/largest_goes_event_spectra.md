# Mason+2016 largest-GOES event-centered EVE L2B spectrum

## What this is

Time-averaged SDO/EVE Level 2B irradiance spectrum for the Mason et al. (2016) event with the **largest GOES flare class**, averaged over a **1-hour window centered on the event time** (±30 min).

Created by: `scripts/mason16_largest_goes_event_spectra.py`

Related (different window): `ai_notes/preflare_eve_spectra.md` documents preflare means for *all* events (3–2 h before each listed time).

## How it was created

1. Event list: `../data/mason_2016_list.txt`, with event times from the Event Details sheet.
2. GOES class ranking: letter order A < B < C < M < X, then numeric suffix (e.g. X6.9 > X2.2 > M9.3). Masked/`cdots` classes are ignored.
3. Selected event (as of this pipeline): **event 32, GOES X6.9, 2011-08-09 08:10**.
4. Averaging window: event SOD ± 1800 s (here SOD **27600–31200**, i.e. 07:40–08:40 UT).
5. Source: daily EVE L2B spectrum product `EVS_L2B_YYYYDDD_008_01.fit.gz` in `../data/eve_level2b_spectra/` (same download/flag logic as the preflare script: MEGS-A present, `SC_FLAGS == 0`, invalid bins → NaN, then **nanmean**).
6. Fe XIII lines marked on the plot: **20.2044 nm** and **20.383 nm** (EVE windows 20.14–20.32 and 20.33–20.45 nm).

## Output files

Under `output/mason16_largest_goes_event_spectra/`:

| File | Contents |
|------|----------|
| `event_32_goesX6.9_centered_mean_spectrum.ecsv` | Mean spectrum (wavelength, irradiance) |
| `event_32_goesX6.9_centered_fe13.html` | Plotly Fe XIII zoom (plotly.js via CDN) |
| `largest_goes_event_spectrum_meta.ecsv` | Event time, SOD window, `n_spectra`, paths |

## How to access

```python
from astropy.table import Table

tbl = Table.read(
    'output/mason16_largest_goes_event_spectra/'
    'event_32_goesX6.9_centered_mean_spectrum.ecsv'
)
w = tbl['wavelength']    # nm
f = tbl['irradiance']    # W m-2 nm-1
print(tbl.meta)          # EVENT, GOES, SOD0, SOD1, NSPEC, WINDOW, ...

fe13 = (w.value >= 20.05) & (w.value <= 20.55)
w_fe13, f_fe13 = w[fe13], f[fe13]
```
