# Mason+2016 preflare EVE L2B mean spectra

## What these are

Time-averaged SDO/EVE Level 2B irradiance spectra for each Mason et al. (2016) dimming event, averaged over the same pre-event (preflare) window used for line flux measurements in `scripts/mason16_EM_mass_level2_paper_table.py`.

Created by: `scripts/mason16_preflare_eve_spectra.py`

Related (different window): `ai_notes/largest_goes_event_spectra.md` documents the event-centered mean for the largest-GOES Mason event.

## How they were created

1. The event list comes from `../data/mason_2016_list.txt`, and event times from the Event Details sheet, through `event_sheet_times()` in `utils.py`. (Since 2026-12-23. Only event 7 differs from the M16 list: 17:30 instead of 14:00.)
2. For each event, the preflare window is **1 hour** from **3 h to 2 h before** the event time (seconds of day). If the window crosses midnight, the previous day's file is used too, and seconds of day (`SOD0`, `sod0`, ...) are negative before 0 h UT on the event's date. The window is defined by `preflare_sod_window()` in `utils.py`, shared with the paper_table script. (Before 2026-12-22, windows starting before midnight were instead moved to 12–13 h after the event; this affected events 10, 12, 28 and 36.)
3. Source data are daily EVE L2B spectrum products (`EVS_L2B_YYYYDDD_008_01.fit.gz`), downloaded as needed into `../data/eve_level2b_spectra/`.
4. Within the SOD window, only samples with **MEGS-A present** (`FLAGS` bit 0 clear) and **`SC_FLAGS == 0`** are kept. MEGS-B-off times (`FLAGS == 2`) are allowed so the selection matches usable EVL Fe XIII line cadences.
5. Invalid spectral bins (`irradiance <= 0` or `BIN_FLAGS != 0`) are set to NaN; the reported spectrum is the **nanmean** over remaining times.
6. Wavelengths span the full EVS grid (~3–107 nm). Fe XIII diagnostic lines used elsewhere are at **20.2044 nm** and **20.383 nm** (EVE integration windows 20.14–20.32 and 20.33–20.45 nm).

## Output files

Under `output/mason16_preflare_spectra/`:

| File | Contents |
|------|----------|
| `event_XX_preflare_mean_spectrum.ecsv` | Per-event mean spectrum (Astropy ECSV) |
| `event_XX_preflare_fe13.html` | Plotly plot zoomed to Fe XIII (loads plotly.js from CDN) |
| `mason16_preflare_mean_spectra.ecsv` | All events as columns vs wavelength |
| `mason16_preflare_spectrum_meta.ecsv` | Event times, SOD window, `n_spectra`, paths |

## How to access the spectra

### One event

```python
from astropy.table import Table

tbl = Table.read('output/mason16_preflare_spectra/event_19_preflare_mean_spectrum.ecsv')
w = tbl['wavelength']       # nm (Quantity)
f = tbl['irradiance']       # W m-2 nm-1 (Quantity)
print(tbl.meta)             # EVENT, SOD0, SOD1, NSPEC, ...
```

### All events in one ECSV

```python
from astropy.table import Table

all_spec = Table.read('output/mason16_preflare_spectra/mason16_preflare_mean_spectra.ecsv')
meta = Table.read('output/mason16_preflare_spectra/mason16_preflare_spectrum_meta.ecsv')

w = all_spec['wavelength']
f19 = all_spec['event_19']
```

### Fe XIII region only

```python
fe13 = (w.value >= 20.05) & (w.value <= 20.55)
w_fe13, f_fe13 = w[fe13], f[fe13]
```
