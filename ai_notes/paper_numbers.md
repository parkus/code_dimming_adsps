# Numbers quoted in the paper text

**Purpose:** keep analysis results in the text of the dimming validation paper in step
with the analysis.

**Script:** `paper dimming validation/scripts/make_numbers.py`

**Inputs**
- Event Details sheet, through `load_events()` in `plot_mass_comparison.py`.
- `output/mason16_preflare_two_gaussian/two_gaussian_flux_fractions.txt`, from
  `mason16_preflare_two_gaussian_fit.py`.
- `MASS_CUT` in `plot_error_histograms.py`, the coronagraph-mass cut for the massive-event
  histograms.
- `DEPTH_CUT` in `plot_mass_ratio.py`, the depth guide line in the four-panel mass-ratio
  figure.

**Method**
- Each result has a key, is formatted in Python, and is quoted in `main.tex` as `\res{key}`.
- Fe XIII density: median and sample standard deviation (ddof = 1) over all events with a
  density in the sheet, with or without a coronagraph mass. The standard deviation is the
  scatter among events, not the error on the median.
- Blend contribution to the 202 Å line: mean and rms deviation (ddof = 0) over all fitted
  events, read from the summary line of the fit table, not recomputed.

**Output:** `paper dimming validation/numbers.tex`. The script prints values that changed
since the last run.
