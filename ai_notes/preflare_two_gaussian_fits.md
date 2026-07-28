# Two-Gaussian fits to preflare Fe XIII complex (20.05–20.30 nm)

## Purpose

Decompose the Mason+2016 preflare mean EVE spectra in the Fe XIII 20.2044 nm
window into two Gaussian components (plus a constant continuum) to quantify
how much of the line complex flux is in the blue-side blend vs the Fe XIII
peak.

Created by: `scripts/mason16_preflare_two_gaussian_fit.py`

## Inputs

Preflare mean spectra from `output/mason16_preflare_spectra/`
(`event_XX_preflare_mean_spectrum.ecsv`). See `ai_notes/preflare_eve_spectra.md`
for how those were built.

Fit window: **20.05–20.30 nm** (excludes the Fe XIII 20.383 nm line).

## Model

```
I(λ) = c0 + A1 exp(−½((λ−μ1)/σ1)²) + A2 exp(−½((λ−μ2)/σ2)²)
```

- `c0`: constant continuum
- **comp1**: shorter-λ Gaussian (blend; typically μ₁ ≈ 20.115 nm)
- **comp2**: longer-λ Gaussian (Fe XIII 20.2044 nm; typically μ₂ ≈ 20.209 nm)

Integrated Gaussian flux: `F = A σ √(2π)` (W m⁻²).

Reported percentages:

```
pct_i = 100 × F_i / (F1 + F2)
```

Continuum is **not** included in the percentage denominator.

Centers are constrained so μ₁ ∈ [20.05, 20.20] and μ₂ ∈ [20.15, 20.28];
widths σ ∈ [0.01, 0.08] nm. After the fit, components are ordered by
wavelength if needed.

**Seeding:** blue component starts at μ₁ = 20.12 nm, σ₁ = 0.03 nm (both
free to vary). An earlier seed near 20.15 nm consistently landed in a worse
local minimum (μ₁ ≈ 20.14–0.15 nm) with systematic residuals—fit too low at
the blue edge and too high near 20.15 nm. The 20.12 nm seed converges to
μ₁ ≈ 20.115 nm, σ₁ ≈ 0.026 nm and roughly halves rms/peak.

## Outputs

Under `output/mason16_preflare_two_gaussian/`:

| File | Contents |
|------|----------|
| `event_XX_two_gaussian_fit.html` | Plotly fit (data, continuum, each component, sum); `include_plotlyjs='cdn'` |
| `two_gaussian_flux_fractions.txt` | Human-readable table of μ, σ, fluxes, pct1/pct2, rms/peak |

## How to re-run

```bash
# use an env with astropy, scipy, plotly (e.g. stenv)
python scripts/mason16_preflare_two_gaussian_fit.py
```

## Summary of results (38/38 events)

With the 20.12 nm blue seed:

- **pct1 (blend)** mean ± std ≈ **13.2 ± 0.6 %**
- **pct2 (Fe XIII)** mean ± std ≈ **86.8 ± 0.6 %**
- Typical centers/widths: μ₁ ≈ 20.115 nm, σ₁ ≈ 0.026 nm; μ₂ ≈ 20.209 nm, σ₂ ≈ 0.033 nm
- Fit residuals rms / peak ≈ 0.01–0.016 (about half of the previous local-minimum solutions)

The blue component is the shoulder shortward of Fe XIII 20.2044 nm (Fe XI/XII
blend territory per CHIANTI exploration in `scripts/fe13_blend_ratios.py`).
The red component sits slightly red of the nominal 20.2044 nm line center,
consistent with EVE's 0.02 nm sampling.
