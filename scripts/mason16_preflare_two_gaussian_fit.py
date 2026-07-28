"""Fit two Gaussians (+ constant continuum) to Mason+2016 preflare EVE spectra.

Fits the 20.05–20.3 nm window of the mean preflare spectra from
`output/mason16_preflare_spectra/`, which covers the Fe XIII 20.2044 nm
complex and its blue-side blend.

Component 1 = shorter-wavelength (blend) Gaussian.
Component 2 = longer-wavelength (Fe XIII 20.2044 nm) Gaussian.

Flux fractions are the contribution of each Gaussian within the EVE L2B
Fe XIII 20.2044 nm integration window (20.14–20.32 nm), relative to the
sum of the two component fluxes in that window (continuum excluded).
"""

from pathlib import Path

import numpy as np
import plotly.graph_objects as go
from astropy.table import Table
from scipy.optimize import curve_fit
from scipy.special import erf
from tqdm import tqdm

REPO = Path(__file__).resolve().parents[1]
SPEC_DIR = REPO / 'output' / 'mason16_preflare_spectra'
OUTPUT = REPO / 'output' / 'mason16_preflare_two_gaussian'

FIT_WVL_LO = 20.05
FIT_WVL_HI = 20.30
FE13_CENTER = 20.2044
# EVE L2B LinesMeta integration window for Fe XIII 20.2044 nm
EVE_INT_LO = 20.14
EVE_INT_HI = 20.32

# Fine wavelength grid for plotting the model
PLOT_N = 400


def two_gauss_continuum(x, c0, a1, mu1, sig1, a2, mu2, sig2):
    g1 = a1 * np.exp(-0.5 * ((x - mu1) / sig1) ** 2)
    g2 = a2 * np.exp(-0.5 * ((x - mu2) / sig2) ** 2)
    return c0 + g1 + g2


def gaussian_flux_in_window(amp, mu, sigma, wlo=EVE_INT_LO, whi=EVE_INT_HI):
    """Integral of A * exp(-0.5*((x-mu)/sig)^2) from wlo to whi (W m^-2)."""
    scale = amp * sigma * np.sqrt(2.0 * np.pi)
    z_hi = (whi - mu) / (sigma * np.sqrt(2.0))
    z_lo = (wlo - mu) / (sigma * np.sqrt(2.0))
    return scale * 0.5 * (erf(z_hi) - erf(z_lo))


def load_window(ecsv_path):
    tbl = Table.read(ecsv_path)
    w = np.asarray(tbl['wavelength'], dtype=float)
    f = np.asarray(tbl['irradiance'], dtype=float)
    ok = (w >= FIT_WVL_LO) & (w <= FIT_WVL_HI) & np.isfinite(f) & (f > 0)
    return w[ok], f[ok], tbl.meta


def fit_spectrum(w, f):
    """Return (popt, pcov) for continuum + 2 Gaussians.

    Blue-component seed is μ=20.12 nm, σ=0.03 nm (both free). Seeding near
    20.15 nm tends to trap the fit in a worse local minimum with systematic
    residuals (too low at the blue edge, too high near 20.15 nm).
    """
    i_blue = np.argmin(np.abs(w - 20.12))
    i_red = np.argmin(np.abs(w - FE13_CENTER))
    p0 = [
        float(np.min(f)),
        float(max(f[i_blue] - np.min(f), 0.1 * np.max(f))),
        20.12,
        0.03,
        float(max(f[i_red] - np.min(f), 0.1 * np.max(f))),
        FE13_CENTER,
        0.03,
    ]
    ymax = float(np.max(f))
    bounds = (
        [0.0, 0.0, 20.05, 0.01, 0.0, 20.15, 0.01],
        [ymax, 2.0 * ymax, 20.20, 0.08, 2.0 * ymax, 20.28, 0.08],
    )
    popt, pcov = curve_fit(
        two_gauss_continuum, w, f, p0=p0, bounds=bounds, maxfev=50000,
    )
    return popt, pcov


def plot_fit(w, f, popt, meta, out_path):
    c0, a1, mu1, sig1, a2, mu2, sig2 = popt
    w_fine = np.linspace(FIT_WVL_LO, FIT_WVL_HI, PLOT_N)
    g1 = a1 * np.exp(-0.5 * ((w_fine - mu1) / sig1) ** 2)
    g2 = a2 * np.exp(-0.5 * ((w_fine - mu2) / sig2) ** 2)
    total = c0 + g1 + g2

    flux1 = gaussian_flux_in_window(a1, mu1, sig1)
    flux2 = gaussian_flux_in_window(a2, mu2, sig2)
    pct1 = 100.0 * flux1 / (flux1 + flux2)
    pct2 = 100.0 * flux2 / (flux1 + flux2)

    event = int(meta.get('EVENT', -1))
    dateobs = meta.get('DATEOBS', '')
    nspec = meta.get('NSPEC', '')

    fig = go.Figure()
    fig.add_vrect(
        x0=EVE_INT_LO, x1=EVE_INT_HI,
        fillcolor='rgba(214, 39, 40, 0.08)',
        line_width=0,
        layer='below',
    )
    fig.add_trace(go.Scatter(
        x=w, y=f, mode='markers+lines', name='preflare mean',
        marker=dict(color='black', size=7),
        line=dict(color='black', width=1),
    ))
    fig.add_trace(go.Scatter(
        x=w_fine, y=np.full_like(w_fine, c0), mode='lines',
        name=f'continuum ({c0:.2e})',
        line=dict(color='gray', width=1, dash='dot'),
    ))
    fig.add_trace(go.Scatter(
        x=w_fine, y=c0 + g1, mode='lines',
        name=f'comp1 blend μ={mu1:.4f} ({pct1:.1f}% in {EVE_INT_LO}–{EVE_INT_HI})',
        line=dict(color='#1f77b4', width=1.5),
    ))
    fig.add_trace(go.Scatter(
        x=w_fine, y=c0 + g2, mode='lines',
        name=f'comp2 Fe XIII μ={mu2:.4f} ({pct2:.1f}% in {EVE_INT_LO}–{EVE_INT_HI})',
        line=dict(color='#d62728', width=1.5),
    ))
    fig.add_trace(go.Scatter(
        x=w_fine, y=total, mode='lines', name='sum',
        line=dict(color='#2ca02c', width=2, dash='dash'),
    ))
    fig.add_vline(
        x=FE13_CENTER, line_dash='dash', line_color='#d62728', opacity=0.5,
        annotation_text=f'{FE13_CENTER} nm', annotation_position='top',
    )

    fig.update_layout(
        title=(
            f'Event {event}  {str(dateobs)[:16]}  '
            f'two-Gaussian fit 20.05–20.30 nm  (n={nspec})'
        ),
        xaxis_title='Wavelength (nm)',
        yaxis_title='Irradiance (W m⁻² nm⁻¹)',
        xaxis_range=[FIT_WVL_LO, FIT_WVL_HI],
        template='plotly_white',
        height=500,
        width=850,
        legend=dict(yanchor='top', y=0.99, xanchor='left', x=0.01),
    )
    fig.write_html(out_path, include_plotlyjs='cdn')


def format_table(rows):
    """Human-readable fixed-width text table of flux percentages."""
    header = (
        f"{'event':>5}  {'date':<16}  {'mu1_nm':>8}  {'sig1_nm':>8}  "
        f"{'mu2_nm':>8}  {'sig2_nm':>8}  {'flux1':>12}  {'flux2':>12}  "
        f"{'pct1':>7}  {'pct2':>7}  {'rms/peak':>9}  {'success':>7}"
    )
    lines = [
        'Two-Gaussian fits to Mason+2016 preflare EVE mean spectra',
        f'Fit window: {FIT_WVL_LO:.2f}–{FIT_WVL_HI:.2f} nm',
        'Model: constant continuum + 2 Gaussians',
        'comp1 = shorter-λ (blend); comp2 = longer-λ (Fe XIII 20.2044 nm)',
        f'Fluxes / pcts integrated over EVE L2B window '
        f'{EVE_INT_LO:.2f}–{EVE_INT_HI:.2f} nm (Fe XIII 20.2044 nm)',
        'pct1/pct2 = 100 * flux_i / (flux1 + flux2) in that window; '
        'continuum excluded',
        'flux units: W m^-2  (integral of irradiance over wavelength)',
        '',
        header,
        '-' * len(header),
    ]
    for r in rows:
        if r['success']:
            lines.append(
                f"{r['event']:5d}  {r['date']:<16}  "
                f"{r['mu1']:8.4f}  {r['sig1']:8.4f}  "
                f"{r['mu2']:8.4f}  {r['sig2']:8.4f}  "
                f"{r['flux1']:12.4e}  {r['flux2']:12.4e}  "
                f"{r['pct1']:7.2f}  {r['pct2']:7.2f}  "
                f"{r['rms_peak']:9.4f}  {'yes':>7}"
            )
        else:
            lines.append(
                f"{r['event']:5d}  {r['date']:<16}  "
                f"{'—':>8}  {'—':>8}  {'—':>8}  {'—':>8}  "
                f"{'—':>12}  {'—':>12}  {'—':>7}  {'—':>7}  "
                f"{'—':>9}  {'no':>7}"
            )

    ok = [r for r in rows if r['success']]
    lines.append('-' * len(header))
    if ok:
        pct1 = np.array([r['pct1'] for r in ok])
        pct2 = np.array([r['pct2'] for r in ok])
        lines.append(
            f"n_fit={len(ok)}/{len(rows)}  "
            f"pct1 mean±std = {pct1.mean():.2f}±{pct1.std():.2f}  "
            f"pct2 mean±std = {pct2.mean():.2f}±{pct2.std():.2f}"
        )
    lines.append('')
    return '\n'.join(lines)


def main():
    OUTPUT.mkdir(parents=True, exist_ok=True)
    ecsv_files = sorted(SPEC_DIR.glob('event_*_preflare_mean_spectrum.ecsv'))
    if not ecsv_files:
        raise SystemExit(f'No spectra found in {SPEC_DIR}')

    rows = []
    for path in tqdm(ecsv_files, desc='fit + plot'):
        w, f, meta = load_window(path)
        event = int(meta.get('EVENT', int(path.name.split('_')[1])))
        date = str(meta.get('DATEOBS', ''))[:16]
        plot_path = OUTPUT / f'event_{event:02d}_two_gaussian_fit.html'

        row = {
            'event': event,
            'date': date,
            'success': False,
            'mu1': np.nan, 'sig1': np.nan,
            'mu2': np.nan, 'sig2': np.nan,
            'flux1': np.nan, 'flux2': np.nan,
            'pct1': np.nan, 'pct2': np.nan,
            'rms_peak': np.nan,
            'continuum': np.nan,
        }

        if len(w) < 7:
            print(f'Event {event}: too few points ({len(w)}); skipping')
            rows.append(row)
            continue

        try:
            popt, _ = fit_spectrum(w, f)
        except Exception as exc:
            print(f'Event {event}: fit failed ({exc})')
            rows.append(row)
            continue

        c0, a1, mu1, sig1, a2, mu2, sig2 = popt
        # Enforce wavelength order: comp1 = blue, comp2 = red
        if mu1 > mu2:
            a1, mu1, sig1, a2, mu2, sig2 = a2, mu2, sig2, a1, mu1, sig1
            popt = np.array([c0, a1, mu1, sig1, a2, mu2, sig2])

        flux1 = gaussian_flux_in_window(a1, mu1, sig1)
        flux2 = gaussian_flux_in_window(a2, mu2, sig2)
        total = flux1 + flux2
        resid = two_gauss_continuum(w, *popt) - f
        rms_peak = float(np.sqrt(np.mean(resid ** 2)) / np.max(f))

        row.update({
            'success': True,
            'mu1': float(mu1), 'sig1': float(sig1),
            'mu2': float(mu2), 'sig2': float(sig2),
            'flux1': float(flux1), 'flux2': float(flux2),
            'pct1': float(100.0 * flux1 / total),
            'pct2': float(100.0 * flux2 / total),
            'rms_peak': rms_peak,
            'continuum': float(c0),
        })
        plot_fit(w, f, popt, meta, plot_path)
        rows.append(row)

    rows.sort(key=lambda r: r['event'])
    table_path = OUTPUT / 'two_gaussian_flux_fractions.txt'
    table_path.write_text(format_table(rows))
    print(f'Wrote {sum(r["success"] for r in rows)} fit plots to {OUTPUT}')
    print(f'Wrote {table_path}')


if __name__ == '__main__':
    main()
