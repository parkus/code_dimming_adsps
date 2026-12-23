"""EVE L2B mean spectrum for the Mason+2016 event with the largest GOES class.

Averages spectra over a 1-hour window centered on the event time (unlike the
preflare script, which uses 3–2 h before the event).
"""

from pathlib import Path
import re
import sys

import numpy as np
import plotly.graph_objects as go
from astropy import units as u
from astropy import table

sys.path.insert(0, str(Path(__file__).resolve().parent))
from mason16_preflare_eve_spectra import (
    FE13_LINES,
    PLOT_WVL_HI,
    PLOT_WVL_LO,
    REPO,
    average_spectrum,
    ensure_evs,
    evs_path,
    parse_mason_table,
    year_doy,
)

OUTPUT = REPO / 'output' / 'mason16_largest_goes_event_spectra'

GOES_CLASS_ORDER = {'A': 0, 'B': 1, 'C': 2, 'M': 3, 'X': 4}


def goes_rank(goes):
    """Return sortable (class_rank, magnitude); masked/missing -> lowest."""
    if goes is None or (isinstance(goes, float) and np.isnan(goes)):
        return (-1, -1.0)
    try:
        if np.ma.is_masked(goes):
            return (-1, -1.0)
    except Exception:
        pass
    text = str(goes).strip().upper()
    match = re.match(r'([ABCMX])([0-9]*\.?[0-9]*)', text)
    if not match:
        return (-1, -1.0)
    cls, mag = match.group(1), match.group(2)
    return (GOES_CLASS_ORDER[cls], float(mag) if mag else 0.0)


def select_largest_goes_event(mason):
    ranks = [goes_rank(g) for g in mason['goes']]
    idx = int(np.argmax([1000 * r[0] + r[1] for r in ranks]))
    return mason[idx]


def centered_hour_sod_window(event_time):
    """Return (sod0, sod1) for ±30 min about the event time."""
    dt = event_time.datetime
    center = dt.hour * 3600 + dt.minute * 60 + dt.second
    return center - 1800, center + 1800


def plot_fe13(wavelength, mean_irr, event, sod0, sod1, n_times, out_path):
    in_range = (wavelength >= PLOT_WVL_LO) & (wavelength <= PLOT_WVL_HI)
    w = wavelength[in_range]
    irr = mean_irr[in_range]
    good = np.isfinite(irr) & (irr > 0)

    fig = go.Figure()
    fig.add_trace(go.Scatter(
        x=w[good],
        y=irr[good],
        mode='lines',
        name='event-centered mean',
        line=dict(color='black', width=1.5),
    ))
    for center, wmin, wmax in FE13_LINES:
        fig.add_vrect(
            x0=wmin, x1=wmax,
            fillcolor='rgba(214, 39, 40, 0.12)',
            line_width=0,
            layer='below',
        )
        fig.add_vline(
            x=center,
            line_dash='dash',
            line_color='#d62728',
            opacity=0.85,
            annotation_text=f'{center:.4g} nm',
            annotation_position='top',
        )

    fig.update_layout(
        title=(
            f"Event {int(event['num'])}  GOES {event['goes']}  "
            f"{event['time obj'].iso[:16]}  "
            f"±30 min SOD {sod0/3600:.2f}–{sod1/3600:.2f} h  (n={n_times})"
        ),
        xaxis_title='Wavelength (nm)',
        yaxis_title='Irradiance (W m⁻² nm⁻¹)',
        xaxis_range=[PLOT_WVL_LO, PLOT_WVL_HI],
        template='plotly_white',
        showlegend=False,
        height=500,
        width=800,
    )
    fig.write_html(out_path, include_plotlyjs='cdn')


def main():
    OUTPUT.mkdir(parents=True, exist_ok=True)
    mason = parse_mason_table()
    event = select_largest_goes_event(mason)
    event_time = event['time obj']
    year, day = year_doy(event_time)
    sod0, sod1 = centered_hour_sod_window(event_time)
    num = int(event['num'])

    print(f'Largest GOES event: num={num}, goes={event["goes"]}, '
          f'time={event_time.iso}, window SOD {sod0:.0f}–{sod1:.0f}')

    if sod0 < 0 or sod1 > 86400:
        raise RuntimeError(
            f'Event-centered window crosses midnight (SOD {sod0}–{sod1}); '
            'extend script to load adjacent EVS days if needed.'
        )

    ensure_evs(year, day)
    wavelength, mean_irr, n_times = average_spectrum([(evs_path(year, day), 0)], sod0, sod1)
    if mean_irr is None:
        raise RuntimeError(
            f'No good spectra in event-centered window SOD {sod0:.0f}–{sod1:.0f}'
        )

    plot_path = OUTPUT / f'event_{num:02d}_goes{event["goes"]}_centered_fe13.html'
    ecsv_path = OUTPUT / f'event_{num:02d}_goes{event["goes"]}_centered_mean_spectrum.ecsv'
    meta_path = OUTPUT / 'largest_goes_event_spectrum_meta.ecsv'

    plot_fe13(wavelength, mean_irr, event, sod0, sod1, n_times, plot_path)

    spec = table.Table()
    spec['wavelength'] = wavelength * u.nm
    spec['irradiance'] = mean_irr * u.Unit('W m-2 nm-1')
    spec.meta.update({
        'EVENT': num,
        'DATEOBS': event_time.iso,
        'GOES': str(event['goes']),
        'YEARDOY': f'{year}{day}',
        'SOD0': float(sod0),
        'SOD1': float(sod1),
        'NSPEC': int(n_times),
        'SOURCE': 'EVE L2B EVS',
        'METHOD': 'nanmean over ±30 min about event; MEGS-A ok; SC_FLAGS=0',
        'WINDOW': 'event-centered 1 hour',
    })
    spec.write(ecsv_path, format='ascii.ecsv', overwrite=True)

    meta = table.Table([{
        'num': num,
        'time': event_time.iso,
        'goes': str(event['goes']),
        'year_doy': f'{year}{day}',
        'sod0': sod0,
        'sod1': sod1,
        'n_spectra': n_times,
        'plot': str(plot_path.relative_to(REPO)),
        'ecsv': str(ecsv_path.relative_to(REPO)),
    }])
    meta.write(meta_path, format='ascii.ecsv', overwrite=True)

    print(f'Wrote {plot_path}')
    print(f'Wrote {ecsv_path}')
    print(f'Wrote {meta_path}')


if __name__ == '__main__':
    main()
