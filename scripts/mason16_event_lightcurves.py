"""Plot EVE L2B line lightcurves around every Mason+2016 event.

For each event, writes Plotly HTML of Fe IX 171 Å, Fe XII 195 Å,
Fe XIII 202 Å, and Fe XV 284 Å from 12 h before to 24 h after the listed
time. Flagged
and non-positive samples are masked; flux is divided by the median of
good points in the window (same approach as the commented lightcurve
loop in ``single use scripts/AAS plot build.py``).
"""

from pathlib import Path
import sys
import urllib.request

import numpy as np
import plotly.graph_objects as go
from astropy import time
from astropy import units as u
from astropy.io import fits
from astropy import table
from tqdm import tqdm

sys.path.insert(0, str(Path(__file__).resolve().parent))
from mason16_preflare_eve_spectra import (  # noqa: E402
    BASE_URL,
    DATA,
    REPO,
    parse_mason_table,
)

OUTPUT = REPO / 'output' / 'mason16_event_lightcurves'
EVL_DIR = DATA / 'eve_level2b_lightcurves'

HOURS_BEFORE = 12
HOURS_AFTER = 24

# Default y-range is zoomed to the dimming scale (AAS loop used 0.95–max).
# Zoom out in the plot to see flares.
YMIN = 0.90
YMAX = 1.15

# ion name, WAVE_CENTER (nm), Å, output subdirectory
LINES = (
    dict(ion='Fe IX', wave_nm=17.1073, wave_A=171, subdir='FeIX_171A'),
    dict(ion='Fe XII', wave_nm=19.512, wave_A=195, subdir='FeXII_195A'),
    dict(ion='Fe XIII', wave_nm=20.2044, wave_A=202, subdir='FeXIII_202A'),
    dict(ion='Fe XV', wave_nm=28.415, wave_A=284, subdir='FeXV_284A'),
)


def evl_path(year, day):
    return EVL_DIR / f'EVL_L2B_{year}{day}_008_01.fit.gz'


def ensure_evl(year, day):
    path = evl_path(year, day)
    if path.exists():
        return path
    EVL_DIR.mkdir(parents=True, exist_ok=True)
    url = f'{BASE_URL}/{year}/{day}/{path.name}'
    print(f'Downloading {url}')
    urllib.request.urlretrieve(url, path)
    return path


def calendar_days(t_start, t_end):
    """Yield (year, doy) covering inclusive calendar dates of [t_start, t_end]."""
    d = time.Time(t_start.iso[:10] + ' 00:00:00')
    d_last = time.Time(t_end.iso[:10] + ' 00:00:00')
    while d <= d_last:
        year, day = d.yday.split(':')[:2]
        yield year, day
        d = d + 1 * u.d


def line_indices(meta):
    """Map LINES entries to EVL LinesMeta indices by ion name + wavelength."""
    names = meta['NAME']
    if getattr(names, 'dtype', None) is not None and names.dtype.kind == 'S':
        names = np.char.decode(names, 'ascii')
    names = np.array([str(n).strip() for n in names])
    waves = np.asarray(meta['WAVE_CENTER'], dtype=float)
    indices = []
    for spec in LINES:
        match = names == spec['ion']
        if not np.any(match):
            raise RuntimeError(f"No LinesMeta rows named {spec['ion']}")
        i = int(np.argmin(np.abs(np.where(match, waves, np.inf) - spec['wave_nm'])))
        if abs(waves[i] - spec['wave_nm']) > 0.05:
            raise RuntimeError(
                f"Closest {spec['ion']} is {waves[i]} nm, "
                f"expected {spec['wave_nm']} nm"
            )
        indices.append(i)
    return indices


def load_evl_day(year, day, cache):
    key = (year, day)
    if key in cache:
        return cache[key]
    path = ensure_evl(year, day)
    with fits.open(path) as h:
        if 'indices' not in cache:
            cache['indices'] = line_indices(h['LinesMeta'].data)
        data = h['LinesData'].data
        sod = np.asarray(data['SOD'], dtype=float)
        flags = np.asarray(data['FLAGS'])
        sc_flags = np.asarray(data['SC_FLAGS'])
        irr = np.asarray(data['LINE_IRRADIANCE'], dtype=float)
    t0 = time.Time(f'{year}:{day}', format='yday')
    t = t0 + sod * u.s
    packed = (t, irr, flags, sc_flags)
    cache[key] = packed
    return packed


def load_window(event_time, cache):
    t_start = event_time - HOURS_BEFORE * u.h
    t_end = event_time + HOURS_AFTER * u.h
    pieces = []
    for year, day in calendar_days(t_start, t_end):
        try:
            pieces.append(load_evl_day(year, day, cache))
        except FileNotFoundError:
            print(f'Missing EVL file for {year}:{day}')
        except Exception as exc:
            print(f'Could not load EVL {year}:{day}: {exc}')
    if not pieces:
        return None

    t = time.Time(np.concatenate([p[0].jd for p in pieces]), format='jd')
    irr = np.concatenate([p[1] for p in pieces], axis=0)
    flags = np.concatenate([p[2] for p in pieces])
    sc_flags = np.concatenate([p[3] for p in pieces])

    hours = (t - event_time).to_value(u.h)
    in_win = (hours >= -HOURS_BEFORE) & (hours <= HOURS_AFTER)
    return t[in_win], hours[in_win], irr[in_win], flags[in_win], sc_flags[in_win]


def masked_relative_flux(flux, flags, sc_flags):
    """Normalize by median of good samples; NaN flagged / non-positive points."""
    any_flags = (flags > 0) | (sc_flags > 0) | (flux <= 0) | ~np.isfinite(flux)
    good = ~any_flags
    if not np.any(good):
        return np.full_like(flux, np.nan, dtype=float)
    rel = flux / np.median(flux[good])
    rel[any_flags] = np.nan
    return rel


def plot_lightcurve(hours, rel, utc_iso, event, spec, out_path):
    y = [None if not np.isfinite(v) else float(v) for v in rel]
    n_good = int(np.sum(np.isfinite(rel)))
    goes = event['goes']
    if np.ma.is_masked(goes) or goes is None or str(goes).strip() in ('', '--', 'nan'):
        goes_txt = ''
    else:
        goes_txt = f'  GOES {goes}'
    fig = go.Figure()
    fig.add_trace(go.Scatter(
        x=hours,
        y=y,
        mode='lines',
        name=f"{spec['ion']} {spec['wave_A']} Å",
        line=dict(color='black', width=1.2),
        connectgaps=False,
        text=list(utc_iso),
        hovertemplate=(
            '%{text}<br>'
            '%{x:.2f} h from event<br>'
            'rel. flux %{y:.4f}'
            '<extra></extra>'
        ),
    ))
    fig.add_hline(y=1.0, line_color='#b0b0b0', line_width=1)
    fig.add_vline(
        x=0,
        line_color='#808080',
        line_width=1,
        annotation_text='event',
        annotation_position='top',
    )
    fig.update_layout(
        title=(
            f"Event {int(event['num'])}  {event['time obj'].iso[:16]}"
            f"{goes_txt}  {spec['ion']} {spec['wave_A']} Å "
            f"({spec['wave_nm']} nm)  n={n_good}"
        ),
        xaxis_title='Hours from event',
        yaxis_title='Irradiance / median',
        xaxis_range=[-HOURS_BEFORE, HOURS_AFTER],
        yaxis_range=[YMIN, YMAX],
        template='plotly_white',
        showlegend=False,
        height=500,
        width=900,
    )
    fig.write_html(out_path, include_plotlyjs='cdn')
    return n_good


def main():
    mason = parse_mason_table()
    for spec in LINES:
        (OUTPUT / spec['subdir']).mkdir(parents=True, exist_ok=True)

    cache = {}
    meta_rows = []
    for event in tqdm(mason, desc='plot lightcurves'):
        event_time = event['time obj']
        num = int(event['num'])
        loaded = load_window(event_time, cache)
        if loaded is None:
            print(f'Event {num}: no EVL data in window')
            continue
        t, hours, irr, flags, sc_flags = loaded
        indices = cache['indices']
        utc_iso = t.iso
        row = {
            'num': num,
            'time': event_time.iso,
            'goes': str(event['goes']),
        }
        for spec, idx in zip(LINES, indices):
            rel = masked_relative_flux(irr[:, idx], flags, sc_flags)
            out_path = (
                OUTPUT / spec['subdir'] / f"event_{num:02d}_{spec['subdir']}.html"
            )
            n_good = plot_lightcurve(hours, rel, utc_iso, event, spec, out_path)
            row[f"n_{spec['subdir']}"] = n_good
            row[f"plot_{spec['subdir']}"] = str(out_path.relative_to(REPO))
        meta_rows.append(row)

    meta_path = OUTPUT / 'mason16_event_lightcurve_meta.ecsv'
    table.Table(meta_rows).write(meta_path, format='ascii.ecsv', overwrite=True)
    print(f'Wrote {len(meta_rows)} events × {len(LINES)} plots to {OUTPUT}')
    print(f'Wrote {meta_path}')


if __name__ == '__main__':
    main()
