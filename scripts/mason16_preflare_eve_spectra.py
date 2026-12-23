"""Average EVE L2B spectra over Mason+2016 pre-event (preflare) windows and save plots.

Uses the same 1-hour quiescent interval as mason16_EM_mass_level2_paper_table.py:
3–2 h before the event time in the Event Details sheet, using the previous day's file if it crosses midnight.
"""

from pathlib import Path
import sys
import urllib.request

import numpy as np
import plotly.graph_objects as go
from astropy import units as u
from astropy.io import fits
from astropy import table
from tqdm import tqdm

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from utils import days_in_window, event_sheet_times, preflare_sod_window  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
DATA = REPO.parent / 'data'
OUTPUT = REPO / 'output' / 'mason16_preflare_spectra'
EVS_DIR = DATA / 'eve_level2b_spectra'
BASE_URL = 'https://lasp.colorado.edu/eve/data_access/eve_data/products/level2b'

# Fe XIII lines used for density / mass in the paper_table script
# (wave_center, wave_min, wave_max) from EVE L2B LinesMeta
FE13_LINES = (
    (20.2044, 20.14, 20.32),
    (20.383, 20.33, 20.45),
)
PLOT_WVL_LO = 20.05
PLOT_WVL_HI = 20.55


def parse_mason_table():
    path_mason = DATA / 'mason_2016_list.txt'
    names = 'num,date,time,location,goes,depth,slope,mass,speed,null'.split(',')
    mason = table.Table.read(
        path_mason, format='ascii.tab', header_start=None, data_start=5, data_end=-1,
        fill_values=[('cdots', '0')], names=names,
    )
    mason.remove_column('null')
    # adopted times from the Event Details sheet; 'date' and 'time' stay as listed in M16
    mason['time obj'] = event_sheet_times(mason['num'])
    return mason


def year_doy(event_time):
    yday = event_time.yday
    year, day = yday.split(':')[:2]
    return year, day


def evs_path(year, day):
    return EVS_DIR / f'EVS_L2B_{year}{day}_008_01.fit.gz'


def ensure_evs(year, day):
    path = evs_path(year, day)
    if path.exists():
        return path
    EVS_DIR.mkdir(parents=True, exist_ok=True)
    url = f'{BASE_URL}/{year}/{day}/{path.name}'
    print(f'Downloading {url}')
    urllib.request.urlretrieve(url, path)
    return path


def average_spectrum(paths_evs, sod0, sod1):
    """Mean spectrum in a window, from a list of (daily file path, offset) where
    offset is added to the file's seconds of day (see utils.days_in_window)."""
    selected = []
    for path_evs, offset in paths_evs:
        with fits.open(path_evs) as h:
            wavelength = np.asarray(h['SpectrumMeta'].data['WAVELENGTH'], dtype=float)
            spec = h['Spectrum'].data
            sod = np.asarray(spec['SOD'], dtype=float) + offset
            irradiance = np.asarray(spec['IRRADIANCE'], dtype=float)
            flags = np.asarray(spec['FLAGS'])
            sc_flags = np.asarray(spec['SC_FLAGS'])
            bin_flags = np.asarray(spec['BIN_FLAGS'])

        # EVS sets FLAGS bit1 when MEGS-B is off; EVL line files still report FLAGS=0
        # for those times if MEGS-A lines are good. Match paper_table by requiring
        # MEGS-A present (bit0 clear) and clear spacecraft flags, not MEGS-B.
        megs_a_ok = (flags & 0x1) == 0
        time_ok = (sod > sod0) & (sod < sod1) & megs_a_ok & (sc_flags == 0)
        irr = irradiance[time_ok].copy()
        bad = (irr <= 0) | (bin_flags[time_ok] != 0)
        irr[bad] = np.nan
        selected.append(irr)

    irr = np.concatenate(selected)
    n_times = len(irr)
    if n_times == 0:
        return wavelength, None, 0
    with np.errstate(all='ignore'):
        mean_irr = np.nanmean(irr, axis=0)
    return wavelength, mean_irr, n_times


def plot_spectrum(wavelength, mean_irr, event, sod0, sod1, n_times, out_path):
    in_range = (wavelength >= PLOT_WVL_LO) & (wavelength <= PLOT_WVL_HI)
    w = wavelength[in_range]
    irr = mean_irr[in_range]
    good = np.isfinite(irr) & (irr > 0)

    fig = go.Figure()
    fig.add_trace(go.Scatter(
        x=w[good],
        y=irr[good],
        mode='lines',
        name='preflare mean',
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
            f"Event {event['num']}  {event['time obj'].iso[:16]}  "
            f"preflare SOD {sod0/3600:.2f}–{sod1/3600:.2f} h  (n={n_times})"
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


def save_spectrum_ecsv(wavelength, mean_irr, event, sod0, sod1, n_times, year, day):
    """Write per-event mean spectrum as Astropy ECSV."""
    num = int(event['num'])
    ecsv_path = OUTPUT / f'event_{num:02d}_preflare_mean_spectrum.ecsv'

    tbl = table.Table()
    tbl['wavelength'] = wavelength * u.nm
    tbl['irradiance'] = mean_irr * u.Unit('W m-2 nm-1')
    tbl.meta.update({
        'EVENT': num,
        'DATEOBS': event['time obj'].iso,
        'GOES': str(event['goes']),
        'YEARDOY': f'{year}{day}',
        'SOD0': float(sod0),
        'SOD1': float(sod1),
        'NSPEC': int(n_times),
        'SOURCE': 'EVE L2B EVS',
        'METHOD': 'nanmean; MEGS-A ok; SC_FLAGS=0',
    })
    tbl.write(ecsv_path, format='ascii.ecsv', overwrite=True)
    return ecsv_path


def main():
    OUTPUT.mkdir(parents=True, exist_ok=True)
    mason = parse_mason_table()

    # Download unique EVS days first
    unique_days = sorted({
        (year, day)
        for e in mason
        for year, day, _ in days_in_window(e['time obj'], *preflare_sod_window(e['time obj']))
    })
    for year, day in tqdm(unique_days, desc='ensure EVS files'):
        ensure_evs(year, day)

    meta_rows = []
    wave_tbl = None
    for event in tqdm(mason, desc='average + plot'):
        event_time = event['time obj']
        year, day = year_doy(event_time)
        sod0, sod1 = preflare_sod_window(event_time)
        paths_evs = [(evs_path(y, d), offset)
                     for y, d, offset in days_in_window(event_time, sod0, sod1)]

        wavelength, mean_irr, n_times = average_spectrum(paths_evs, sod0, sod1)
        num = int(event['num'])
        if mean_irr is None:
            print(f'Event {num}: no good spectra in preflare window '
                  f'SOD {sod0:.0f}–{sod1:.0f}')
            continue

        if wave_tbl is None:
            wave_tbl = table.Table()
            wave_tbl['wavelength'] = wavelength * u.nm
        wave_tbl[f'event_{num:02d}'] = mean_irr * u.Unit('W m-2 nm-1')

        plot_path = OUTPUT / f'event_{num:02d}_preflare_fe13.html'
        plot_spectrum(wavelength, mean_irr, event, sod0, sod1, n_times, plot_path)
        ecsv_path = save_spectrum_ecsv(
            wavelength, mean_irr, event, sod0, sod1, n_times, year, day,
        )

        meta_rows.append({
            'num': num,
            'time': event_time.iso,
            'goes': event['goes'],
            'year_doy': f'{year}{day}',
            'sod0': sod0,
            'sod1': sod1,
            'n_spectra': n_times,
            'plot': str(plot_path.relative_to(REPO)),
            'ecsv': str(ecsv_path.relative_to(REPO)),
        })

    meta_tbl = table.Table(meta_rows)
    wave_path = OUTPUT / 'mason16_preflare_mean_spectra.ecsv'
    meta_path = OUTPUT / 'mason16_preflare_spectrum_meta.ecsv'
    wave_tbl.write(wave_path, format='ascii.ecsv', overwrite=True)
    meta_tbl.write(meta_path, format='ascii.ecsv', overwrite=True)
    print(f'Wrote {len(meta_rows)} spectrum plots/ECSV to {OUTPUT}')
    print(f'Wrote {wave_path}')
    print(f'Wrote {meta_path}')


if __name__ == '__main__':
    main()
