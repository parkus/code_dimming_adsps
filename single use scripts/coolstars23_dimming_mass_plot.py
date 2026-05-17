"""Cool Stars 23 poster and talk plots: Mason16 dimming depth vs mass comparison."""

from pathlib import Path

import numpy as np
from astropy import table
from matplotlib import pyplot as plt
from matplotlib.ticker import LogLocator, NullFormatter

REPO = Path(__file__).resolve().parents[1]
TABLE_PATH = REPO / 'output' / 'mason16_EM_masses_corrected_augmented.ecsv'
OUT_DIR = Path('/Users/parke/Google Drive/Conferences/2026-06 Cool Stars 23')

COLOR = 'C0'
TRANSLUCENT_ALPHA = 0.35
CDAW_POOR_QUALITIES = {'poor', 'very_poor'}
CME_VISIBILITY_POOR = {'narrow', 'not_super_clear_c2_dissipates_c3'}

POSTER_W_PT = 1331
POSTER_H_PT = 940
POSTER_FONT_PT = 42

TALK_FIG_IN = 8.0
TALK_FONT_PT = 22
TALK_DPI = 200

POSTER_CLOSED_S = 240
POSTER_OPEN_S = 360
POSTER_LINE_LW = 5.0
TALK_CLOSED_S = 120
TALK_OPEN_S = 180
TALK_LINE_LW = 2.5

Z_LINE = 3
Z_OPEN = 5
Z_CLOSED = 7


def _is_blank(val):
    if val is None or val == '':
        return True
    if np.ma.is_masked(val):
        return True
    if isinstance(val, (float, np.floating)) and np.isnan(val):
        return True
    return False


def _has_value(val):
    return not _is_blank(val)


def _url_or_none(val):
    return None if _is_blank(val) else str(val)


def _marker_radius_pts(size):
    return float(np.sqrt(size / np.pi) * 1.25)


def _link_rect(ax, x, y, marker_size):
    px, py = ax.transData.transform((x, y))
    r = _marker_radius_pts(marker_size)
    return (px - r, py - r, px + r, py + r)


def _apply_pdf_link_annotations(pdf_path, link_rects):
    """Add URI link annotations; matplotlib set_urls only works for SVG."""
    try:
        from pypdf import PdfWriter
        from pypdf.annotations import Link
    except ImportError:
        print(
            'Warning: pypdf not installed; PDF hyperlinks were not added. '
            'Install with: pip install pypdf'
        )
        return

    if not link_rects:
        return

    writer = PdfWriter()
    writer.append(pdf_path)
    for url, rect in link_rects:
        writer.add_annotation(0, Link(rect=rect, url=url))
    with open(pdf_path, 'wb') as f:
        writer.write(f)


def _closed_translucent(row):
    if _is_blank(row['mass_3d_status']):
        return False
    if str(row['mass_3d_status']) != 'no':
        return False
    if not _is_blank(row['cdaw_quality']) and str(row['cdaw_quality']) in CDAW_POOR_QUALITIES:
        return True
    if not _is_blank(row['cme_visibility']) and str(row['cme_visibility']) in CME_VISIBILITY_POOR:
        return True
    return False


def _plottable_mask(tbl):
    depth_ok = ~tbl['depth'].mask
    fe_ok = ~np.ma.getmaskarray(tbl['Fe XIII mass'])
    return depth_ok & fe_ok


def _log_limits(values, pad=0.12):
    vals = np.asarray(values, dtype=float)
    vals = vals[np.isfinite(vals) & (vals > 0)]
    if vals.size == 0:
        return 1e-1, 1e1
    lo, hi = vals.min(), vals.max()
    log_lo, log_hi = np.log10(lo), np.log10(hi)
    span = log_hi - log_lo
    if span <= 0:
        span = 0.5
    return 10 ** (log_lo - pad * span), 10 ** (log_hi + pad * span)


def _depth_tick_values(xmin, xmax):
    ticks = []
    exp_lo = int(np.floor(np.log10(xmin)))
    exp_hi = int(np.ceil(np.log10(xmax)))
    for exp in range(exp_lo, exp_hi + 1):
        for mult in (1, 2, 3, 5):
            v = mult * 10.0**exp
            if xmin <= v <= xmax:
                ticks.append(v)
    return ticks


def _depth_tick_label(value):
    if value >= 1 and np.isclose(value, round(value)):
        return str(int(round(value)))
    return f'{value:g}'


def _configure_depth_axis(ax, font_pt):
    """Log x: tick marks and labels at 1, 2, 3, 5 in each decade within xlim."""
    xmin, xmax = ax.get_xlim()
    ticks = _depth_tick_values(xmin, xmax)
    ax.set_xticks(ticks)
    ax.set_xticklabels([_depth_tick_label(v) for v in ticks], fontsize=font_pt)


def _style_axes(ax, font_pt):
    ax.set_xscale('log')
    ax.set_yscale('log')
    ax.set_xlabel('Dimming Depth (%)', fontsize=font_pt)
    ax.set_ylabel('Mass (g)', fontsize=font_pt)
    ax.yaxis.set_minor_locator(LogLocator(base=10))
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.tick_params(axis='y', which='major', labelsize=font_pt)
    ax.tick_params(axis='y', which='minor', direction='in')


def _draw_comparison(ax, tbl, *, poster=False, hyperlinks=False, link_specs=None):
    closed_s = POSTER_CLOSED_S if poster else TALK_CLOSED_S
    open_s = POSTER_OPEN_S if poster else TALK_OPEN_S
    line_lw = POSTER_LINE_LW if poster else TALK_LINE_LW

    sub = tbl[_plottable_mask(tbl)]

    for row in sub:
        depth = float(row['depth'])
        fe_mass = float(row['Fe XIII mass'])
        has_cdaw = _has_value(row['mass'])
        cdaw_mass = float(row['mass']) if has_cdaw else None

        closed_trans = _closed_translucent(row)
        draw_closed = has_cdaw and (poster or not closed_trans)
        draw_open = True
        if not draw_closed and not draw_open:
            continue

        closed_alpha = TRANSLUCENT_ALPHA if closed_trans else 1.0

        if has_cdaw and draw_closed and draw_open:
            if poster or not closed_trans:
                line_alpha = TRANSLUCENT_ALPHA if closed_trans else 1.0
                line_ls = ':' if closed_trans else '-'
                ax.vlines(
                    depth,
                    cdaw_mass,
                    fe_mass,
                    color=COLOR,
                    linestyle=line_ls,
                    alpha=line_alpha,
                    zorder=Z_LINE,
                    linewidth=line_lw,
                )

        if draw_open:
            ax.scatter(
                [depth],
                [fe_mass],
                facecolors='white',
                edgecolors=COLOR,
                linewidths=line_lw,
                zorder=Z_OPEN,
                alpha=1.0,
                s=open_s,
            )
            if hyperlinks and link_specs is not None:
                url = _url_or_none(row['lmsal_211_bd_url'])
                if url:
                    link_specs.append((url, depth, fe_mass, open_s))

        if draw_closed:
            ax.scatter(
                [depth],
                [cdaw_mass],
                color=COLOR,
                zorder=Z_CLOSED,
                alpha=closed_alpha,
                s=closed_s,
            )
            if hyperlinks and link_specs is not None:
                url = _url_or_none(row['cdaw_catalog_url'])
                if url:
                    link_specs.append((url, depth, cdaw_mass, closed_s))


def _axis_limits_from_table(tbl, *, talk=False):
    depths, masses = [], []
    sub = tbl[_plottable_mask(tbl)]

    for row in sub:
        depths.append(float(row['depth']))
        masses.append(float(row['Fe XIII mass']))
        if _has_value(row['mass']) and (not talk or not _closed_translucent(row)):
            masses.append(float(row['mass']))

    return _log_limits(depths), _log_limits(masses)


def make_poster(tbl):
    w_in = POSTER_W_PT / 72
    h_in = POSTER_H_PT / 72
    fig, ax = plt.subplots(figsize=(w_in, h_in))
    fig.subplots_adjust(left=0.11, bottom=0.14, right=0.97, top=0.95)

    _style_axes(ax, POSTER_FONT_PT)
    xlim, ylim = _axis_limits_from_table(tbl, talk=False)
    ax.set_xlim(xlim)
    ax.set_ylim(ylim)
    _configure_depth_axis(ax, POSTER_FONT_PT)

    link_specs = []
    _draw_comparison(ax, tbl, poster=True, hyperlinks=True, link_specs=link_specs)
    fig.canvas.draw()
    link_rects = [
        (url, _link_rect(ax, x, y, marker_size))
        for url, x, y, marker_size in link_specs
    ]

    out = OUT_DIR / 'coolstars23_dimming_mass_poster.pdf'
    fig.savefig(out, format='pdf')
    plt.close(fig)
    _apply_pdf_link_annotations(out, link_rects)
    print(f'Wrote {out} ({len(link_rects)} hyperlinks)')


def make_talk(tbl):
    fig, ax = plt.subplots(figsize=(TALK_FIG_IN, TALK_FIG_IN))
    fig.subplots_adjust(left=0.14, bottom=0.14, right=0.96, top=0.96)

    _style_axes(ax, TALK_FONT_PT)
    _draw_comparison(ax, tbl, poster=False, hyperlinks=False)
    xlim, ylim = _axis_limits_from_table(tbl, talk=True)
    ax.set_xlim(xlim)
    ax.set_ylim(ylim)
    _configure_depth_axis(ax, TALK_FONT_PT)

    out = OUT_DIR / 'coolstars23_dimming_mass_talk.png'
    fig.savefig(out, dpi=TALK_DPI)
    plt.close(fig)
    print(f'Wrote {out}')


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    tbl = table.Table.read(TABLE_PATH)
    make_poster(tbl)
    make_talk(tbl)


if __name__ == '__main__':
    main()
