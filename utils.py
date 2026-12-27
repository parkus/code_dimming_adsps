from datetime import timedelta
from pathlib import Path
import sys
import warnings

import numpy as np
import pandas as pd
from astropy import time
from matplotlib import pyplot as plt


def interp_along_dim(x, xp, yp, axis=0):
    """
    Interpolate values in array yp assuming each subarray along the specified
    axis gives values for a different function of the xp values.

    Parameters
    ----------
    x
    xp : must be presorted!
    yp
    axis

    Returns
    -------
    array where the first dimension is len(x) and the remaining dimensions
    are those of yp except the "axis" dimension

    x values that are outside of the xp range will be given the value of xp at the endpoints

    """

    yp = np.moveaxis(yp, axis, 0)
    new_dims = [len(x)] + list(yp.shape[1:])
    result = np.zeros(new_dims)

    i = np.searchsorted(xp, x)
    left = (i == 0)
    right = (i == len(xp))
    between = ~(left | right)

    if not np.all(between):
        warnings.warn("interp_along_dim is interpolating some points beyond the range of the interpolation grid. Assigning values at the endpoints.")

    bi, bx = i[between], x[between]
    frac = (bx - xp[bi-1]) / (xp[bi] - xp[bi-1])
    frac_array = np.outer(frac, np.ones(new_dims[1:]))
    result[between,...] = yp[bi-1,...] + frac_array*(yp[bi,...] - yp[bi-1,...])

    result[left,...] = yp[0,...]
    result[right,...] = yp[-1,...]
    result = np.moveaxis(result, 0, axis)
    return result


def eve_integral(w0, w1, w, f):
    dw = np.diff(w)
    assert np.allclose(dw, dw[0])
    dw = dw[0]
    we = np.append(w - dw/2, w[-1] + dw/2)
    F = dw*f
    cF = np.cumsum(F, axis=1)
    cF = np.insert(cF, 0, 0, axis=1)
    F0, F1 = interp_along_dim(np.array((w0,w1)), we, cF, axis=1).T
    return F1 - F0


def click_coords(fig=None, timeout=600.):
    if fig is None:
        fig = plt.gcf()

    xy = []
    def onclick(event):
        if not event.inaxes:
            fig.canvas.stop_event_loop()
        else:
            xy.append([event.xdata, event.ydata])

    cid = fig.canvas.mpl_connect('button_press_event', onclick)
    fig.canvas.start_event_loop(timeout=timeout)
    fig.canvas.mpl_disconnect(cid)
    return np.array(xy)


def _event_sheet_columns(aliases, numeric=()):
    """Columns of the Event Details sheet, renamed by aliases {sheet header: name}."""
    # the sheet's loader and its cache live with the paper's scripts
    paper_scripts = Path(__file__).resolve().parents[1] / 'paper dimming validation' / 'scripts'
    if str(paper_scripts) not in sys.path:
        sys.path.append(str(paper_scripts))
    from event_sheet import load_event_sheet, select_columns

    return select_columns(load_event_sheet(), aliases, numeric=numeric)


def event_sheet_duplicates():
    """
    Events marked as duplicates in the Event Details sheet (its Duplicate of column).

    Returns
    -------
    dict of {event number: number of the event it duplicates}
    """
    sheet = _event_sheet_columns({'EventNo': 'num', 'Duplicate of': 'original'},
                                 numeric=('num', 'original'))
    marked = sheet[sheet['original'].notna()]
    return {int(n): int(orig) for n, orig in zip(marked['num'], marked['original'])}


def event_sheet_times(event_numbers):
    """
    Adopted event times from the Event Details sheet (its M16 Date and M16 Time
    columns). These equal the times listed in Mason+2016 except where the sheet was
    corrected (event 7).

    Parameters
    ----------
    event_numbers : M16 event numbers

    Returns
    -------
    astropy Time array, in the order of event_numbers
    """
    sheet = _event_sheet_columns({'EventNo': 'num', 'M16Date': 'date', 'M16Time': 'time'},
                                 numeric=('num',))
    by_num = {int(n): pd.Timestamp(f'{d} {t}').isoformat()
              for n, d, t in zip(sheet['num'], sheet['date'], sheet['time'])}
    return time.Time([by_num[int(n)] for n in event_numbers], format='isot', scale='utc')


def preflare_sod_window(event_time):
    """
    Quiescent window used for the Fe XIII fluxes and density of an event: 3 to 2 h
    before the listed event time.

    Parameters
    ----------
    event_time : astropy Time

    Returns
    -------
    sod0, sod1 : start and end in seconds from 0 h UT on the event's date. Negative
        values fall on the previous day; use days_in_window to find the daily files.
    """
    dt = event_time.datetime
    seconds_from_start_of_day = dt.hour * 3600 + dt.minute * 60 + dt.second
    sod0 = seconds_from_start_of_day - 3600 * 3
    sod1 = sod0 + 3600
    return sod0, sod1


def days_in_window(event_time, sod0, sod1):
    """
    Daily files needed to cover a window that may cross midnight.

    Parameters
    ----------
    event_time : astropy Time
    sod0, sod1 : window in seconds from 0 h UT on the event's date

    Returns
    -------
    list of (year, doy, offset) : year and day of year as strings, and the seconds to
        add to that day's seconds of day to count from 0 h UT on the event's date
    """
    midnight = event_time.datetime.replace(hour=0, minute=0, second=0, microsecond=0)
    days = []
    for i in range(int(sod0 // 86400), int(sod1 // 86400) + 1):
        date = midnight + timedelta(days=i)
        days.append((date.strftime('%Y'), date.strftime('%j'), i * 86400))
    return days
