import warnings

import numpy as np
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