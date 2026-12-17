import numpy as np
from scipy import interpolate


def clean_axes(
    axes,
    remove_spines=["right", "top"],
    ticksize=11.0,
    spine_width=None,
    tick_width=None,
):
    """A couple basic changes I often make to pyplot axes. If input is an
    iterable of axes (e.g. from plt.subplots()), apply recursively."""
    if hasattr(axes, "__iter__"):
        for a in axes:
            clean_axes(
                a,
                remove_spines=remove_spines,
                ticksize=ticksize,
                tick_width=tick_width,
                spine_width=spine_width,
            )
    else:
        if spine_width is not None and tick_width is None:
            tick_width = spine_width
        for r in remove_spines:
            axes.spines[r].set_visible(False)
        axes.tick_params(
            axis="both",
            which="both",  # applies to major and minor
            **{r: False for r in remove_spines},  # remove ticks
            **{"label%s" % r: False for r in remove_spines},  # remove labels
            width=tick_width,
        )
        for ticks in axes.get_yticklabels():
            ticks.set_fontsize(ticksize)
        for ticks in axes.get_xticklabels():
            ticks.set_fontsize(ticksize)
        if spine_width is not None:
            for s in ["top", "bottom", "left", "right"]:
                axes.spines[s].set_linewidth(spine_width)


def sigmoid(x, floor, ceil, offset, slope=0.075):
    return floor + (ceil - floor) * (1 - 1 / (1 + np.exp((x - offset) * slope)))


def inverse_transform(x, y):
    """Generate a sampling function from a distribution that recreates the relationship
    between the given x and y vectors. Since this method assumes the underlying data is
    actually a distribution, with x representing bin edges, an additional 0 edge will be
    added before the first position. Additionally, the y vector is normalized such that it
    sums to 1, so that probability can be distributed properly across the range.
    """
    x = np.concatenate([[0], x])
    cum = np.zeros(len(x))
    cum[1:] = np.cumsum(y / np.sum(y))
    inv_cdf = interpolate.interp1d(cum, x)
    return inv_cdf
