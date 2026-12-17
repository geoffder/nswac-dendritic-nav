"""Difference of gaussians receptive field masks for the bipolar cell inputs."""
import numpy as np
from scipy import signal
from functools import cache


def ogrid(h, w):
    return np.ogrid[:h, :w]


def radial_distance(h, w, centre=None):
    cx, cy = (int(w / 2), int(h / 2)) if centre is None else centre
    Y, X = ogrid(h, w)
    return np.sqrt((X - cx) ** 2 + (Y - cy) ** 2)


@cache
def gauss_xy(n, std):
    gauss_x = np.arange(n // 2 + 1)
    gauss_y = signal.windows.gaussian(n, std=std)[n // 2 :]
    return gauss_x, gauss_y


def mexi_mask(
    h, w, centre=None, n=1501, cntr_std=50, surr_std=100, cntr_mul=1, surr_mul=1
):
    """Difference of gaussians (centre - surround) receptive field on an h x w grid.
    Each gaussian is normalized to sum to 1 (along its radius) before scaling by its
    multiplier."""
    rad = radial_distance(h, w, centre=centre)
    x, cy = gauss_xy(n, cntr_std)
    _, sy = gauss_xy(n, surr_std)
    cy = cy / np.sum(cy) * cntr_mul
    sy = sy / np.sum(sy) * surr_mul
    return np.interp(rad, x, cy - sy)
