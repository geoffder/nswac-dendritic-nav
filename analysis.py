"""Measures used to summarize the Figure 3 simulations."""

import numpy as np
from scipy.signal import find_peaks


def tvec(vm, dt):
    return np.arange(len(vm)) * dt


def count_spikes(vm, dt, win=(100, 400), prominence=20, max_width=5):
    """Dendritic spikes: narrow peaks (half-width < `max_width` ms) standing at least `prominence`
    mV above the surrounding voltage within `win` (ms). Unlike a fixed voltage threshold, this
    excludes small ripples on a depolarized plateau."""
    t = tvec(vm, dt)
    w = (t >= win[0]) & (t <= win[1])
    return len(find_peaks(vm[w], prominence=prominence, width=(None, max_width / dt))[0])


def depolarization(vm, dt, win=(150, 340), bsln=(50, 95)):
    """Plateau depolarization: median voltage over `win` minus the mean over the baseline `bsln`."""
    t = tvec(vm, dt)
    return float(np.median(vm[(t >= win[0]) & (t <= win[1])]) - vm[(t >= bsln[0]) & (t <= bsln[1])].mean())
