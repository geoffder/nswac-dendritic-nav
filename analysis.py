"""Measures used to summarize the simulations."""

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


def depolarization(vm, dt, win=(150, 340), bsln=(50, 95), stat=np.median):
    """Plateau depolarization: `stat` (median by default) of the voltage over `win` minus the mean over the
    baseline `bsln`. On a spiking dendrite the median is dragged around by the spike afterhyperpolarizations,
    so the time-averaged depolarization (`stat=np.mean`) is used there."""
    t = tvec(vm, dt)
    return float(stat(vm[(t >= win[0]) & (t <= win[1])]) - vm[(t >= bsln[0]) & (t <= bsln[1])].mean())
