"""Runs single trials of the WAC model, with somatic current injection or a visual stimulus
driving the bipolar cell inputs, recording membrane voltage and [Ca2+] from the soma and
evenly spaced sites along the recorded dendrite."""

import gc
from neuron import h
import numpy as np

from wac import WAC

h.load_file("stdrun.hoc")


def spot_fn(radius, val, centre=(0.0, 0.0)):
    """Stimulus intensity at (X, Y) (μm, soma at the origin) for a circular spot."""
    cx, cy = centre
    return lambda X, Y: val * (((X - cx) ** 2 + (Y - cy) ** 2) <= radius ** 2)


def run_trial(config, cond="ctrl", step=None, spot=None):
    """One trial. `step`: dict(delay, dur, amp, tstop) for a somatic IClamp (`configs.STEP_PROTOCOL`).
    `spot`: dict(radius, val, mul, t0, dur, tstop) (`configs.SPOT_PROTOCOL`), centred on the soma, or
    `at` μm along the recorded dendrite if it has that key (`configs.DEND_SPOT_PROTOCOL`). The model is first
    run for `t_settle` ms, which is not recorded (time 0 of the recordings is the end of settling)."""
    if len(list(h.allsec())):
        raise RuntimeError("sections left over from a previous model")
    proto = step if step is not None else spot
    pre = config["t_settle"]
    wac = WAC(config, cond)

    if step is not None:
        ic = h.IClamp(wac.soma(0.5))
        ic.delay, ic.dur, ic.amp = step["delay"] + pre, step["dur"], step["amp"]
    if spot is not None:
        centre = wac.dend_xy(wac.rec, spot["at"]) if "at" in spot else (0.0, 0.0)
        rates = wac.bp_rates(spot_fn(spot["radius"], spot["val"], centre), spot["mul"])
        wac.release(rates, spot["t0"] + pre, spot["dur"])

    L = config["morphology"]["dend_len"]
    rec_x = np.arange(0, L + 1, config["rec_spacing"])
    recs = {"soma": {}, "dend": {}}
    for k, ref in [("vm", "_ref_v"), ("cai", "_ref_cai")]:
        recs["soma"][k] = h.Vector().record(getattr(wac.soma(0.5), ref))
        recs["dend"][k] = [h.Vector().record(getattr(wac.rec["sec"](x / L), ref)) for x in rec_x]

    h.finitialize(config["v_init"])
    h.continuerun(proto["tstop"] + pre)

    k0 = int(round(pre / config["dt"]))
    data = {
        "soma": {k: np.array(v)[k0:] for k, v in recs["soma"].items()},
        "dend": {k: np.array([np.array(v)[k0:] for v in vs]) for k, vs in recs["dend"].items()},
        "rec_x": rec_x,
    }
    for n in ["soma", "dend"]:
        data[n]["cai"] *= 1000  # mM -> μM
    wac.teardown()
    del wac, recs
    if step is not None:
        del ic
    gc.collect()
    return data
