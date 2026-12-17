"""Batch runners that execute model trials in parallel and save them to hdf5.

Every trial builds a fresh model (seeded by its config) and removes it afterwards, so results
do not depend on the order trials are run in, or on the size of the process pool.
"""

import multiprocessing
from concurrent.futures import ProcessPoolExecutor

import h5py as h5

import configs
from rig import run_trial
from hdf_utils import pack_dataset


def _run(kw):
    return run_trial(**kw)


def run_parallel(jobs, pool_sz=4):
    """Run `run_trial` on each dict of keyword arguments in `jobs`. Unlike multiprocessing.Pool,
    the executor raises (instead of hanging) if a worker dies."""
    with ProcessPoolExecutor(pool_sz, mp_context=multiprocessing.get_context("fork")) as ex:
        return list(ex.map(_run, jobs, chunksize=1))


def step_run(save_path, protocol=configs.STEP_PROTOCOL, conds=configs.CONDITIONS, pool_sz=4):
    """Somatic current step in each model condition (no synaptic input, so one trial each).
    Saved as condition/{soma,dend}/{vm,cai}, with rec_x, the step protocol and model params."""
    conf = configs.model_config()
    res = run_parallel([dict(config=conf, cond=c, step=protocol) for c in conds], pool_sz)
    with h5.File(save_path, "w") as f:
        pack_dataset(f, {c: r for c, r in zip(conds, res)})
        pack_dataset(f, {"protocol": protocol, "params": conf})


def spot_run(save_path, protocol=configs.SPOT_PROTOCOL, seeds=configs.SPOT_SEEDS, conds=("ctrl", "no_Nav"),
             pool_sz=4):
    """Soma-centred spot, one trial per seed, with and without Nav. Saved as
    condition/seed/{soma,dend}/{vm,cai}, with rec_x, the spot protocol and model params."""
    jobs, keys = [], []
    for c in conds:
        for s in seeds:
            jobs.append(dict(config=configs.model_config(seed=s), cond=c, spot=protocol))
            keys.append((c, s))
    res = run_parallel(jobs, pool_sz)
    data = {c: {} for c in conds}
    for (c, s), r in zip(keys, res):
        data[c][s] = r
    with h5.File(save_path, "w") as f:
        pack_dataset(f, data)
        pack_dataset(f, {"protocol": protocol, "params": configs.model_config()})


def dend_spot_run(save_path, protocol=configs.DEND_SPOT_PROTOCOL, gains=configs.DEND_SPOT_GAINS,
                  seeds=configs.SPOT_SEEDS, conds=("ctrl", "no_Nav"), pool_sz=4):
    """Spot centred `protocol["at"]` μm along the recorded dendrite, at each intensity gain (multiple of the
    protocol's `val`), one trial per seed, with and without Nav. Saved as condition/gain/seed/{soma,dend}/{vm,cai},
    with rec_x, the spot protocol, the gains and model params."""
    jobs, keys = [], []
    for c in conds:
        for g in gains:
            for s in seeds:
                spot = dict(protocol, val=protocol["val"] * g)
                jobs.append(dict(config=configs.model_config(seed=s), cond=c, spot=spot))
                keys.append((c, float(g), s))
    res = run_parallel(jobs, pool_sz)
    data = {c: {float(g): {} for g in gains} for c in conds}
    for (c, g, s), r in zip(keys, res):
        data[c][g][s] = r
    with h5.File(save_path, "w") as f:
        pack_dataset(f, data)
        pack_dataset(f, {"protocol": protocol, "gains": [float(g) for g in gains], "params": configs.model_config()})
