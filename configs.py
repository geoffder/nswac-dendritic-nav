"""Model parameters and protocols used to generate the simulations in Figure 3 and the dendritic spot
supplementary figure.

Densities are in S/cm^2, lengths in microns, times in ms, and currents in nA.
Distance-dependent values are sigmoid scaling dicts, evaluated at path distance `x`
from the soma as:

    start + (stop - start) * (1 - 1 / (1 + exp((x - offset) * slope)))
"""

from copy import deepcopy

V_INIT = -60  # [mV] also the leak reversal
DT = 0.1  # [ms] integration time step
T_SETTLE = 300  # [ms] simulated before each trial (not recorded), so every condition starts at rest

# Toy bowtie (B/K) alWAC: two mirror-image fans of unbranched dendrites, one leaving each
# side of the soma. The outermost dendrite of one fan is recorded.
MORPHOLOGY = {
    "soma_diam": 10,  # soma length and diameter
    "n_per_side": 4,  # dendrites per fan
    "spread": 12,  # [deg] angle between neighbouring dendrites in a fan
    "dend_len": 1000,
    "dend_diam": 0.325,
    "nseg": 51,
}

# Leak of 12.5 μS/cm^2 (Rm 80 kΩ cm^2): fit to the somatic responses to spots centred up to 600 μm along the
# dendrite (paired marching, control and TTX). Thicker dendrites or a lower Ra also pass more of a distal PSP to the
# soma, but make the dendritic spikes visible there.
PASSIVE = {"Ra": 100, "cm": 1, "eleak_HHst": V_INIT, "gleak_HHst": 1.25e-5}

# Distal enrichment of Nav (HHst, Poleg-Polsky & Diamond, 2016). No somatic Nav.
NAV_DENSITY = {"start": 0.0, "stop": 0.1, "offset": 300, "slope": 0.025}

# Uniform high threshold Kv3.1 (HT, Wang et al., 1998), in the soma and dendrites
KV_DENSITY = 0.03

# Reduced Kv, approximating the Cs+/TEA internal solution: fraction of Kv remaining, 0.25 in
# the soma, with the block spreading into the dendrite (recovering to 2/3, i.e. 0.02 S/cm^2).
KV_BLOCK = {"start": 0.25, "stop": 2 / 3, "offset": 300, "slope": 0.025}

# T- and L-type Ca (HHst) with submembrane Ca2+ accumulation (cad)
CA_SOMA = {"gtbar_HHst": 0.0, "glbar_HHst": 0.0003}
CA_DEND = {"gtbar_HHst": 0.0003, "glbar_HHst": 0.0003, "taur_cad": 50}

# Bipolar cell (BC) inputs. Relative density along each dendrite: a sigmoid fit to the ribbon
# synapse distribution of bowtie alWACs (Figure 4F, first 600 μm), times a further decline beyond
# the range of the EM data (`tail`). 44 BCs per dendrite, 35 of them in the first 600 μm
# (ribbons per dendrite in Figure 4F).
BP_DIST = {
    "start": 1,
    "stop": 0.76,
    "offset": 300,
    "slope": 0.025,
    "tail": {"start": 1, "stop": 0.3, "offset": 650, "slope": 0.02},
    "n_per_dend": 44,
}

# Exp2Syn properties of each BC synapse. The weight (30 pS) was set so the spot depolarizes the soma by ~26 mV
# (Figure 1C).
SYN_PROPS = {"tau1": 1.2, "tau2": 3.0, "rev": 0.0, "weight": 30e-6}

# difference of gaussians BC receptive fields (std in μm)
RF_PROPS = {"cntr": {"std": 25, "mul": 1}, "surr": {"std": 60, "mul": 0.2}}

CONDITIONS = ["ctrl", "reduced_Kv", "no_Nav", "no_Nav_reduced_Kv"]


def model_config(seed=0):
    return deepcopy({
        "dt": DT,
        "v_init": V_INIT,
        "celsius": 36.9,
        "t_settle": T_SETTLE,
        "seed": seed,  # Poisson release
        "morphology": MORPHOLOGY,
        "biophys": {
            "soma": {**PASSIVE, "gkbar_HHst": 0.0, "gkmbar_HHst": 0.0, **CA_SOMA},
            "dend": {**PASSIVE, "gkbar_HHst": 0.0, "gkmbar_HHst": 0.0, **CA_DEND},
        },
        "nav_density": NAV_DENSITY,
        "kv_density": KV_DENSITY,
        "kv_block": KV_BLOCK,
        "bp_dist": BP_DIST,
        "syn_props": SYN_PROPS,
        "rf_props": RF_PROPS,
        "px_per_um": 0.5,  # resolution of the receptive field / stimulus grid
        "psn_dt": 3,  # [ms] time bins of Poisson release
        "rec_spacing": 50,  # [μm] between recording sites on the recorded dendrite
    })


# Figure 3B: somatic current injection (IClamp). The amplitude matches the somatic
# depolarization evoked by the spot (median over 150-340 ms, from the pre-step baseline).
STEP_PROTOCOL = {"delay": 100, "dur": 250, "amp": 0.1, "tstop": 500}

# Figure 3C: 200 μm diameter spot centred on the soma. Each trial is a separate seed.
SPOT_PROTOCOL = {"radius": 100, "val": 3, "mul": 0.01, "t0": 100, "dur": 250, "tstop": 500}
SPOT_SEEDS = [0, 1, 2, 3, 4]
EXAMPLE_SEED = 1  # trial shown in Figure 3C

# Supplementary figure: the Figure 3C spot centred `at` μm along the recorded dendrite instead of on the soma
# (it also covers part of the neighbouring dendrite in the same fan), at a range of intensities: multiples of
# the Figure 3C spot intensity `val`, i.e. of every BC's release rate. Run at each of `DEND_SPOT_DISTANCES`
# (`dict(DEND_SPOT_PROTOCOL, at=d)`).
DEND_SPOT_PROTOCOL = {**SPOT_PROTOCOL, "at": 400}
DEND_SPOT_DISTANCES = [200, 300, 400]  # [μm]
DEND_SPOT_GAINS = [0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1, 2, 4, 8]
DEND_SPOT_EXAMPLE_GAINS = [0.05, 1, 8]  # example trials shown (seed `EXAMPLE_SEED`)

# Figure 3B, C: dendritic recording site, along the outermost dendrite of one fan. Within the range
# of the dendritic imaging sites (~420-575 μm; Figure 2B at 530 μm).
DEND_REC_SITE = 600  # [μm]
