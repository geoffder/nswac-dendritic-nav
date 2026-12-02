"""Bowtie wide-field amacrine cell (WAC) model.

A single somatic section with two mirror-image fans of long, unbranched dendrites, one fan
leaving each side of the soma. The outermost dendrite of one fan is the recorded dendrite.
Channel densities and bipolar cell (BC) input density are functions of path distance from
the soma (see `configs.py`). Each BC synapse has a difference-of-gaussians receptive field
that converts a visual stimulus into a Poisson release rate.
"""

from neuron import h
import numpy as np

from general_utils import inverse_transform, sigmoid
from geom_utils import mexi_mask
from NetQuanta import NetQuanta


def scaled(x, p):
    """Value of a sigmoid scaling dict `p` at path distance(s) `x` from the soma."""
    return sigmoid(np.asarray(x, dtype=float), p["start"], p["stop"], p["offset"], p["slope"])


class WAC:
    def __init__(self, config, cond="ctrl"):
        """`config` is a model config from `configs.model_config`; `cond` is one of
        `configs.CONDITIONS` (reduced Kv approximates the Cs+/TEA internal solution)."""
        self.p = config
        self.cond = cond
        self.reduced_kv = "reduced_Kv" in cond
        self.no_nav = "no_Nav" in cond
        self.rng = np.random.default_rng(config["seed"])
        h.celsius = config["celsius"]
        h.dt = config["dt"]
        h.steps_per_ms = int(round(1 / config["dt"]))
        self.build()
        self.place_bps()
        self.init_handler = h.FInitializeHandler(self.init_synapses)

    # ---- morphology and channels
    def _section(self, name, L, diam, nseg, bio):
        sec = h.Section(name=name)
        sec.L, sec.diam, sec.nseg = L, diam, nseg
        sec.insert("cad")
        sec.insert("HHst")
        sec.insert("HT")
        for k, v in bio.items():
            setattr(sec, k, v)
        return sec

    def build(self):
        m, bio = self.p["morphology"], self.p["biophys"]
        self.soma = self._section("soma", m["soma_diam"], m["soma_diam"], 1, bio["soma"])
        self.soma.gnabar_HHst = 0.0  # no somatic Nav
        kv_soma = self.p["kv_density"] * (self.p["kv_block"]["start"] if self.reduced_kv else 1.0)
        self.soma.gbar_HT = kv_soma

        # dendrite angles in one fan (outermost first); the other fan is its mirror image
        n = m["n_per_side"]
        fan = [m["spread"] * ((n - 1) / 2 - k) for k in range(n)]
        r_soma = m["soma_diam"] / 2
        self.dends = []
        for side, angles in [(1, fan), (-1, [180.0 - a for a in fan])]:
            origin = np.array([side * r_soma, 0.0])
            for a in angles:
                sec = self._section("dend%i" % len(self.dends), m["dend_len"], m["dend_diam"], m["nseg"],
                                    bio["dend"])
                for seg in sec:
                    x = seg.x * sec.L
                    seg.gnabar_HHst = 0.0 if self.no_nav else float(scaled(x, self.p["nav_density"]))
                    block = scaled(x, self.p["kv_block"]) if self.reduced_kv else 1.0
                    seg.gbar_HT = float(self.p["kv_density"] * block)
                sec.connect(self.soma(0.5 + 0.5 * side))
                d = np.array([np.cos(np.radians(a)), np.sin(np.radians(a))])
                self.dends.append(dict(sec=sec, angle=a, origin=origin, dir=d))
        self.rec = self.dends[0]  # recorded dendrite (outermost of the first fan)

    def dend_xy(self, dend, path):
        """(x, y) position (μm, soma at the origin) of points `path` μm along a dendrite."""
        return dend["origin"] + np.asarray(path)[..., None] * dend["dir"]

    # ---- bipolar cell inputs
    def bp_density(self, x):
        """Relative BC density at path distance(s) `x` from the soma."""
        bp = self.p["bp_dist"]
        return scaled(x, bp) * scaled(x, bp["tail"])

    def place_bps(self):
        """BC synapses at evenly spaced quantiles of the density profile, on every dendrite."""
        L, n = self.p["morphology"]["dend_len"], self.p["bp_dist"]["n_per_dend"]
        syn = self.p["syn_props"]
        x = np.linspace(0, L, int(L * 2))
        locs = inverse_transform(x, self.bp_density(x))(np.linspace(0, 0.999, n))
        self.bp_syns, self.bp_xy, self.bp_dend, self.bp_locs = [], [], [], locs
        for i, d in enumerate(self.dends):
            for s in locs:
                e = h.Exp2Syn(d["sec"](min(s / L, 1.0)))
                e.tau1, e.tau2, e.e = syn["tau1"], syn["tau2"], syn["rev"]
                self.bp_syns.append(dict(syn=e, nq=NetQuanta(e, syn["weight"], delay=0.0)))
                self.bp_xy.append(self.dend_xy(d, s))
                self.bp_dend.append(i)
        self.bp_xy = np.array(self.bp_xy)
        self.bp_dend = np.array(self.bp_dend)

    def init_synapses(self):
        for s in self.bp_syns:
            s["nq"].initialize()

    def clear_synapses(self):
        for s in self.bp_syns:
            s["nq"].clear_events()

    def bp_rates(self, frame_fn, mul):
        """Release rate of each BC for a static stimulus: dot product of its DoG receptive
        field with the stimulus, within ±3.5 surround SDs of the RF centre, times `mul`.
        `frame_fn(X, Y)` gives stimulus intensity at coordinates (μm, soma at the origin)."""
        rf_p, ppu = self.p["rf_props"], self.p["px_per_um"]
        half = int(np.ceil(3.5 * rf_p["surr"]["std"] * ppu))
        n = 2 * half + 1
        rf = mexi_mask(n, n, centre=(half, half), n=int(1501 * ppu) | 1,
                       cntr_std=rf_p["cntr"]["std"] * ppu, surr_std=rf_p["surr"]["std"] * ppu,
                       cntr_mul=rf_p["cntr"]["mul"], surr_mul=rf_p["surr"]["mul"])
        g = (np.arange(n) - half) / ppu
        rates = np.empty(len(self.bp_xy))
        for i, (bx, by) in enumerate(self.bp_xy):
            X, Y = np.meshgrid(bx + g, by + g)
            rates[i] = np.sum(rf * frame_fn(X, Y))
        return rates * mul

    def release(self, rates, t0, dur):
        """Schedule Poisson quantal release (in `psn_dt` bins) at the given rates."""
        dt = self.p["psn_dt"]
        steps = int(dur // dt)
        for r, s in zip(np.clip(rates, 0, None), self.bp_syns):
            s["nq"].add_quanta(self.rng.poisson(np.full(steps, r)), dt, t0=t0)

    def teardown(self):
        """Remove the model's sections and synapses (several models are run in one process)."""
        self.clear_synapses()
        self.init_handler = None
        self.bp_syns, self.dends, self.rec, self.soma = [], [], None, None
