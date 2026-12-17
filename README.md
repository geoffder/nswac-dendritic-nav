# nswac-dendritic-nav
Original code for the generation and analysis of the NEURON model data (Figure 3) for the paper **Dendritic Na⁺ channels enable long-range computations in “non-spiking” wide-field amacrine cells**

A toy model of a bowtie (B/K) non-spiking wide-field amacrine cell (nsWAC): a soma with two mirror-image fans of four long, unbranched dendrites. Nav is enriched distally, high-threshold Kv is uniform, and bipolar cell (BC) input density falls off gently with distance from the soma (fit to the EM ribbon synapse distribution of bowtie alWACs, Figure 4F). The model is stimulated by somatic current injection (control, reduced Kv, no Nav) or by a 200 μm spot centred on the soma, and recorded from the soma and one dendrite.

## Contents
| File | Description |
| --- | --- |
| `configs.py` | All model parameters and stimulation protocols used for Figure 3 and the dendritic spot supplementary figure |
| `fig3_simulations.ipynb` | Runs the current step and spot simulations, saving them to hdf5, and plots the model's morphology, BC distribution and receptive fields |
| `fig3_panels.ipynb` | Generates the model panels of Figure 3 (A-C, laid out as in the paper) from the saved simulation data, and summarizes somatic depolarization and dendritic spike counts |
| `dend_spot_supplement.ipynb` | Supplementary figure: the spot centred 200, 300 and 400 μm along the recorded dendrite at a range of intensities, with and without Nav, comparing dendritic and somatic mean depolarization, against intensity (`dend_spot_intensity`) and against total synaptic drive relative to the Figure 3C spot (`dend_spot_vs_drive`), with the data and figures of each distance in its own `<distance>um` subfolder, and a comparison across distances (`dend_spot_distances`) (runs the simulations if their data is not saved yet) |
| `wac.py` | Bowtie WAC model, with BC inputs |
| `rig.py` | Runs single trials with a spot or somatic current injection, and records from the soma and the recorded dendrite |
| `experiments.py` | Parallel batch runners that save results to hdf5 |
| `analysis.py` | Dendritic spike counting and plateau depolarization |
| `NetQuanta.py` | NetCon wrapper for delivering scheduled quantal release events |
| `geom_utils.py` | Difference of gaussians BC receptive fields |
| `schematics.py` | Cell, recording pipette and stimulus schematics for the figure |
| `general_utils.py`, `hdf_utils.py` | Utilities |
| `HHst_noiseless.mod` | Hodgkin-Huxley Nav, leak, and T- and L-type Ca (Poleg-Polsky & Diamond, 2016) |
| `kv31_ht_wang_1998.mod` | High-threshold Kv3.1 (Wang et al., 1998) |
| `cadecay.mod` | Submembrane Ca²⁺ accumulation and decay |

## Requirements
Data for the paper was generated with Python 3.12, NEURON 8.2.6, numpy 1.26, scipy 1.15, h5py 3.12, and matplotlib 3.10.

## Usage
Compile the mechanisms from the repository root:
```sh
nrnivmodl
```
With NEURON 8.2 and GCC ≥ 15 (which defaults to C23), compilation fails with `conflicting types for 'hoc_getarg'`. In that case compile using an older C standard:
```sh
nrnivmodl -incflags "-std=gnu17"
```
Then run `fig3_simulations.ipynb` followed by `fig3_panels.ipynb` (from the repository root, so the compiled mechanisms are found). Simulation data and figures are saved to `output/`. The simulations take about 15 s with 4 processes.

`dend_spot_supplement.ipynb` runs the dendritic spot simulations (about 70 s per distance with 4 processes, saved in `output/model_runs/dend_spot/<distance>um`) for each distance whose data file does not exist yet, or if `overwrite = True`, and otherwise displays the saved data. It also loads the Figure 3 spot data, if present, as a reference.

## Notes
- Soma 10 μm; 8 dendrites (two fans of 4, 12° apart), each 1000 μm long and 0.325 μm in diameter. Dendritic traces are recorded 600 μm along the outermost dendrite of one fan.
- Leak 12.5 μS/cm² (Rm 80 kΩ cm², reversal -60 mV; rest about -69 mV, where the foot of the uniform Kv3.1 adds to the leak). It was fit to the somatic responses to spots centred up to 600 μm along the dendrite.
- 44 BCs per dendrite, 35 of them in the first 600 μm (the range of the EM data). The synaptic weight (30 pS) was set so the spot depolarizes the soma by ~26 mV (Figure 1C).
- Time step 0.1 ms. Each trial starts with 300 ms of unrecorded settling, so every condition starts from its own resting state.
- The 100 pA current step matches the somatic depolarization evoked by the spot (median over 150-340 ms). Without synaptic input the model is deterministic, so steps are run once. Spot trials use seeds 0-4 for Poisson release, and Figure 3C shows seed 1.
- Dendritic spot (supplementary figure): the Figure 3C spot centred 200, 300 or 400 μm along the recorded dendrite (it also drives BCs on the neighbouring dendrites of the same fan), at 0.01-8 times the Figure 3C intensity (scaling every BC's release rate), seeds 0-4. Depolarization is the mean voltage over the plateau, since the median is pulled down by spike afterhyperpolarizations on a spiking dendrite.
