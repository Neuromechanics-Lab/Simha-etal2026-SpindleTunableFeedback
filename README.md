# Biophysical muscle spindle model recovers recorded gamma motor activity and predicts its role in locomotor feedback

Code for

> Simha SN, Sawicki GS, Cope TC, Ting LH. Biophysical muscle spindle model
> recovers recorded gamma motor activity and predicts its role in locomotor
> feedback. *PNAS* (2026). DOI: *to be added*

It draws every data figure in the paper from the deposited simulation results,
and re-runs the simulations and optimizations those results came from.

## Requirements

MATLAB R2022b (the version used for the paper) with these toolboxes:

| toolbox | used for |
|---|---|
| Global Optimization | `patternsearch` in the Figure 1D–E optimizations |
| Optimization | options for `patternsearch` |
| Signal Processing | `butter`, `filtfilt` (model force filter, recorded EMG) |
| Curve Fitting | `csaps`, `fnval` (smoothing the digitized recordings) |
| Statistics and Machine Learning | `corr` |
| Parallel Computing (optional) | `parfor`; without it the loops run serially |

## Data

Download `empirical.zip` and `simulations.zip` from the data deposit
([10.5281/zenodo.25112266](https://doi.org/10.5281/zenodo.25112266)) and unzip both into `data/`.
See [data/README.md](data/README.md) for what goes where. The activation curve
in `data/model/` is included in this repository.

## Quick start

From the repository root in MATLAB:

```matlab
reproduceFigures              % every figure, about a minute, into figures/output/
reproduceFigures({'Fig3'})    % one figure
regenerateSimulations         % re-run the simulations, into data/regenerated/
```

Every script also runs on its own, e.g. `run figures/plotFig3.m`.

## Figures

Figure 1A was assembled by hand from the digitized recordings in
`data/empirical/TaylorTAActivePassive/`. Figures 1B–C are illustrations.

| figure | plot script | deposited results it reads | made by |
|---|---|---|---|
| 1D | `plotFig1D.m` | `OptimizedSimResults_HybridOpt_gDynBspline5_rPotential_Sim1_20260814.mat` | `fig1D_optimizeGammaDrive.m` → `fig1D_simulateOptimum.m` |
| 1E | `plotFig1E.m` | `OptimizedSimResults_HybridOpt_IdealSine_grid_rPotential_Sim1_20260814.mat`, `GammaDriveFwdSim_IdealSinePassive_20260815.mat` | `fig1E_optimizeGammaDrive.m` → `fig1E_simulateOptimum.m`, `fig1E_simulatePassive.m` |
| 2A–C | `plotFig2.m` | `GammaDriveFwdSim{1..4}_20260815.mat` | `fig2ABC_simulate.m` |
| 2D–E | `plotFig2.m` | `GammaStaticSweepResults_20260401.mat` | `fig2DE_gammaStaticSweep.m` |
| 3A–C | `plotFig3.m` | `Figure4Conditions_pdSineLpf10Hz_20260910.mat` | `gains_fitIaGain.m`, `gains_fitPdGains.m` → `fig3_simulate.m` |
| 3D–E | `plotFig3.m` | `GammaStaticSweepBothRefs_20260927.mat` | `fig3DE_gammaStaticVariants.m` |
| 4A | `plotFig4.m` | `Figure5TripAligned_20260820.mat` | `gains_fitIaGain.m` (both arms) → `fig4A_simulate.m` |
| 4B–G | `plotFig4.m` | `PhaseMagnitudeSurface_gDyn_20260820.mat` | `fig4BG_phaseMagnitudeSweep.m` |
| S1 | `plotFigS1.m` | `GammaDriveFwdSim{1,2}_20260817.mat`, `GammaDriveFwdSim3_gDyn6pct_20260817.mat` | `figS1_simulate.m` |
| S2 | `plotFigS2.m` | digitized recordings only | — |
| S3 | `plotFigS3.m` | `IaFbControlTimeSeriesSim{1..4}_20260816.mat` | `figS3_simulate.m` |
| S4 | `plotFigS4.m` | `AlphaVariantSweepBothRefs_20260928.mat` | `figS4_alphaVariants.m` |

Two filenames carry the figure numbers of the preprint (`Figure4Conditions_*`
for Figure 3, `Figure5TripAligned_*` for Figure 4A); they are kept so that the
deposited files keep their original names.

**Figure 2D–E** was drawn from a sweep run before a later change to how the
intrafusal fibres' starting length is set. `fig2DE_gammaStaticSweep.m`
reproduces the published sweep by default and has a one-line setting to re-run
it with the current setting instead; see its header.

## Regenerating the simulations

`regenerateSimulations` runs the scripts in `simulations/` in dependency order.
Each writes to `data/regenerated/`, never to `data/simulations/`, so a re-run
cannot overwrite the deposit. Each script reads its inputs from the deposit by
pinned filename, so every step reproduces its part of the paper from the same
inputs the paper used, and the steps can be run singly or in any order.

```
model_activationCurve                                  activation curve (input to every simulation)

fig1D_optimizeGammaDrive → fig1D_simulateOptimum       Figure 1D
fig1E_optimizeGammaDrive → fig1E_simulateOptimum       Figure 1E
                         → fig1E_simulatePassive       Figure 1E (passive)

Figure 1E optimum, solution 7 (the locomotor condition for everything below)
  → gains_fitIaGain, γ dynamic off → fig3_simulate (with gains_fitPdGains)  Figure 3A–C
                                   → fig3DE_gammaStaticVariants             Figure 3D–E
                                   → figS4_alphaVariants                    Figure S4
                                   → fig4A_simulate, fig4BG_phaseMagnitudeSweep
  → gains_fitIaGain, γ dynamic on  → fig4A_simulate                         Figure 4A
                                   → fig4BG_phaseMagnitudeSweep             Figure 4B–G

fig2ABC_simulate, fig2DE_gammaStaticSweep              Figure 2
figS1_simulate                                         Figure S1
figS3_simulate                                         Figure S3
```

The two Figure 1 optimizations take hours, so `regenerateSimulations` skips
them unless asked (`regenerateSimulations('all')`); the steps after them start
from the deposited optimization results. Everything else takes about 4.5 h in
all. Run times in the script headers were measured on an Apple M2 (8 cores,
16 GB) with an 8-worker parallel pool. If a parallel worker crashes partway
(this happened once, late in a long run), re-run that one script.

Re-run this way, every simulation in the deposit is reproduced: identical for
all but two, which agree to within 0.05% (Figure 1D, where the plotted
best solution agrees to 0.002%) and 0.0002% (Figure 2D–E).
To plot a regenerated result, move it into `data/simulations/` and set the
date or filename in the plot script's settings.

## Repository layout

| folder | contents |
|---|---|
| `model/` | The muscle spindle model, unchanged from its public release (Simha 2026, doi:10.5281/zenodo.21774146; reference 123 of the paper) |
| `functions/` | Simulation, optimization and feedback-control code for this study |
| `simulations/` | One script per simulation or optimization (see above) |
| `figures/` | One plot script per figure; output in `figures/output/` |
| `data/` | Data deposit (see [data/README.md](data/README.md)) |
| `docs/provenance.md` | The development-repository commit and original path of every file |

Each script's header lists its inputs, output, run time and the script that
uses its output.

### A note on the model's force filter

`model/spindle/sarc2spindle_20240310.m` low-pass filters the intrafusal fibre
forces with `cutoff = 300` and `butter(2, cutoff/N/2)`, where `N` is the
sampling rate. Because `butter` takes the cutoff as a fraction of the Nyquist
frequency (`N/2`), this is a 75 Hz filter at the 1 kHz sampling rate used
here, not 300 Hz, applied forwards and backwards with `filtfilt`. The model
is kept exactly as released, so all results use this 75 Hz filter.

## Licence

MIT; see [LICENSE](LICENSE). Please cite the paper if you use this code.
