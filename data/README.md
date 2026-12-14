# Data

The code reads everything from this folder. Apart from these READMEs, only the
activation curve in `model/` is tracked by git: download `empirical.zip` and
`simulations.zip` from the data deposit
([10.5281/zenodo.25112266](https://doi.org/10.5281/zenodo.25112266)) and unzip
both here, to give the folders below.

| folder | contents |
|---|---|
| `empirical/` | Digitized recordings from the published papers the model is compared against |
| `model/` | Model inputs: the pCa–activation curve of each fibre type |
| `simulations/` | Saved simulation and optimization results used to draw the figures |
| `regenerated/` | Written by the simulation scripts; starts empty |

To redraw the figures you need `empirical/`, `model/` and `simulations/`. To regenerate the simulations you
also need `simulations/`, because each script starts from the deposited
results of the step before it (see the top-level README).
