# svd-wls-alasso

R code for the paper

Aydın, D. and Yılmaz, E. Estimation of high-dimensional linear mixed-effects models via singular value decomposition and weighted adaptive penalization. Submitted to *Statistica Sinica*.

The method removes the random effects with a projection obtained from the SVD of the random-effects design matrix, and then estimates the fixed effects by an adaptive LASSO with subject-level weights (WLS-ALASSO). The scripts reproduce the simulation study (Section 5) and the PBC example (Section 6), together with the tables and figures of the paper and the Supplementary Material.

## Files

| File | Content |
|---|---|
| `da2_simulation.R` | Simulation study. Fits WLS-ALASSO, SVD-ALASSO, lmmlasso, splmm and the oracle estimator, and saves the results in `sim_output/`. |
| `da2_sim_figures.R` | Tables and figures of the simulation study from the saved results. Output in `sim_output/paper/`. |
| `da2_realdata_pbc.R` | PBC example (`pbcseq` data in the R package survival): model fits, bootstrap selection frequencies and patient-level cross-validation. Output in `pbc_output/`. |
| `da2_pbc_figures.R` | Tables and figures of the PBC example from the saved results. Output in `pbc_output/paper/`. |
| `install_packages.R` | Installs the R packages used by the scripts. |

## Requirements

R with the packages glmnet, MASS, splmm, survival and lmmlasso. lmmlasso is archived on CRAN, and version 0.1-2 is used. Run `install_packages.R` once to install them.

## How to run

Set the working directory to the folder of the scripts and run them in this order.

```r
source("da2_simulation.R")     # long run; uses parallel cores
source("da2_sim_figures.R")
source("da2_realdata_pbc.R")
source("da2_pbc_figures.R")
```

The two figure scripts do not fit any model. They only read the saved results, so they can be run again without repeating the simulation or the PBC analysis.

In `da2_simulation.R`, setting `pilot <- TRUE` gives a short timing run with two settings and three replications. The paper uses `pilot <- FALSE`, 200 replications for WLS-ALASSO, SVD-ALASSO and the oracle estimator, and 30 replications for lmmlasso and splmm, because these two methods are much slower. The seeds are fixed in the scripts.

## License

MIT License. See `LICENSE`.
