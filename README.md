# CWM-MC

R code for the paper **"Model-based clustering via linear cluster-weighted model with incomplete covariates and censored responses"** by Mehrdad Naderi and Elham Mirfarah.

The CWM-MC is a linear cluster-weighted model for data in which the response is censored (left or right) and some covariates are missing at random. Parameters are estimated by maximum likelihood with an EM algorithm, standard errors are obtained from the outer product of scores, and the fit is checked with normalized randomized survival probability (NRSP) residuals.

## Repository structure

```
.
├── Functions/
│   ├── cwm_mcem_general.r             # CWM-MC estimation (EM), data generation, standard errors, model selection
│   └── Cross-validation Functions.r   # Cross-validated evaluation
└── Code/
    ├── Figure 4.r                     # Reproduces Figure 4 (missing-data pattern)
    ├── Figure 5.r                     # Reproduces Figure 5 (survival summaries by tumour status)
    ├── Cross-validation run.r         # Cross-validation on the real data
    └── Real data fit -- NRSP residuals.r   # Reproduces the results of Section 6
```

## Requirements

- R (version 4.0 or later is recommended).
- The following R packages:

```r
install.packages(c("MASS", "readr", "dplyr", "tidyr", "ggplot2",
                   "patchwork", "survival", "survminer"))
```

If the combined figures fail with an error such as ``Can't find method for generic `&` ``, update `patchwork` and `ggplot2` to their latest versions.

## Data

The application uses the ovarian cancer data of The Cancer Genome Atlas (TCGA), which are freely available from the [cBioPortal for Cancer Genomics](https://www.cbioportal.org/). Download the clinical data file of the ovarian cancer cohort and save it in your working directory. 

## How to use

1. Copy the files to the working directory of your R session, or set it with `setwd("path/to/CWM-MC")`.
2. Replace the path used in `PATH()` (where it appears in the scripts) by your own path.
3. Load the functions:

```r
source("Functions/cwm_mcem_general.r")
source("Functions/Cross-validation Functions.r")
```

4. Run the scripts in `Code/`:

| Script | Reproduces |
|---|---|
| `Figure 4.r` | Figure 4 |
| `Figure 5.r` | Figure 5 |
| `Cross-validation run.r` | Cross-validated evaluation on the real data |
| `Real data fit -- NRSP residuals.r` | Results of Section 6 (model fit and NRSP residual diagnostics) |

## Notes

- File names contain spaces, so wrap them in quotes when you call `source()` or run them from a terminal.
- The cross-validation and NRSP computations fit the model many times and can take a long time. Where a function offers an `ncores` argument, folds can be fitted in parallel (not available on Windows).
- Results of the fitted model depend on the starting values. We recommend running the estimation from several initialisations and keeping the solution with the highest observed-data log-likelihood, and checking convergence of each fit.

## Citation

If you use this code, please cite:

> Naderi, M. and Mirfarah, E. Model-based clustering via linear cluster-weighted model with incomplete covariates and censored responses. *Statistics and Computing*.

