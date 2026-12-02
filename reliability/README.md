# Stress–strength reliability under the Dhillon distribution

R code and anonymized data for *Bias-Corrected Stress–Strength Reliability Estimation under the Dhillon Distribution*, by Pedro Luiz Ramos, Ricardo Puziol de Oliveira, Lucas Osses and José Luis Pérez.

## Reproduce the paper

The analysis uses only packages supplied with R and was run with R 4.6.0. Open a terminal in this folder and run

```sh
Rscript --vanilla run.R
```

To use six workers, run `Rscript --vanilla run.R 6`. In an interactive R session, set this folder as your working directory and run `source("run.R")`.

The program checks the fitting criteria, standard errors and bias coefficient, then generates all numerical summaries, eight LaTeX tables and both panels of Figure 1. It overwrites the reference CSV files in `results/`.

For the engine study alone, run the following in R.

```r
source("scripts/dhillon.R")
source("scripts/application.R")
application()
```

## Data and results

`data/engine_intervals.csv` contains 64 intervals for Machine A and 65 for Machine B. Each row gives an anonymous machine label, the chronological interval number and the time in calendar days from the end of a diesel-engine repair to the next stoppage, including idle time.

| Paper | File under `results/` |
| --- | --- |
| Tables 1–4, parameter estimates | `parameters.csv` |
| Tables 5–6, ordering probability and interval coverage | `stress_strength.csv` |
| Table 7, engine fits and bootstrap KS diagnostics | `engines.csv` |
| Comparison of the engines, including grouped times | `comparison.csv` |
| Table 8, model selection criteria | `criteria.csv` |
| Generated tables and figure panels | `tables/*.tex`, `SurvivalMachineA.pdf`, `SurvivalMachineB.pdf` |

Coverage is reported only for the MLE and Cox–Snell Wald intervals.

## Scripts and seeds

- `dhillon.R` defines the distribution, nine estimators, and the bounded reliability integral with 160-point Gauss–Legendre quadrature. The fitted coordinates are (log θ, β). Design pairs are (β, θ).
- `simulation.R` uses 10,000 replications and a Mersenne Twister seed of 2025 + n for each sample size. The two populations are sampled independently. Standardized draws are shared across methods and parameter settings.
- `application.R` uses seeds 2026 and 2027 for the engines. Each of the 10,000 bootstrap samples is fitted by maximum likelihood with the same Cox–Snell correction. For the grouped likelihood, intervals are rounded to the nearest day.
- `tables.R` formats the eight tables. `verify.R` compares the fits with the lifetime-scale criteria using `optim` and checks the reliability integral and its standard error. `verify_bias.R` checks the analytical bias coefficient by numerical integration.

