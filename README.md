# Inference after loglinear model selection in sparse tables

STAT 562 project code. A simulation study comparing naive, sample-split and
full-model Wald intervals for a conditional odds ratio after loglinear model
selection, as contingency tables become sparse.

## Requirements
- R 4.5 (tested on 4.5.2)
- R packages: `lpSolveAPI`, `rmarkdown`, `knitr`, and `eMLEloglin` 1.0.1, which is archived on CRAN:

```r
install.packages(c("lpSolveAPI", "rmarkdown", "knitr"))
install.packages(
  "https://cran.r-project.org/src/contrib/Archive/eMLEloglin/eMLEloglin_1.0.1.tar.gz",
  repos = NULL, type = "source"
)
```

- pandoc, to knit the report (`winget install --id JohnMacFarlane.Pandoc` on Windows)

## Running
From a terminal in this folder:

```
Rscript run_simulation.R          # quick check: 200 replications per setting
Rscript run_simulation.R full     # full study: 2,000 replications per setting
Rscript render_report.R           # knits main.Rmd to main.html
Rscript run_manysites.R 1000 150  # many-sites grid: 1,000 reps (150 at K = 50)
```

### Many-sites grid
`run_manysites.R` extends the study to test two ideas: forcing XY into every
candidate model (`keep_xy = TRUE`), and many small sites, where the full
model's ML estimate may be biased and Mantel-Haenszel (`mh`) is the standard
fix. Grid: truth 4 x keep_xy 2 x rule 2 x K {3, 6, 12, 20, 50} x beta 4 x
n {30, 60, 120, 250, 500, 1000}. Larger K repeats the 3-site pattern of
`true_probs()`: site k has the effects of site ((k - 1) mod 3) + 1. Past 26 sites,
sites are labelled Z01, Z02, ... Settings 1-320 keep their old numbers and seeds.
A keep_xy = TRUE setting reuses its FALSE twin's seed, so both see the same
tables. Finished settings are saved one by one, so a stopped run resumes.

## Files
| File | Purpose |
|---|---|
| `R/pipeline_functions.R` | All model, selection, MLE-check and simulation functions |
| `run_simulation.R` | Runs the 320-setting grid (80 settings for each of 4 truths) in parallel; saves to `results/` |
| `main.Rmd` | Report: checks on worked examples, results tables and plots |
| `render_report.R` | Knits `main.Rmd`, locating pandoc if needed |
| `results/summary_<reps>.csv` | Coverage, Monte Carlo SE, failure rates and widths per setting |
| `run_manysites.R` | Runs the 1,920-setting many-sites grid with four methods (naive, split, full, mh) |
| `results/summary_manysites_<reps>.csv` | As above, plus `keep_xy`, `bias`, `med_bias`, `sd_est`, `med_se`, `seed_id`, `n_err` |
| `results/errors_manysites_<reps>.csv` | Replications that errored (skipped, run continued) |

Results are reproducible: each replication sets its own seed from its setting
and replication number, so output does not depend on the number of cores.
