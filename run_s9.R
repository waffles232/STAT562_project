# Split wins, scenario 9: the K = 50 settings of run_manysites.R, rerun with
# more replications. Same grid, methods (naive, split, full, mh) and
# simulate_one() as run_manysites.R, but new setting numbers 15001+ so no seed
# repeats. Each keep_xy = TRUE setting takes its keep_xy = FALSE twin's seed
# (seed_id), as in run_manysites.R.
#
#   Rscript run_s9.R <reps>        e.g. Rscript run_s9.R 1000
#
# Grid: truth 4 x keep_xy 2 x rule 2 x beta {0, 0.3, 0.5, 0.7} x
# n {30, 60, 120, 250, 500, 1000}, K = 50 = 384 settings, 15001-15384.
# Writes the harness files results/raw_s9_<reps>.rds, summary_s9_<reps>.csv,
# errors_s9_<reps>.csv, and results/summary_s9_classic_<reps>.csv in the
# columns of run_manysites.R (summarise_results()).

args   <- commandArgs(trailingOnly = TRUE)
R_REPS <- if (length(args) >= 1) as.integer(args[1]) else 50

source("R/pipeline_functions.R")
source("R/split_wins_common.R")
source("R/split_wins_filter.R")

g <- expand.grid(                     # the K = 50 rows of run_manysites.R's grid
  n = c(30, 60, 120, 250, 500, 1000), beta = c(0, 0.3, 0.5, 0.7),
  K = 50, rule = c("AIC", "BIC"), eps = 0.5, truth = TRUTHS,
  keep_xy = c(FALSE, TRUE), stringsAsFactors = FALSE)
g <- g[order(g$keep_xy), ]
g$setting <- 15000L + seq_len(nrow(g))
key <- function(d) paste(d$n, d$beta, d$rule, d$truth)
g$seed_id <- g$setting[!g$keep_xy][match(key(g), key(g[!g$keep_xy, ]))]
g$mh <- TRUE
stopifnot(!anyNA(g$seed_id), all(g$seed_id[!g$keep_xy] == g$setting[!g$keep_xy]))
rownames(g) <- NULL

res <- run_scenario(g, sim_manysites, "s9", R_REPS, exports = "R/split_wins_filter.R")

# Summary in run_manysites.R's columns. summarise_results() reads the truth
# model's name from `truth`, so the numeric truth is swapped for the label.
cl <- res$raw
cl$truth <- g$truth[match(cl$setting, g$setting)]
cl <- cl[!cl$error, ]
summ <- summarise_results(cl)
summ$seed_id <- g$seed_id[match(summ$setting, g$setting)]
summ$n_err   <- vapply(summ$setting, function(id) sum(res$errors$setting == id), 0L)
write.csv(summ, sprintf("results/summary_s9_classic_%d.csv", R_REPS), row.names = FALSE)
