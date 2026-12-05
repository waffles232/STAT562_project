# Split wins, scenario 1: significance filter.
# An interval is reported only when XY is judged present:
#   naive    XY survives backward selection (AIC or BIC) on all data
#   full     the full-model Wald test of beta rejects at 5% on all data
#   split    XY survives selection on half A; interval from half B
#   full_all the full-model interval on every replication (no selection)
# Score: cov = coverage among reported intervals; cov_all = a non-report is
# the claim beta = 0. See R/split_wins_filter.R (sim_filter).
#
#   Rscript run_s1.R <reps>        e.g. Rscript run_s1.R 2000
#
# Grid: beta {0, 0.1, 0.2, 0.3, 0.5} x K {3, 6} x n {60, 120, 250, 500, 1000}
# x rule {AIC, BIC}, truth "current", eps 0.5 = 100 settings, 7001-7100.
# Writes results/raw_s1_<reps>.rds, summary_s1_<reps>.csv, errors_s1_<reps>.csv.

args   <- commandArgs(trailingOnly = TRUE)
R_REPS <- if (length(args) >= 1) as.integer(args[1]) else 50

source("R/pipeline_functions.R")
source("R/split_wins_common.R")
source("R/split_wins_filter.R")

g <- expand.grid(n = c(60, 120, 250, 500, 1000), beta = c(0, 0.1, 0.2, 0.3, 0.5),
                 K = c(3, 6), rule = c("AIC", "BIC"), truth = "current", eps = 0.5,
                 stringsAsFactors = FALSE)
g$setting <- 7000L + seq_len(nrow(g))

run_scenario(g, sim_filter, "s1", R_REPS, exports = "R/split_wins_filter.R")
