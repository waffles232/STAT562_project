# Split wins, scenario 2: significance filter on many sparse sites.
# Same methods as scenario 1 (naive, full, split, full_all; see run_s1.R and
# sim_filter in R/split_wins_filter.R). Under truth "neither" selection can
# drop the site terms, so half B may fit a small model on a collapsed table.
#
#   Rscript run_s2.R <reps>        e.g. Rscript run_s2.R 1000
#
# Grid: beta {0, 0.1, 0.2, 0.3, 0.5} x K {25, 50} x n {250, 500, 1000} x
# rule {AIC, BIC} x truth {current, neither}, eps 0.5 = 120 settings, 8001-8120.
# Writes results/raw_s2_<reps>.rds, summary_s2_<reps>.csv, errors_s2_<reps>.csv.

args   <- commandArgs(trailingOnly = TRUE)
R_REPS <- if (length(args) >= 1) as.integer(args[1]) else 50

source("R/pipeline_functions.R")
source("R/split_wins_common.R")
source("R/split_wins_filter.R")

g <- expand.grid(n = c(250, 500, 1000), beta = c(0, 0.1, 0.2, 0.3, 0.5),
                 K = c(25, 50), rule = c("AIC", "BIC"), truth = c("current", "neither"),
                 eps = 0.5, stringsAsFactors = FALSE)
g$setting <- 8000L + seq_len(nrow(g))

run_scenario(g, sim_filter, "s2", R_REPS, exports = "R/split_wins_filter.R")
