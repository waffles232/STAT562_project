# Split wins, scenario 6: split fraction.
# Scenario 1's significance filter (see run_s1.R) at K = 3 with the share of
# people in the selection half A set to eps = 0.3, 0.5 or 0.7.
# The three eps settings of one (n, beta, rule) share a seed (seed_id = the
# eps = 0.5 setting), so they see the same tables and the same uniform draws;
# only the cut-off for half A differs. naive, full and full_all are therefore
# identical across the three.
#
#   Rscript run_s6.R <reps>        e.g. Rscript run_s6.R 2000
#
# Grid: beta {0, 0.2, 0.5} x n {60, 120, 250, 500, 1000} x rule {AIC, BIC} x
# eps {0.3, 0.5, 0.7}, K = 3, truth "current" = 90 settings, 12001-12090.
# Writes results/raw_s6_<reps>.rds, summary_s6_<reps>.csv, errors_s6_<reps>.csv.

args   <- commandArgs(trailingOnly = TRUE)
R_REPS <- if (length(args) >= 1) as.integer(args[1]) else 50

source("R/pipeline_functions.R")
source("R/split_wins_common.R")
source("R/split_wins_filter.R")

g <- expand.grid(n = c(60, 120, 250, 500, 1000), beta = c(0, 0.2, 0.5),
                 rule = c("AIC", "BIC"), eps = c(0.3, 0.5, 0.7), K = 3,
                 truth = "current", stringsAsFactors = FALSE)
g$setting <- 12000L + seq_len(nrow(g))
key <- paste(g$n, g$beta, g$rule)
twin <- g$setting[g$eps == 0.5]
g$seed_id <- twin[match(key, key[g$eps == 0.5])]

run_scenario(g, sim_filter, "s6", R_REPS, exports = "R/split_wins_filter.R")
