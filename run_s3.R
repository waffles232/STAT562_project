# Split wins, scenario 3: strongest site.
# Same log odds ratio beta at every site (truth "current", no XYZ). Each site's
# own log OR and Wald interval; the site with the largest estimate is reported.
#   naive  pick and estimate on all data
#   split  pick on half A, that site's interval from half B
#   full   homogeneous-model common beta on all data (no selection)
#   fixed  site 1's own interval on all data (no selection)
# truth = beta for every method. Sites with a zero cell cannot be picked; a
# split site with a zero cell in half B is a failure. See R/split_wins_pick.R.
#
#   Rscript run_s3.R <reps>        e.g. Rscript run_s3.R 2000
#
# Grid: beta {0, 0.5} x K {3, 6, 12} x n per site {50, 100, 200, 400}
# (total n = K x n_site), eps 0.5 = 24 settings, 9001-9024.
# Writes results/raw_s3_<reps>.rds, summary_s3_<reps>.csv, errors_s3_<reps>.csv.

args   <- commandArgs(trailingOnly = TRUE)
R_REPS <- if (length(args) >= 1) as.integer(args[1]) else 50

source("R/pipeline_functions.R")
source("R/split_wins_common.R")
source("R/split_wins_pick.R")

g <- expand.grid(n_site = c(50, 100, 200, 400), beta = c(0, 0.5), K = c(3, 6, 12),
                 truth = "current", eps = 0.5, stringsAsFactors = FALSE)
g$n <- g$K * g$n_site
g$setting <- 9000L + seq_len(nrow(g))

run_scenario(g, sw_sim_s3, "s3", R_REPS, exports = "R/split_wins_pick.R")
