# Split wins, scenario 4: strongest exposure.
# m candidate exposures, each its own independent 2 x 2 x K table (truth
# "current" site effects, n people each). The exposure with the smallest
# full-model Wald p-value for XY is reported.
#   naive      pick on all data; AIC backward selection; selected model, all data
#   naive_bic  as naive with BIC
#   full       pick on all data; full model on all data
#   split      pick on half A; full model on half B
#   fixed      exposure 1, full model on all data (no selection)
# truth = the true beta of the picked exposure. Truths: "all02" (every beta
# 0.2) and "one05" (exposure 1 has beta 0.5, the rest 0; raw column `signal`
# says whether the real signal was picked). See R/split_wins_pick.R.
#
#   Rscript run_s4.R <reps>        e.g. Rscript run_s4.R 2000
#
# Grid: m {5, 10} x n {120, 250, 500} x truth {all02, one05}, K = 3, eps 0.5
# = 12 settings, 10001-10012.
# Writes results/raw_s4_<reps>.rds, summary_s4_<reps>.csv, errors_s4_<reps>.csv.

args   <- commandArgs(trailingOnly = TRUE)
R_REPS <- if (length(args) >= 1) as.integer(args[1]) else 50

source("R/pipeline_functions.R")
source("R/split_wins_common.R")
source("R/split_wins_pick.R")

g <- expand.grid(n = c(120, 250, 500), m = c(5, 10), truth = c("all02", "one05"),
                 K = 3, eps = 0.5, stringsAsFactors = FALSE)
g$setting <- 10000L + seq_len(nrow(g))

res <- run_scenario(g, sw_sim_s4, "s4", R_REPS, exports = "R/split_wins_pick.R")

# How often each method's pick is the real signal (truth "one05").
sig <- res$raw[!is.na(res$raw$signal), ]
if (nrow(sig)) print(aggregate(signal ~ setting + method, data = sig, FUN = mean))
