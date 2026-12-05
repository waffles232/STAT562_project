# Split wins, scenario 5: best cut-point.
# X has four ordered levels with a linear trend in the log odds of Y (slope per
# level); Z = K sites with the site effects of truth "current". The analyst
# tries the three cut-points (X "yes" when level >= c), keeps the one with the
# smallest full-model Wald p-value for XY, and reports its 2 x 2 x K log OR.
#   naive      cut on all data; AIC backward selection; selected model, all data
#   naive_bic  as naive with BIC
#   full       cut on all data; full model on all data
#   split      cut on half A; full model on half B
#   fixed      middle cut (c = 2), full model on all data (no selection)
# truth = pseudo-true value of the reported cut: the XY coefficient of the
# homogeneous model fitted to the true expected counts of the collapsed table
# (columns pt1, pt2, pt3; also written to results/pseudotrue_s5.csv).
# See R/split_wins_pick.R (s5_probs) for the true table.
#
#   Rscript run_s5.R <reps>        e.g. Rscript run_s5.R 2000
#
# Grid: slope {0.15, 0.3} x K {3, 6} x n {120, 250, 500, 1000}, eps 0.5
# = 16 settings, 11001-11016.
# Writes results/raw_s5_<reps>.rds, summary_s5_<reps>.csv, errors_s5_<reps>.csv
# and results/pseudotrue_s5.csv.

args   <- commandArgs(trailingOnly = TRUE)
R_REPS <- if (length(args) >= 1) as.integer(args[1]) else 50

source("R/pipeline_functions.R")
source("R/split_wins_common.R")
source("R/split_wins_pick.R")

g <- expand.grid(n = c(120, 250, 500, 1000), slope = c(0.15, 0.3), K = c(3, 6),
                 eps = 0.5, stringsAsFactors = FALSE)
g$setting <- 11000L + seq_len(nrow(g))
for (cc in 1:3) g[[paste0("pt", cc)]] <- mapply(s5_pseudotrue, g$slope, g$K, cc)

dir.create("results", showWarnings = FALSE)
pt <- unique(g[, c("slope", "K", "pt1", "pt2", "pt3")]); rownames(pt) <- NULL
write.csv(pt, "results/pseudotrue_s5.csv", row.names = FALSE)
print(pt)

run_scenario(g, sw_sim_s5, "s5", R_REPS, exports = "R/split_wins_pick.R")
