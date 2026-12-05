# Split-wins scenario 7 (control): threshold confounder.
# Truth "weak_conf" (strong XZ, weak YZ with the same site pattern, so YZ is a
# real confounder), XY kept in every model. The YZ weight shrinks like 1/sqrt(n),
# yz_w = c_yz / sqrt(n), so the test for YZ has about the same power at every n
# and the confounder stays near the selection threshold. Methods naive, split,
# full as in simulate_one(). Ordinary coverage of beta on every replication
# (reported = TRUE always). The prediction: naive and split undercover (a
# dropped confounder is not repaired by splitting), full holds.
#
#   Rscript run_s7.R <reps>        e.g. Rscript run_s7.R 2000
#
# Choice of c_yz. One c cannot serve both rules and both K (the test for YZ has
# K - 1 df, and BIC's penalty grows with log n), so c_yz is set per (rule, K)
# from a pilot (Dec 5, 2026; 200-300 tables per cell, beta = 0.5, XY kept;
# share of tables whose selected model kept YZ at n = 120 / 250 / 500 / 1000):
#   AIC K = 3, c = 6 : 0.42 0.48 0.50 0.44
#   AIC K = 6, c = 10: 0.53 0.64 0.60 0.64
#   BIC K = 3, c = 14: 0.46 0.52 0.52 0.56
#   BIC K = 6, c = 24: 0.12 0.36 0.44 0.50   (no c reaches 30% at n = 120:
#       c = 28..40 gave 0.04-0.13 there while n = 1000 went to 0.72-0.98)
# Other pilot values: AIC K=3 c=5: .39 .41 .40 .34; c=7: .52 .56 .60 .58;
# AIC K=6 c=6: .34 .32 .22 .26; c=12: .58 .69 .72 .82; BIC K=3 c=10: .34 .29
# .28 .14; c=17: .57 .68 .62 .78; BIC K=6 c=14: .12 .14 .05 .06.
# The large BIC c make YZ far from "weak" at small n (c = 24, n = 120:
# yz_w = 2.2); that is the price of a fixed selection rate.
#
# Grid: beta {0, 0.5} x K {3, 6} x n {120, 250, 500, 1000} x rule {AIC, BIC}
# = 32 settings, numbered from 13001. Writes results/raw_s7_<reps>.rds,
# results/summary_s7_<reps>.csv (plus yz_w and yz_kept per method) and
# results/errors_s7_<reps>.csv.

args <- commandArgs(trailingOnly = TRUE)
REPS <- if (length(args) >= 1) as.integer(args[1]) else 50

source("R/pipeline_functions.R")
source("R/split_wins_common.R")
source("R/split_wins_models.R")

S7_C <- c("AIC.3" = 6, "AIC.6" = 10, "BIC.3" = 14, "BIC.6" = 24)
g <- expand.grid(n = c(120, 250, 500, 1000), beta = c(0, 0.5), K = c(3, 6),
                 rule = c("AIC", "BIC"), eps = 0.5, stringsAsFactors = FALSE)
g$c_yz    <- unname(S7_C[paste(g$rule, g$K, sep = ".")])
g$yz_w    <- round(g$c_yz / sqrt(g$n), 4)      # for the summary; s7_sim recomputes it
g$setting <- 13000L + seq_len(nrow(g))

res <- run_scenario(g, s7_sim, "s7", REPS, exports = "R/split_wins_models.R")

# Share of replications whose model kept YZ, per setting and method.
yk <- aggregate(yz_kept ~ setting + method, data = res$raw, FUN = mean)
summ <- res$summary
summ$yz_kept <- round(yk$yz_kept[match(paste(summ$setting, summ$method),
                                       paste(yk$setting, yk$method))], 3)
write.csv(summ, sprintf("results/summary_s7_%d.csv", REPS), row.names = FALSE)
