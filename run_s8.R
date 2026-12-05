# Split-wins scenario 8: larger model space.
# A second binary stratifier W, so the table is 2 x 2 x K x 2 (X, Y, Z, W).
# Full model: all six two-way terms (XY, XZ, YZ, XW, YW, ZW). Backward
# selection by AIC or BIC over the five nuisance terms, XY always kept
# (32 candidate models instead of 4). Methods: naive (select and fit on all
# data), split (select on half A, fit on half B), full (no selection).
# Functions: R/split_wins_models.R (true_probs_w, select_back_w, xy_interval_w,
# check_mle_w, s8_sim).
#
#   Rscript run_s8.R <reps>        e.g. Rscript run_s8.R 2000
#
# Truth. No three-way term, so the conditional XY log odds ratio given (Z, W)
# is exactly beta (checked: the full model fitted to the true expected counts
# gives beta to 1e-12 at K = 3, 6 and beta = 0, 0.5).
#  - yz_w = 0, the brief's truth: only XZ (pattern of true_probs "current") and
#    YW (weight 0.5) are real. W term: YW, so W predicts the outcome and a
#    kept or dropped YW changes the adjustment set on the Y side. Caveat found
#    in the pilot (Dec 5, 2026): with only XZ and one W term there is no path
#    from X to Y other than XY, so the XY odds ratio is collapsible under every
#    candidate model. The XY coefficient fitted to the true expected counts
#    equals beta in all 32 candidates (max deviation 3e-6 with YW, 2e-4 with
#    XW, fit tolerance). Selection can then change only the variance, not the
#    target, for either W term; the arm tests whether a 32-model search alone
#    harms naive.
#  - yz_w = 0.4, an added arm: the same truth plus a weak YZ (0.4 * (0, 1, -1)),
#    so Z is a real confounder that selection may drop, now among 32 models.
#    This is the arm where selection can bias beta (as in scenario 7).
#
# Grid: yz_w {0, 0.4} x beta {0, 0.5} x K {3, 6} x n {120, 250, 500} x
# rule {AIC, BIC} = 48 settings, numbered from 14001. Writes
# results/raw_s8_<reps>.rds, results/summary_s8_<reps>.csv (plus yz_kept,
# w_kept, mean number of terms and the most frequent model per method) and
# results/errors_s8_<reps>.csv. The raw file has the selected model per row.

args <- commandArgs(trailingOnly = TRUE)
REPS <- if (length(args) >= 1) as.integer(args[1]) else 50

source("R/pipeline_functions.R")
source("R/split_wins_common.R")
source("R/split_wins_models.R")

g <- expand.grid(n = c(120, 250, 500), beta = c(0, 0.5), K = c(3, 6),
                 rule = c("AIC", "BIC"), yz_w = c(0, 0.4), eps = 0.5,
                 w_term = "Y:W", w_w = 0.5, stringsAsFactors = FALSE)
g$setting <- 14000L + seq_len(nrow(g))

res <- run_scenario(g, s8_sim, "s8", REPS, exports = "R/split_wins_models.R")

# Selection summaries per setting and method.
raw  <- res$raw[!res$raw$error %in% TRUE, ]
key  <- function(d) paste(d$setting, d$method)
summ <- res$summary
for (v in c("yz_kept", "w_kept", "n_terms")) {
  a <- aggregate(raw[[v]], list(setting = raw$setting, method = raw$method), mean)
  summ[[v]] <- round(a$x[match(key(summ), key(a))], 3)
}
top <- aggregate(model ~ setting + method, data = raw, FUN = function(m) {
  t <- sort(table(m), decreasing = TRUE)
  sprintf("%s %.2f", names(t)[1], t[[1]] / length(m))
})
summ$top_model <- top$model[match(key(summ), key(top))]
write.csv(summ, sprintf("results/summary_s8_%d.csv", REPS), row.names = FALSE)
