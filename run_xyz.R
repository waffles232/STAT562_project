# XYZ grid: what happens when the odds ratio differs by site?
# Every earlier truth had no three-way term, so the full model (XY, XZ, YZ)
# always contained the truth and splitting could not beat it. Here the true
# table has an XYZ term of size het (see true_probs, truth "xyz"), so every
# fitted model is wrong. The target is beta = the mean of the site log odds
# ratios. Methods: naive, split, full, Mantel-Haenszel (mh) and the
# site-average of the saturated model (sat), whose target is beta exactly.
# het = 0 is the control: the same tables as the "current" truth would give,
# but with the sat method added.
#
#   Rscript run_xyz.R <reps>        e.g. Rscript run_xyz.R 1000
#
# Grid: het {0, 0.3, 0.6} x beta {0, 0.5} x K {3, 6} x rule {AIC, BIC} x
# n {30, 60, 120, 250, 500, 1000} x keep_xy {FALSE, TRUE} = 288 settings.
# Setting numbers start at
# 5001 so seeds never repeat those of run_simulation.R or run_manysites.R.
# Also writes the pseudo-true value per setting: the XY coefficient the
# homogeneous model converges to (fit to the true expected counts), which is
# what full, naive and split estimate when het > 0.
# Writes:
#   results/raw_xyz_<reps>.rds  results/summary_xyz_<reps>.csv
#   results/pseudotrue_xyz.csv

args   <- commandArgs(trailingOnly = TRUE)
R_REPS <- if (length(args) >= 1) as.integer(args[1]) else 200
stopifnot(R_REPS < 1e4)

library(parallel)
source("R/pipeline_functions.R")

g <- expand.grid(
  n = c(30, 60, 120, 250, 500, 1000), beta = c(0, 0.5), K = c(3, 6),
  rule = c("AIC", "BIC"), het = c(0, 0.3, 0.6), eps = 0.5, truth = "xyz",
  keep_xy = c(FALSE, TRUE), stringsAsFactors = FALSE)
# keep_xy = FALSE settings are 5001-5144, as in the first run; each keep_xy =
# TRUE twin is numbered from 5145 but takes its FALSE twin's seed (seed_id), so
# the two see the same tables and differ only in whether selection may drop XY.
g$setting <- 5000 + seq_len(nrow(g))
g$seed_id <- ifelse(g$keep_xy, g$setting - nrow(g) / 2, g$setting)
g$mh <- TRUE; g$sat <- TRUE

# Pseudo-true XY coefficient of the homogeneous model, per (beta, K, het)
pt <- unique(g[, c("beta", "K", "het")]); rownames(pt) <- NULL
pt$pseudo <- mapply(function(b, K, h) {
  cells <- make_cells(K)
  mu <- 1e6 * true_probs(b, K, "xyz", h)
  fit <- suppressWarnings(glm(make_formula(FULL_TERMS), family = poisson,
                              data = cbind(cells, n = mu)))
  unname(coef(fit)["Xyes:Yyes"])
}, pt$beta, pt$K, pt$het)
dir.create("results", showWarnings = FALSE)
write.csv(pt, "results/pseudotrue_xyz.csv", row.names = FALSE)
print(pt)

jobs <- expand.grid(i = seq_len(nrow(g)), r = seq_len(R_REPS))
N_CORES <- max(1, detectCores() - 1)
cat(sprintf("%d settings x %d reps = %d tables, on %d cores\n",
            nrow(g), R_REPS, nrow(jobs), N_CORES))
t0 <- Sys.time()
cl <- makeCluster(N_CORES)
invisible(clusterEvalQ(cl, source("R/pipeline_functions.R")))
clusterExport(cl, "g")
raw_list <- parLapplyLB(cl, seq_len(nrow(jobs)), function(j, jobs) {
  tryCatch(simulate_one(g[jobs$i[j], ], jobs$r[j]), error = function(e) NULL)
}, jobs = jobs)
stopCluster(cl)
n_err <- sum(vapply(raw_list, is.null, TRUE))
raw <- merge(do.call(rbind, raw_list), g, by = "setting")
raw <- raw[order(raw$setting, raw$rep, raw$method), ]
saveRDS(raw, sprintf("results/raw_xyz_%d.rds", R_REPS))
summ <- summarise_results(raw)
summ$het <- g$het[match(summ$setting, g$setting)]
summ$keep_xy <- g$keep_xy[match(summ$setting, g$setting)]
write.csv(summ, sprintf("results/summary_xyz_%d.csv", R_REPS), row.names = FALSE)
cat(sprintf("Done in %.1f min; %d replications errored. Saved results/summary_xyz_%d.csv\n",
            as.numeric(difftime(Sys.time(), t0, units = "mins")), n_err, R_REPS))
