# Weak-confounder grid: does selection undercover even when XY is kept?
# Truth "weak_conf" (see true_probs): XZ strong, YZ weak (yz_w), same sign
# pattern, so YZ is a real confounder. Dropping YZ pools over it and biases
# beta upward (about +0.17 at yz_w = 0.3, +0.27 at 0.5). A weak YZ is hard to
# detect, so selection often drops it: the Leeb-Potscher case. The full model
# holds the truth here, so it is the benchmark. XY is always kept (keep_xy).
#
#   Rscript run_weakconf.R <reps>        e.g. Rscript run_weakconf.R 200
#
# Grid: yz_w {0.3, 0.5} x beta {0, 0.5} x K {3, 6} x rule {AIC, BIC} x
# n {30, 60, 120, 250, 500, 1000} = 96 settings, numbered from 6001 so seeds
# never repeat earlier runs. Methods: naive, split, full, mh.
# Writes:
#   results/raw_weakconf_<reps>.rds  results/summary_weakconf_<reps>.csv
#   (summary adds yz_w and yz_kept = share of reps whose model kept YZ)

args   <- commandArgs(trailingOnly = TRUE)
R_REPS <- if (length(args) >= 1) as.integer(args[1]) else 200
stopifnot(R_REPS < 1e4)

library(parallel)
source("R/pipeline_functions.R")

g <- expand.grid(
  n = c(30, 60, 120, 250, 500, 1000), beta = c(0, 0.5), K = c(3, 6),
  rule = c("AIC", "BIC"), yz_w = c(0.3, 0.5), eps = 0.5, truth = "weak_conf",
  keep_xy = TRUE, stringsAsFactors = FALSE)
g$setting <- 6000 + seq_len(nrow(g))
g$mh <- TRUE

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
dir.create("results", showWarnings = FALSE)
saveRDS(raw, sprintf("results/raw_weakconf_%d.rds", R_REPS))
summ <- summarise_results(raw)
summ$yz_w <- g$yz_w[match(summ$setting, g$setting)]
yk <- aggregate(yz_kept ~ setting + method, data = raw, FUN = mean)
summ$yz_kept <- round(yk$yz_kept[match(paste(summ$setting, summ$method),
                                       paste(yk$setting, yk$method))], 3)
write.csv(summ, sprintf("results/summary_weakconf_%d.csv", R_REPS), row.names = FALSE)
cat(sprintf("Done in %.1f min; %d replications errored. Saved results/summary_weakconf_%d.csv\n",
            as.numeric(difftime(Sys.time(), t0, units = "mins")), n_err, R_REPS))
