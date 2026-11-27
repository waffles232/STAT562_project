# Runs the simulation grid and saves the results. This is the slow step; it is
# kept out of main.Rmd so that knitting the report takes seconds, not hours.
#
# From the VS Code terminal, in the project folder:
#   Rscript run_simulation.R          # quick test: 200 replications per setting
#   Rscript run_simulation.R full     # full study: 2,000 replications per setting
#
# Uses several cores on Windows, Mac and Linux. Writes:
#   results/raw_<reps>.rds        one row per replication and method
#   results/summary_<reps>.csv    coverage, Monte Carlo SE, failure rates, widths

args   <- commandArgs(trailingOnly = TRUE)
FULL   <- length(args) > 0 && args[1] == "full"
R_REPS <- if (FULL) 2000 else 200

library(parallel)
source("R/pipeline_functions.R")

sim_grid <- expand.grid(
  n    = c(30, 60, 120, 250, 500),   # sample size (people)
  beta = c(0, 0.3, 0.5, 0.7),        # true conditional XY log odds ratio
  K    = c(3, 6),                    # number of sites: 12 or 24 cells
  rule = c("AIC", "BIC"),            # selection criterion
  eps  = 0.5,                        # share of people in half A
  truth = TRUTHS,                    # which site effects are real (see true_probs)
  stringsAsFactors = FALSE
)
# truth varies slowest, so settings 1-80 are the original "current" grid with
# their original setting numbers and seeds; the new truths are settings 81-320.
sim_grid$setting <- seq_len(nrow(sim_grid))

N_CORES <- max(1, detectCores() - 1)
jobs <- expand.grid(i = seq_len(nrow(sim_grid)), r = seq_len(R_REPS))
cat(sprintf("%d settings x %d replications = %d tables, on %d cores\n",
            nrow(sim_grid), R_REPS, nrow(jobs), N_CORES))

dir.create("results", showWarnings = FALSE)
t0 <- Sys.time()

cl <- makeCluster(N_CORES)                       # works on Windows too
clusterEvalQ(cl, source("R/pipeline_functions.R"))
clusterExport(cl, "sim_grid")
chunks <- split(seq_len(nrow(jobs)), ceiling(seq_len(nrow(jobs)) / 500))
raw_list <- vector("list", length(chunks))
for (b in seq_along(chunks)) {
  idx <- chunks[[b]]
  raw_list[[b]] <- do.call(rbind, parLapplyLB(cl, idx, function(j, jobs) {
    simulate_one(sim_grid[jobs$i[j], ], jobs$r[j])
  }, jobs = jobs))
  done <- max(idx) / nrow(jobs)
  el <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  cat(sprintf("\r%5.1f%% done, %.1f min elapsed, about %.1f min left   ",
              100 * done, el, el / done - el))
}
stopCluster(cl)
cat("\n")

raw <- merge(do.call(rbind, raw_list), sim_grid, by = "setting")
raw <- raw[order(raw$setting, raw$rep, raw$method), ]
saveRDS(raw, sprintf("results/raw_%d.rds", R_REPS))

summ <- summarise_results(raw)
write.csv(summ, sprintf("results/summary_%d.csv", R_REPS), row.names = FALSE)
cat(sprintf("Done in %.1f minutes. Saved results/raw_%d.rds and results/summary_%d.csv\n",
            as.numeric(difftime(Sys.time(), t0, units = "mins")), R_REPS, R_REPS))
