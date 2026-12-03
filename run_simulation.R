# Runs the simulation grid and saves the results. This is the slow step; it is
# kept out of main.Rmd so that knitting the report takes seconds, not hours.
#
# From the VS Code terminal, in the project folder:
#   Rscript run_simulation.R             # quick test: 200 replications per setting
#   Rscript run_simulation.R full        # full study: 2,000 replications per setting
#   Rscript run_simulation.R full fresh  # ignore saved settings and rerun everything
#
# Each setting is saved to results/settings_<reps>/ as soon as it finishes, so an
# interrupted run picks up where it stopped, and adding settings to the grid
# only runs the new ones. Settings 1-80 are the original grid; new settings are
# appended after them so that their seeds, and results, never change.
#
# Uses several cores on Windows, Mac and Linux. Writes:
#   results/raw_<reps>.rds        one row per replication and method
#   results/summary_<reps>.csv    coverage, Monte Carlo SE, failure rates, widths

args   <- commandArgs(trailingOnly = TRUE)
R_REPS <- if ("full" %in% args) 2000 else 200
FRESH  <- "fresh" %in% args

library(parallel)
source("R/pipeline_functions.R")

# ---- Settings grid ----------------------------------------------------------------
N_GRID    <- c(30, 60, 120, 250, 500)   # sample size (people)
BETA_GRID <- c(0, 0.3, 0.5, 0.7)        # true conditional XY log odds ratio
RULES     <- c("AIC", "BIC")            # selection criterion
make_grid <- function(K, scenario) {
  expand.grid(n = N_GRID, beta = BETA_GRID, K = K, rule = RULES, eps = 0.5,
              scenario = scenario, stringsAsFactors = FALSE)
}
# Original grid (settings 1-80): scenario A, K = 3 or 6 sites (12 or 24 cells)
base <- make_grid(c(3, 6), "A")
# Added: K = 12 (48 cells), and scenarios B and C, where selection can help
ext  <- make_grid(c(3, 6, 12), SCENARIOS)
ext  <- ext[!(ext$scenario == "A" & ext$K %in% c(3, 6)), ]
sim_grid <- rbind(base, ext)
sim_grid$setting <- seq_len(nrow(sim_grid))
rownames(sim_grid) <- NULL
DEF_COLS <- c("n", "beta", "K", "rule", "eps", "scenario")

# ---- Saved settings ---------------------------------------------------------------
ck_dir  <- sprintf("results/settings_%d", R_REPS)
ck_file <- function(i) file.path(ck_dir, sprintf("setting_%03d.rds", i))
dir.create(ck_dir, recursive = TRUE, showWarnings = FALSE)

same_def <- function(a, b) isTRUE(all.equal(as.list(a[DEF_COLS]), as.list(b[DEF_COLS]),
                                             check.attributes = FALSE))
is_done <- function(i) {
  if (FRESH || !file.exists(ck_file(i))) return(FALSE)
  ck <- readRDS(ck_file(i))
  same_def(ck$def, sim_grid[i, ]) && nrow(ck$raw) == 3 * R_REPS
}

# One-off: split an existing combined results file into per-setting files, so a
# run made before checkpointing (e.g. the original 80 settings) is reused.
raw_file <- sprintf("results/raw_%d.rds", R_REPS)
if (!FRESH && file.exists(raw_file)) {
  old <- readRDS(raw_file)
  if (is.null(old$scenario)) old$scenario <- "A"
  for (i in intersect(unique(old$setting), sim_grid$setting)) {
    if (file.exists(ck_file(i))) next
    d <- old[old$setting == i, ]
    if (same_def(d[1, ], sim_grid[i, ]) && nrow(d) == 3 * R_REPS)
      saveRDS(list(def = sim_grid[i, ], raw = d[, setdiff(names(d), DEF_COLS)]), ck_file(i))
  }
}

todo <- sim_grid$setting[!vapply(sim_grid$setting, is_done, logical(1))]
N_CORES <- max(1, detectCores() - 1)
cat(sprintf("%d settings in the grid, %d already saved; running %d x %d replications on %d cores\n",
            nrow(sim_grid), nrow(sim_grid) - length(todo), length(todo), R_REPS, N_CORES))

# ---- Run the missing settings -------------------------------------------------------
start_cluster <- function() {
  cl <- makeCluster(N_CORES)                       # works on Windows too
  clusterEvalQ(cl, source("R/pipeline_functions.R"))
  clusterExport(cl, "sim_grid", envir = globalenv())
  cl
}
t0 <- Sys.time()
if (length(todo)) {
  cl <- start_cluster()
  for (b in seq_along(todo)) {
    i <- todo[b]
    for (attempt in 1:3) {                         # a crashed worker restarts the cluster
      raw_i <- tryCatch(
        do.call(rbind, parLapplyLB(cl, seq_len(R_REPS), function(r, i) simulate_one(sim_grid[i, ], r), i = i)),
        error = function(e) {
          message(sprintf("\nSetting %d failed (%s); restarting workers", i, conditionMessage(e)))
          try(stopCluster(cl), silent = TRUE)
          cl <<- start_cluster()
          NULL
        })
      if (!is.null(raw_i)) break
    }
    if (is.null(raw_i)) stop(sprintf("Setting %d failed 3 times; rerun to resume.", i))
    saveRDS(list(def = sim_grid[i, ], raw = raw_i), ck_file(i))
    el <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
    cat(sprintf("\r%d of %d settings done, %.1f min elapsed, about %.1f min left   ",
                b, length(todo), el, el / b * (length(todo) - b)))
  }
  stopCluster(cl)
  cat("\n")
}

# ---- Combine and summarise -------------------------------------------------------------
raw <- do.call(rbind, lapply(sim_grid$setting, function(i) readRDS(ck_file(i))$raw))
raw <- merge(raw, sim_grid, by = "setting")
raw <- raw[order(raw$setting, raw$rep, raw$method), ]
saveRDS(raw, raw_file)

summ <- summarise_results(raw)
write.csv(summ, sprintf("results/summary_%d.csv", R_REPS), row.names = FALSE)
cat(sprintf("Done in %.1f minutes. Saved %s and results/summary_%d.csv\n",
            as.numeric(difftime(Sys.time(), t0, units = "mins")), raw_file, R_REPS))
