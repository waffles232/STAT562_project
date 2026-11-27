# Many-sites grid: tests two ideas from the four-truths run.
#  1. If XY is always kept (keep_xy = TRUE: selection only over XZ and YZ),
#     does naive's main failure go away?
#  2. With many small sites (large K), does the full model's ML estimate of the
#     common odds ratio drift away from 0 and undercover, and does
#     Mantel-Haenszel (method "mh") fix it?
#
#   Rscript run_manysites.R <reps> [<reps for K = 50>]
#   e.g. Rscript run_manysites.R 1000 250
#
# Grid: truth 4 x keep_xy 2 x rule 2 x K {3, 6, 12, 20, 50} x beta 4 x
# n {30, 60, 120, 250, 500, 1000} = 1,920 settings, four methods each.
# Larger K repeats the 3-site pattern of true_probs() (site k has the effects
# of site ((k - 1) %% 3) + 1).
#
# Seeds. Settings 1-320 are the old grid of run_simulation.R (keep_xy = FALSE,
# K = 3 or 6, n up to 500), with the same setting numbers, so they reproduce
# summary_200.csv for reps 1-200 (beyond rep 200 they are new draws of the
# same seed scheme). Other keep_xy = FALSE settings are numbered from 321. Each
# keep_xy = TRUE setting has its own number but takes the seed of its FALSE
# twin (seed_id), so the two see the same tables and differ only in selection;
# full and mh are therefore identical between twins.
#
# Runs one task per setting on all but one core; each finished setting is saved
# in results/manysites_parts_<reps>/, so a stopped run resumes where it left
# off. A replication that errors is logged and skipped; the run continues.
# Writes:
#   results/raw_manysites_<reps>.rds       one row per replication and method
#   results/summary_manysites_<reps>.csv   summary per setting and method
#   results/errors_manysites_<reps>.csv    any replication that errored

args   <- commandArgs(trailingOnly = TRUE)
R_REPS <- if (length(args) >= 1) as.integer(args[1]) else 200
R_K50  <- if (length(args) >= 2) as.integer(args[2]) else R_REPS
stopifnot(R_REPS < 1e4, R_K50 < 1e4)   # the seed scheme leaves room for 9,999 reps

library(parallel)
source("R/pipeline_functions.R")

old_grid <- expand.grid(               # exactly as in run_simulation.R
  n = c(30, 60, 120, 250, 500), beta = c(0, 0.3, 0.5, 0.7), K = c(3, 6),
  rule = c("AIC", "BIC"), eps = 0.5, truth = TRUTHS, stringsAsFactors = FALSE)
old_grid$setting <- seq_len(nrow(old_grid))

g <- expand.grid(
  n = c(30, 60, 120, 250, 500, 1000), beta = c(0, 0.3, 0.5, 0.7),
  K = c(3, 6, 12, 20, 50), rule = c("AIC", "BIC"), eps = 0.5, truth = TRUTHS,
  keep_xy = c(FALSE, TRUE), stringsAsFactors = FALSE)
key <- function(d) paste(d$n, d$beta, d$K, d$rule, d$truth)
g$setting <- old_grid$setting[match(key(g), key(old_grid))]
g$setting[g$keep_xy] <- NA
new_ids <- which(is.na(g$setting) & !g$keep_xy)
g$setting[new_ids] <- nrow(old_grid) + seq_along(new_ids)
g$seed_id <- g$setting
tw <- which(g$keep_xy)
g$seed_id[tw]  <- g$setting[!g$keep_xy][match(key(g[tw, ]), key(g[!g$keep_xy, ]))]
g$setting[tw]  <- max(g$setting, na.rm = TRUE) + seq_along(tw)
g$mh <- TRUE
g$reps <- ifelse(g$K == 50, R_K50, R_REPS)
stopifnot(!anyNA(g$setting), !anyDuplicated(g$setting), !anyNA(g$seed_id))
sim_grid <- g[order(g$setting), ]

part_dir <- sprintf("results/manysites_parts_%d", R_REPS)
dir.create(part_dir, recursive = TRUE, showWarnings = FALSE)
part_file <- function(id) file.path(part_dir, sprintf("s%04d.rds", id))

# Biggest tables first, so the slow K = 50 settings do not finish last.
todo <- sim_grid$setting[!file.exists(part_file(sim_grid$setting))]
todo <- todo[order(-sim_grid$K[match(todo, sim_grid$setting)], todo)]

N_CORES <- max(1, detectCores() - 1)
cat(sprintf("%s  %d settings (%d to run), reps %d (K = 50: %d), %d cores\n",
            format(Sys.time()), nrow(sim_grid), length(todo), R_REPS, R_K50, N_CORES))
t0 <- Sys.time()

run_setting <- function(id) {
  s <- sim_grid[sim_grid$setting == id, ]
  errs <- list()
  rows <- lapply(seq_len(s$reps), function(r) tryCatch(simulate_one(s, r), error = function(e) {
    errs[[length(errs) + 1]] <<- data.frame(setting = id, rep = r, message = conditionMessage(e))
    NULL
  }))
  res <- list(raw = do.call(rbind, rows), errors = do.call(rbind, errs))
  saveRDS(res, part_file(id))
  nrow(res$errors) %||% 0L
}
`%||%` <- function(a, b) if (is.null(a)) b else a

if (length(todo)) {
  cl <- makeCluster(N_CORES)
  invisible(clusterEvalQ(cl, source("R/pipeline_functions.R")))
  clusterExport(cl, c("sim_grid", "part_file", "part_dir", "run_setting", "%||%"))
  # Batches of 2 * N_CORES settings keep the log moving.
  batches <- split(todo, ceiling(seq_along(todo) / (2 * N_CORES)))
  n_done <- 0
  for (b in batches) {
    n_err <- tryCatch(unlist(parLapplyLB(cl, b, run_setting)),
                      error = function(e) { cat("BATCH ERROR:", conditionMessage(e), "\n"); NA })
    n_done <- n_done + length(b)
    el <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
    cat(sprintf("%s  %d/%d settings, K = %s, %.1f min elapsed, errored reps in batch: %s\n",
                format(Sys.time(), "%H:%M:%S"), n_done, length(todo),
                paste(unique(sim_grid$K[match(b, sim_grid$setting)]), collapse = ","),
                el, sum(n_err)))
  }
  stopCluster(cl)
}

parts  <- lapply(sim_grid$setting, function(id) if (file.exists(part_file(id))) readRDS(part_file(id)))
missing <- sim_grid$setting[vapply(parts, is.null, TRUE)]
if (length(missing)) cat("MISSING settings (not saved):", paste(missing, collapse = " "), "\n")
raw  <- do.call(rbind, lapply(parts, `[[`, "raw"))
errs <- do.call(rbind, lapply(parts, `[[`, "errors"))
raw  <- merge(raw, sim_grid[, setdiff(names(sim_grid), "reps")], by = "setting")
raw  <- raw[order(raw$setting, raw$rep, raw$method), ]
saveRDS(raw, sprintf("results/raw_manysites_%d.rds", R_REPS))
write.csv(if (is.null(errs)) data.frame(setting = integer(), rep = integer(), message = character()) else errs,
          sprintf("results/errors_manysites_%d.csv", R_REPS), row.names = FALSE)

summ <- summarise_results(raw)
summ$seed_id <- sim_grid$seed_id[match(summ$setting, sim_grid$setting)]
summ$n_err   <- if (is.null(errs)) 0 else as.vector(table(factor(errs$setting, levels = sim_grid$setting))[as.character(summ$setting)])
write.csv(summ, sprintf("results/summary_manysites_%d.csv", R_REPS), row.names = FALSE)
cat(sprintf("%s  Done in %.1f minutes. %d errored replications. Saved results/*manysites_%d*\n",
            format(Sys.time()), as.numeric(difftime(Sys.time(), t0, units = "mins")),
            if (is.null(errs)) 0L else nrow(errs), R_REPS))
