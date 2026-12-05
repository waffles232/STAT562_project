# Shared harness for the split-wins scenarios (run_s1.R ... run_s9.R).
# Source after R/pipeline_functions.R (it uses SEED from there).
#
# A scenario script builds a grid (one row per setting, unique integer column
# `setting`; optional `seed_id` and per-row `reps`) and a function
# sim_fun(s, r) that simulates one replication of setting row s and returns a
# data.frame with one row per method and at least these columns:
#   setting, rep, method,
#   reported    logical: did the method report an interval
#   est, lo, hi NA when not reported
#   truth       true value of the quantity that was reported (NA if none)
#   failed      logical: the fit failed or its MLE does not exist
#   covers_all  logical or NA: the cov_all score, where a non-report counts as
#               the claim that the value is 0 (NA where it has no meaning)
# Extra columns are kept in the raw file.
#
# Seeds. Every sim_fun starts with sw_seed(s, r), which sets
#   SEED * 1e6 + seed_id * 1e4 + r      (seed_id defaults to the setting number)
# so a run is reproducible from setting and replication alone, and reps must
# stay below 10,000. Setting numbers already used: 1-1920 (run_simulation.R,
# run_manysites.R), 5001-5288 (run_xyz.R), 6001-6096 (run_weakconf.R).
# Split-wins blocks: S1 7001+, S2 8001+, S3 9001+, S4 10001+, S5 11001+,
# S6 12001+, S7 13001+, S8 14001+, S9 15001+.
#
# run_scenario() runs one task per setting on a PSOCK cluster, saves each
# finished setting in results/<tag>_parts_<reps>/ (a stopped run resumes), and
# writes results/raw_<tag>_<reps>.rds, results/summary_<tag>_<reps>.csv and
# results/errors_<tag>_<reps>.csv. A replication that errors is logged in the
# errors file and also kept as failure rows (failed = TRUE, error = TRUE,
# covers_all = FALSE), one per method seen in that setting, so it is never
# dropped silently. Each part file stores its grid row and replication count;
# on resume a part file that does not match is recomputed.

SW_REQUIRED <- c("setting", "rep", "method", "reported", "est", "lo", "hi",
                 "truth", "failed", "covers_all")

sw_seed <- function(s, r) {
  seed_id <- if (is.null(s$seed_id) || is.na(s$seed_id)) s$setting else s$seed_id
  stopifnot(r >= 1, r < 1e4)
  set.seed(SEED * 1e6 + seed_id * 1e4 + r)
  if (exists(".fit_cache")) rm(list = ls(.fit_cache), envir = .fit_cache)   # fits are cached per table
  invisible(seed_id)
}

# Run every replication of one setting; returns list(raw, errors, secs).
sw_run_setting <- function(s, sim_fun, reps) {
  t0 <- proc.time()[["elapsed"]]
  errs <- list(); err_reps <- integer()
  rows <- lapply(seq_len(reps), function(r) tryCatch({
    d <- sim_fun(s, r)
    miss <- setdiff(SW_REQUIRED, names(d))
    if (length(miss)) stop("sim_fun output lacks: ", paste(miss, collapse = ", "))
    d$error <- FALSE
    d
  }, error = function(e) {
    errs[[length(errs) + 1]] <<- data.frame(setting = s$setting, rep = r, message = conditionMessage(e))
    err_reps <<- c(err_reps, r)
    NULL
  }))
  raw <- sw_bind(rows)
  if (length(err_reps)) {
    meth <- if (is.null(raw)) "error" else unique(raw$method)
    fail <- expand.grid(method = meth, rep = err_reps, stringsAsFactors = FALSE)
    fail$setting <- s$setting; fail$reported <- FALSE
    fail$est <- NA_real_; fail$lo <- NA_real_; fail$hi <- NA_real_; fail$truth <- NA_real_
    fail$failed <- TRUE; fail$covers_all <- FALSE; fail$error <- TRUE   # a failure is a miss
    raw <- sw_bind(list(raw, fail))
  }
  list(raw = raw, errors = do.call(rbind, errs), secs = proc.time()[["elapsed"]] - t0)
}

# rbind that fills columns missing in some pieces with NA.
sw_bind <- function(lst) {
  lst <- Filter(Negate(is.null), lst)
  if (!length(lst)) return(NULL)
  cols <- unique(unlist(lapply(lst, names)))
  do.call(rbind, lapply(lst, function(d) {
    for (cn in setdiff(cols, names(d))) d[[cn]] <- NA
    d[cols]
  }))
}

run_scenario <- function(grid, sim_fun, tag, reps,
                         cores = max(1, parallel::detectCores() - 1),
                         exports = character()) {
  stopifnot(is.data.frame(grid), !is.null(grid$setting), !anyDuplicated(grid$setting),
            !anyNA(grid$setting), reps >= 1, reps < 1e4)
  grid$reps_run <- if (is.null(grid$reps)) reps else ifelse(is.na(grid$reps), reps, grid$reps)
  stopifnot(all(grid$reps_run < 1e4))
  dir.create("results", showWarnings = FALSE)
  part_dir <- sprintf("results/%s_parts_%d", tag, reps)
  dir.create(part_dir, recursive = TRUE, showWarnings = FALSE)
  part_file <- function(id) file.path(part_dir, sprintf("s%05d.rds", id))

  # A part file is reused only if it was made for this very grid row and
  # replication count; any other part file (old code, changed grid) is
  # recomputed and overwritten.
  row_of <- function(id) as.list(grid[grid$setting == id, , drop = FALSE])
  part_ok <- function(id) {
    if (!file.exists(part_file(id))) return(FALSE)
    p <- tryCatch(readRDS(part_file(id)), error = function(e) NULL)
    !is.null(p) && identical(p$reps, row_of(id)$reps_run) && identical(p$s, row_of(id))
  }
  ok <- vapply(grid$setting, part_ok, TRUE)
  stale <- grid$setting[!ok & file.exists(part_file(grid$setting))]
  if (length(stale)) cat("Part files that do not match the grid or reps, recomputed:",
                         paste(stale, collapse = " "), "\n")
  todo <- grid$setting[!ok]
  if (!is.null(grid$K)) todo <- todo[order(-grid$K[match(todo, grid$setting)], todo)]   # big tables first
  cat(sprintf("%s  %s: %d settings (%d to run), reps %d, %d cores\n",
              format(Sys.time(), "%Y-%m-%d %H:%M:%S"), tag, nrow(grid), length(todo), reps, cores))
  t0 <- Sys.time()

  if (length(todo)) {
    files <- normalizePath(c("R/pipeline_functions.R", "R/split_wins_common.R", exports))
    # The task carries grid, sim_fun and part_file to the workers in its own
    # small environment (sim_fun is forced here, so a function defined only
    # in the calling script still reaches the workers).
    task_env <- new.env(parent = globalenv())
    task_env$grid <- grid; task_env$sim_fun <- sim_fun; task_env$part_dir <- part_dir
    task <- function(id) {
      s <- grid[grid$setting == id, , drop = FALSE]
      res <- sw_run_setting(s, sim_fun, s$reps_run)
      res$s <- as.list(s); res$reps <- s$reps_run   # checked on resume
      saveRDS(res, file.path(part_dir, sprintf("s%05d.rds", id)))
      if (is.null(res$errors)) 0L else nrow(res$errors)
    }
    environment(task) <- task_env
    cl <- parallel::makeCluster(cores)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::clusterExport(cl, "files", envir = environment())
    invisible(parallel::clusterEvalQ(cl, for (f in files) source(f)))
    batches <- split(todo, ceiling(seq_along(todo) / (2 * cores)))
    n_done <- 0
    for (b in batches) {
      n_err <- tryCatch(unlist(parallel::parLapplyLB(cl, b, task)),
                        error = function(e) { cat("BATCH ERROR:", conditionMessage(e), "\n"); NA })
      n_done <- n_done + length(b)
      cat(sprintf("%s  %d/%d settings, %.1f min elapsed, errored reps in batch: %s\n",
                  format(Sys.time(), "%H:%M:%S"), n_done, length(todo),
                  as.numeric(difftime(Sys.time(), t0, units = "mins")), sum(n_err)))
    }
  }

  parts <- lapply(grid$setting, function(id) if (part_ok(id)) readRDS(part_file(id)))
  missing <- grid$setting[vapply(parts, is.null, TRUE)]
  if (length(missing)) cat("MISSING settings (not saved):", paste(missing, collapse = " "), "\n")
  raw  <- sw_bind(lapply(parts, `[[`, "raw"))
  errs <- do.call(rbind, lapply(parts, `[[`, "errors"))
  secs <- vapply(parts, function(p) if (is.null(p)) NA_real_ else p$secs, 0)
  # Design columns not already in raw (raw$truth is the numeric true value;
  # a grid column `truth` naming the truth model stays in the grid and summary).
  design <- grid[, setdiff(names(grid), c(names(raw), "reps_run")), drop = FALSE]
  design$setting <- grid$setting
  raw <- merge(raw, design, by = "setting")
  raw <- raw[order(raw$setting, raw$rep, raw$method), ]
  rownames(raw) <- NULL
  attr(raw, "grid") <- grid
  saveRDS(raw, sprintf("results/raw_%s_%d.rds", tag, reps))
  write.csv(if (is.null(errs)) data.frame(setting = integer(), rep = integer(), message = character()) else errs,
            sprintf("results/errors_%s_%d.csv", tag, reps), row.names = FALSE)
  summ <- summarise_sw(raw, grid)
  summ$secs_setting <- round(secs[match(summ$setting, grid$setting)], 2)
  write.csv(summ, sprintf("results/summary_%s_%d.csv", tag, reps), row.names = FALSE)
  # Worker time for one replication of every setting (sum over the grid of
  # seconds per replication); wall time for R reps is about this * R / cores.
  per_rep <- sum(secs / grid$reps_run, na.rm = TRUE)
  cat(sprintf("%s  %s done in %.1f min. %d errored replications. Worker seconds per replication over the grid: %.2f\n",
              format(Sys.time(), "%H:%M:%S"), tag, as.numeric(difftime(Sys.time(), t0, units = "mins")),
              if (is.null(errs)) 0L else nrow(errs), per_rep))
  invisible(list(raw = raw, summary = summ, errors = errs, secs_per_rep = per_rep))
}

# One row per setting and method, merged with the grid's design columns.
#   cov       coverage among reported, non-failed intervals (lo <= truth <= hi)
#   cov_n     number of intervals scored; cov_mcse = sqrt(p (1 - p) / cov_n)
#   cov_all   mean of covers_all over replications where it is not NA
#   med_width median width, bias = mean(est - truth), both over the cov set
sw_mcse <- function(p, N) if (N > 0 && !is.na(p)) sqrt(p * (1 - p) / N) else NA_real_
summarise_sw <- function(raw, grid) {
  summ <- do.call(rbind, lapply(split(raw, list(raw$setting, raw$method), drop = TRUE), function(d) {
    ok  <- d[d$reported %in% TRUE & !(d$failed %in% TRUE) & !is.na(d$lo) & !is.na(d$hi) & !is.na(d$truth), ]
    hit <- ok$lo <= ok$truth & ok$truth <= ok$hi
    cov <- if (nrow(ok)) mean(hit) else NA_real_
    ca  <- d$covers_all[!is.na(d$covers_all)]
    cov_all <- if (length(ca)) mean(ca) else NA_real_
    data.frame(
      setting = d$setting[1], method = d$method[1], n_rep = nrow(d),
      # report_rate leaves out errored replications (counted in n_error and
      # in fail_rate, where an error is a failure).
      report_rate = if (any(!(d$error %in% TRUE))) mean(d$reported[!(d$error %in% TRUE)] %in% TRUE) else NA_real_,
      fail_rate = mean(d$failed %in% TRUE | d$error %in% TRUE),
      n_error = sum(d$error %in% TRUE),
      cov = cov, cov_n = nrow(ok), cov_mcse = sw_mcse(cov, nrow(ok)),
      cov_all = cov_all, cov_all_n = length(ca), cov_all_mcse = sw_mcse(cov_all, length(ca)),
      med_width = if (nrow(ok)) median(ok$hi - ok$lo) else NA_real_,
      bias = if (nrow(ok)) mean(ok$est - ok$truth) else NA_real_,
      stringsAsFactors = FALSE)
  }))
  design <- grid[, setdiff(names(grid), c("reps_run", setdiff(names(summ), "setting"))), drop = FALSE]
  summ <- merge(design, summ, by = "setting")
  summ <- summ[order(summ$setting, summ$method), ]
  num <- vapply(summ, is.double, TRUE)
  summ[num] <- lapply(summ[num], function(v) round(v, 4))
  rownames(summ) <- NULL
  summ
}
