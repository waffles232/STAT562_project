# Scenario functions for the split-wins significance filter (scenarios 1, 2, 6)
# and the fifty-site rerun (scenario 9). Source after R/pipeline_functions.R
# and R/split_wins_common.R. Uses only existing functions (select_back,
# xy_interval, simulate_one); changes none of them.

GOOD_STATUS <- c("exists", "boundary_estimable")

# One harness row from an xy_interval()-shaped result.
#   reported: the method states an interval; failed: the fit it needed has no
#   usable MLE (not estimable, error) or never ran when it was needed.
#   covers_all: a failed fit is a miss; a non-report is the claim beta = 0.
sw_row <- function(method, iv, reported, failed, truth, extra = list()) {
  good_iv <- reported && !failed
  covers  <- if (failed) FALSE else if (reported) (iv$lo <= truth & truth <= iv$hi) %in% TRUE else truth == 0
  data.frame(method = method, reported = reported,
             est = if (good_iv) iv$est else NA_real_, se = if (good_iv) iv$se else NA_real_,
             lo = if (good_iv) iv$lo else NA_real_, hi = if (good_iv) iv$hi else NA_real_,
             truth = truth, failed = failed, covers_all = covers,
             status = if (is.null(iv$status) || is.na(iv$status)) NA_character_ else iv$status,
             extra, stringsAsFactors = FALSE)
}

# Scenarios 1, 2, 6. s needs n, beta, K, rule, truth, eps, setting (seed_id optional).
#   naive    reports when XY survives backward selection on all data;
#            interval from the selected model on all data.
#   full     reports when the full-model Wald test of beta rejects at 5%
#            (|est / se| > 1.96); interval from the full model.
#   split    reports when XY survives selection on half A (share eps);
#            interval from the model selected on A, fitted on half B.
#   full_all always reports the full-model interval (no selection).
# All four see the same table; the split uses the same draws as simulate_one().
sim_filter <- function(s, r) {
  sw_seed(s, r)
  cells  <- make_cells(s$K)
  counts <- as.vector(rmultinom(1, s$n, true_probs(s$beta, s$K, s$truth)))

  sel   <- select_back(counts, cells, s$rule)
  naive <- xy_interval(counts, cells, sel$terms)       # kept = FALSE when XY dropped

  person <- rep(seq_along(counts), counts)
  inA    <- runif(length(person)) < s$eps
  cA <- tabulate(person[inA],  nbins = length(counts))
  cB <- tabulate(person[!inA], nbins = length(counts))
  selA  <- select_back(cA, cells, s$rule)
  split <- xy_interval(cB, cells, selA$terms)

  full     <- xy_interval(counts, cells, FULL_TERMS)
  full_ok  <- full$status %in% GOOD_STATUS && is.finite(full$se) && full$se > 0
  full_rej <- full_ok && abs(full$est / full$se) > qnorm(0.975)

  b <- s$beta
  out <- rbind(
    sw_row("naive", naive, naive$kept, naive$kept && !(naive$status %in% GOOD_STATUS), b,
           list(xy_kept = naive$kept, yz_kept = "Y:Z" %in% sel$terms, xz_kept = "X:Z" %in% sel$terms)),
    sw_row("full", full, full_rej, !full_ok, b,
           list(xy_kept = full_rej, yz_kept = TRUE, xz_kept = TRUE)),
    sw_row("split", split, split$kept, split$kept && !(split$status %in% GOOD_STATUS), b,
           list(xy_kept = split$kept, yz_kept = "Y:Z" %in% selA$terms, xz_kept = "X:Z" %in% selA$terms)),
    sw_row("full_all", full, TRUE, !full_ok, b,
           list(xy_kept = TRUE, yz_kept = TRUE, xz_kept = TRUE)))
  out$setting    <- s$setting
  out$rep        <- r
  out$zero_cells <- sum(counts == 0)
  out$zero_B     <- sum(cB == 0)
  out
}

# Scenario 9: simulate_one() unchanged (it sets the same seed as sw_seed()),
# its rows recast to the harness columns. The original columns (kept, status,
# se, heur_fail, zero_cells, yz_kept) are kept for summarise_results().
sim_manysites <- function(s, r) {
  d <- simulate_one(s, r)
  good <- d$kept & d$status %in% GOOD_STATUS
  d$reported   <- d$kept
  d$failed     <- d$kept & !(d$status %in% GOOD_STATUS)
  d$truth      <- s$beta
  d$covers_all <- ifelse(!d$kept, s$beta == 0,
                         ifelse(good, (d$lo <= s$beta & s$beta <= d$hi) %in% TRUE, FALSE))
  # Non-reported and failed rows carry no interval in the harness columns
  # (est/lo/hi of a failed fit are NA or infinite already).
  d$lo[!good] <- NA; d$hi[!good] <- NA; d$est[!good] <- NA
  rownames(d) <- NULL
  d
}
