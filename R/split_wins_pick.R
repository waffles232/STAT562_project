# Split wins, scenarios 3-5: the data picks WHAT is reported.
#   S3 strongest site, S4 strongest exposure, S5 best cut-point.
# Sourced after R/pipeline_functions.R and R/split_wins_common.R (which gives
# sw_seed() and run_scenario()). Each sw_sim_s*() is a sim_fun(s, r) for
# run_scenario(): one grid row s, one replication r, one output row per method.
# New functions only; nothing in pipeline_functions.R is changed.
#
# ---- Output columns (one row per method) -------------------------------------
# setting, rep, method
# reported  the method states an interval (or tried to: a failed fit is still
#           reported = TRUE, failed = TRUE). FALSE when backward selection
#           dropped XY (naive in S4, S5), or when nothing could be picked.
# failed    the fit failed or the MLE of the reported log odds ratio does not
#           exist (status "not_estimable" or "error"), or no candidate could be
#           picked at all. Never dropped: it is a row with failed = TRUE.
# est, se, lo, hi   95% Wald interval; NA unless reported and not failed.
# truth     true value of the quantity actually reported (see each scenario).
# covers    lo <= truth <= hi; NA unless reported and not failed.
# covers_all  scored on every replication: a failed fit is a miss; a non-report
#           (XY dropped) counts as the claim "log OR = 0", a hit only when
#           truth == 0. In S3 nothing is ever dropped, so covers_all differs
#           from covers only by counting failures as misses.
# status    eMLEloglin status ("exists", "boundary_estimable", "not_estimable",
#           "error"), "zero_cell" for a site 2 x 2 with a zero, "none_pickable".
# picked    the site / exposure / cut that was reported. Extra columns per
#           scenario are listed there.
#
# ---- Shared design choices -----------------------------------------------------
# * Halves: each person goes to half A with probability eps (0.5), exactly as
#   simulate_one() splits; split picks on A and estimates on B only.
# * Pick test (S4, S5): the full-model (XY, XZ, YZ) Wald test of XY, p-value
#   2 * pnorm(-|est / se|), from xy_interval(). A candidate whose XY MLE does
#   not exist (not_estimable / error) has no p-value and cannot be picked.
#   Ties: the first candidate wins (which.min / which.max).
# * split fits the FULL model on half B (no selection on A beyond the pick).
# * naive = AIC backward selection (select_back, XY may drop); naive_bic = the
#   same with BIC. Both on the same all-data pick.
# * fixed = a no-selection reference that skips the pick: always candidate 1
#   (S3: site 1's own Wald interval; S4: exposure 1, full model; S5: the middle
#   cut, full model). Scored against that candidate's truth. On dense data it
#   must cover near 95%.

# ---- Helpers ------------------------------------------------------------------

pk_ok_status <- c("exists", "boundary_estimable")

# Split counts into halves A and B, person by person, as simulate_one() does.
pk_halves <- function(counts, eps) {
  person <- rep(seq_along(counts), counts)
  inA    <- runif(length(person)) < eps
  list(A = tabulate(person[inA],  nbins = length(counts)),
       B = tabulate(person[!inA], nbins = length(counts)))
}

# Full-model Wald p-value for XY from an xy_interval() result (NA if no MLE).
pk_pval <- function(iv) {
  if (!isTRUE(iv$kept) || !iv$status %in% pk_ok_status || !is.finite(iv$se)) return(NA_real_)
  2 * pnorm(-abs(iv$est / iv$se))
}

# Index of the smallest (or largest) non-NA value; NA if all are NA.
pk_which <- function(v, fun = which.min) {
  if (all(is.na(v))) NA_integer_ else as.integer(fun(v))
}

# One output row. iv: list with kept, est, se, lo, hi, status (xy_interval shape),
# or NULL when nothing could be picked.
pk_row <- function(method, iv, truth, picked) {
  if (is.null(iv)) {
    reported <- FALSE; failed <- TRUE; status <- "none_pickable"
  } else {
    reported <- isTRUE(iv$kept)
    status   <- if (reported) as.character(iv$status) else "xy_dropped"
    failed   <- reported && !status %in% pk_ok_status
  }
  good <- reported && !failed
  est <- if (good) iv$est else NA_real_
  se  <- if (good) iv$se  else NA_real_
  lo  <- if (good) iv$lo  else NA_real_
  hi  <- if (good) iv$hi  else NA_real_
  covers <- if (good) (lo <= truth && truth <= hi) else NA
  covers_all <- if (failed) FALSE else if (!reported) isTRUE(truth == 0) else covers
  data.frame(method = method, reported = reported, failed = failed,
             est = est, se = se, lo = lo, hi = hi, truth = truth,
             covers = covers, covers_all = covers_all, status = status,
             picked = picked, stringsAsFactors = FALSE)
}

pk_finish <- function(rows, s, r) {
  out <- do.call(rbind, rows)
  out$setting <- s$setting
  out$rep     <- r
  rownames(out) <- NULL
  out[, c("setting", "rep", setdiff(names(out), c("setting", "rep")))]
}

pk_eps <- function(s) if (is.null(s$eps)) 0.5 else s$eps

# ---- S3: strongest site ---------------------------------------------------------
# Truth: true_probs(beta, K, "current"): the same conditional log OR beta at every
# site (no XYZ), site effects as in all earlier runs. Total n = K * n_site (column
# n_site); site sizes follow the true site margins, so they are unequal.
# Each site's own log OR from its 2 x 2 table, Wald SE sqrt(sum 1 / cell).
# Methods:
#   naive  pick the site with the largest log OR on all data, report its Wald
#          interval from the same data.
#   split  pick the largest site log OR on half A, report that site's Wald
#          interval from half B.
#   full   homogeneous model (XY, XZ, YZ) common beta on all data; no selection.
#   fixed  site 1's own Wald interval on all data; no selection.
# truth = beta for every method (every site's true log OR is beta).
# Zero cells: a site whose 2 x 2 table (in the data it is picked on) has a zero
# cell has no finite log OR and cannot be picked; such sites are counted in
# n_undef (all data) and n_undef_A (half A). If no site can be picked, the row
# is failed with status "none_pickable". If split's site has a zero cell in
# half B, the row is failed with status "zero_cell". fixed fails the same way.
# No continuity correction (as sat_interval()).

pk_site_wald <- function(counts, site) {
  m <- matrix(counts, nrow = 4)[, site]   # (no,no) (yes,no) (no,yes) (yes,yes)
  out <- list(kept = TRUE, est = NA_real_, se = NA_real_, lo = NA_real_,
              hi = NA_real_, status = "zero_cell")
  if (any(m == 0)) return(out)
  out$est <- log(m[4] * m[1] / (m[2] * m[3])); out$se <- sqrt(sum(1 / m))
  out$lo <- out$est - 1.96 * out$se; out$hi <- out$est + 1.96 * out$se
  out$status <- "exists"
  out
}

# Per-site log ORs (NA where the site has a zero cell).
pk_site_lors <- function(counts) {
  m <- matrix(counts, nrow = 4)
  lor <- log(m[4, ] * m[1, ] / (m[2, ] * m[3, ]))
  lor[apply(m == 0, 2, any)] <- NA
  lor
}

sw_sim_s3 <- function(s, r) {
  sw_seed(s, r)                 # also clears the per-table fit cache
  K <- s$K; cells <- make_cells(K)
  truth_name <- if (is.null(s$truth)) "current" else s$truth
  counts <- as.vector(rmultinom(1, K * s$n_site, true_probs(s$beta, K, truth_name)))
  h <- pk_halves(counts, pk_eps(s))

  lor_all <- pk_site_lors(counts)
  lor_A   <- pk_site_lors(h$A)
  pick_all <- pk_which(lor_all, which.max)
  pick_A   <- pk_which(lor_A, which.max)

  rows <- list(
    pk_row("naive", if (is.na(pick_all)) NULL else pk_site_wald(counts, pick_all), s$beta, pick_all),
    pk_row("split", if (is.na(pick_A)) NULL else pk_site_wald(h$B, pick_A), s$beta, pick_A),
    pk_row("full",  xy_interval(counts, cells, FULL_TERMS), s$beta, NA_integer_),
    pk_row("fixed", pk_site_wald(counts, 1L), s$beta, 1L))
  out <- pk_finish(rows, s, r)
  out$n_undef   <- sum(is.na(lor_all))
  out$n_undef_A <- sum(is.na(lor_A))
  out
}

# ---- S4: strongest exposure -------------------------------------------------------
# m independent 2 x 2 x K tables (one per candidate exposure), each with n people
# from true_probs(beta_j, K, "current"). Truths (column truth):
#   "all02"  every beta_j = 0.2
#   "one05"  beta_1 = 0.5, the rest 0 (exposure 1 is the real signal; the
#            exposures are exchangeable, so its position does not matter)
# Pick: smallest full-model Wald p-value for XY.
#   naive      pick on all data; AIC backward selection on that table (XY may
#              drop: then not reported); fit the selected model on all data.
#   naive_bic  as naive with BIC.
#   full       pick on all data; full model on all data.
#   split      pick on half A (each table split by person); full model on half B.
#   fixed      exposure 1, full model on all data; no selection.
# truth = beta of the picked exposure. Extra: signal = the picked exposure is the
# real signal (truth "one05" only, else NA); xy_kept_terms = naive's model.
s4_betas <- function(truth, m) {
  switch(truth, all02 = rep(0.2, m), one05 = c(0.5, rep(0, m - 1)),
         stop("unknown S4 truth ", truth))
}

sw_sim_s4 <- function(s, r) {
  sw_seed(s, r)                 # also clears the per-table fit cache
  K <- s$K; m <- s$m; cells <- make_cells(K); eps <- pk_eps(s)
  betas <- s4_betas(s$truth, m)
  probs <- lapply(unique(betas), function(b) true_probs(b, K, "current"))
  names(probs) <- unique(betas)
  tabs  <- lapply(betas, function(b) as.vector(rmultinom(1, s$n, probs[[as.character(b)]])))
  halves <- lapply(tabs, pk_halves, eps = eps)

  iv_all <- lapply(tabs, function(cn) xy_interval(cn, cells, FULL_TERMS))
  iv_A   <- lapply(halves, function(h) xy_interval(h$A, cells, FULL_TERMS))
  pick_all <- pk_which(vapply(iv_all, pk_pval, 0))
  pick_A   <- pk_which(vapply(iv_A, pk_pval, 0))

  naive_iv <- function(rule) {
    if (is.na(pick_all)) return(list(iv = NULL, terms = NA_character_))
    sel <- select_back(tabs[[pick_all]], cells, rule)
    list(iv = xy_interval(tabs[[pick_all]], cells, sel$terms), terms = model_name(sel$terms))
  }
  nv_aic <- naive_iv("AIC"); nv_bic <- naive_iv("BIC")
  tr <- function(j) if (is.na(j)) NA_real_ else betas[j]

  rows <- list(
    pk_row("naive",     nv_aic$iv, tr(pick_all), pick_all),
    pk_row("naive_bic", nv_bic$iv, tr(pick_all), pick_all),
    pk_row("full",  if (is.na(pick_all)) NULL else iv_all[[pick_all]], tr(pick_all), pick_all),
    pk_row("split", if (is.na(pick_A)) NULL else xy_interval(halves[[pick_A]]$B, cells, FULL_TERMS),
           tr(pick_A), pick_A),
    pk_row("fixed", iv_all[[1]], betas[1], 1L))
  out <- pk_finish(rows, s, r)
  out$signal <- if (s$truth == "one05") out$picked == 1L else NA
  out$model  <- c(nv_aic$terms, nv_bic$terms, model_name(FULL_TERMS), model_name(FULL_TERMS),
                  model_name(FULL_TERMS))
  out
}

# ---- S5: best cut-point -------------------------------------------------------------
# X has four ordered levels u = 0, 1, 2, 3; Y binary; Z = K sites.
# True loglinear model, in the style of true_probs(beta, K, "current"):
#   eta = -0.3 y + z_main[k] + xz[k] * (u / 3) + yz[k] y + slope * u * y
# with z_main, xz, yz the same repeating 3-site pattern as true_probs(). X has no
# main effect, so at site 1 the four X levels are equally likely; XZ scales with
# u / 3, so level 3 vs level 0 has the old binary XZ contrast. Linear trend: the
# XY log OR between adjacent levels is slope at every site (no XYZ).
# Cuts c = 1, 2, 3: X_bin = "yes" when u >= c. Collapsing gives a 2 x 2 x K table
# that does not follow the homogeneous model exactly, so each cut's true value
# is the pseudo-true XY coefficient: the homogeneous model fitted to the true
# expected counts of the collapsed table (as run_xyz.R does). See s5_pseudotrue().
# Pick: the cut with the smallest full-model Wald p-value.
#   naive / naive_bic  cut picked on all data; AIC / BIC backward selection on
#                      that collapsed table; selected model on all data.
#   full               cut picked on all data; full model on all data.
#   split              cut picked on half A; full model on half B.
#   fixed              middle cut (c = 2), full model on all data; no selection.
# truth = pseudo-true value of the reported cut. If the grid row carries pt1,
# pt2, pt3 (the pseudo-true values), they are used; else computed here.

s5_probs <- function(slope, K) {
  u <- rep(0:3, 2 * K); y <- rep(rep(0:1, each = 4), K); k <- rep(seq_len(K), each = 8)
  z_main <- rep_len(c(0,  0.4, -0.1), K)[k]
  xz     <- rep_len(c(0,  0.5, -0.4), K)[k]
  yz     <- rep_len(c(0,  0.0,  0.6), K)[k]
  eta <- -0.3 * y + z_main + xz * (u / 3) + yz * y + slope * u * y
  exp(eta) / sum(exp(eta))
}

# Collapse a 4 x 2 x K vector (u fastest, then Y, then Z) at cut c into the
# 2 x 2 x K order of make_cells() (X fastest: no, yes; then Y; then Z).
s5_collapse <- function(v, cut, K) {
  a <- array(v, c(4, 2, K))
  out <- array(0, c(2, 2, K))
  out[1, , ] <- apply(a[seq_len(cut), , , drop = FALSE], c(2, 3), sum)
  out[2, , ] <- apply(a[(cut + 1):4, , , drop = FALSE], c(2, 3), sum)
  as.vector(out)
}

s5_pseudotrue <- function(slope, K, cut) {
  cells <- make_cells(K)
  mu <- 1e6 * s5_collapse(s5_probs(slope, K), cut, K)
  fit <- suppressWarnings(glm(make_formula(FULL_TERMS), family = poisson,
                              data = cbind(cells, n = mu)))
  unname(coef(fit)["Xyes:Yyes"])
}

sw_sim_s5 <- function(s, r) {
  sw_seed(s, r)                 # also clears the per-table fit cache
  K <- s$K; cells <- make_cells(K)
  pt <- if (!is.null(s$pt1)) c(s$pt1, s$pt2, s$pt3) else
    vapply(1:3, function(cc) s5_pseudotrue(s$slope, K, cc), 0)
  counts4 <- as.vector(rmultinom(1, s$n, s5_probs(s$slope, K)))
  h <- pk_halves(counts4, pk_eps(s))

  tab_all <- lapply(1:3, function(cc) s5_collapse(counts4, cc, K))
  tab_A   <- lapply(1:3, function(cc) s5_collapse(h$A, cc, K))
  iv_all  <- lapply(tab_all, function(cn) xy_interval(cn, cells, FULL_TERMS))
  iv_A    <- lapply(tab_A,   function(cn) xy_interval(cn, cells, FULL_TERMS))
  pick_all <- pk_which(vapply(iv_all, pk_pval, 0))
  pick_A   <- pk_which(vapply(iv_A, pk_pval, 0))

  naive_iv <- function(rule) {
    if (is.na(pick_all)) return(list(iv = NULL, terms = NA_character_))
    sel <- select_back(tab_all[[pick_all]], cells, rule)
    list(iv = xy_interval(tab_all[[pick_all]], cells, sel$terms), terms = model_name(sel$terms))
  }
  nv_aic <- naive_iv("AIC"); nv_bic <- naive_iv("BIC")
  tr <- function(j) if (is.na(j)) NA_real_ else pt[j]

  rows <- list(
    pk_row("naive",     nv_aic$iv, tr(pick_all), pick_all),
    pk_row("naive_bic", nv_bic$iv, tr(pick_all), pick_all),
    pk_row("full",  if (is.na(pick_all)) NULL else iv_all[[pick_all]], tr(pick_all), pick_all),
    pk_row("split", if (is.na(pick_A)) NULL else
             xy_interval(s5_collapse(h$B, pick_A, K), cells, FULL_TERMS), tr(pick_A), pick_A),
    pk_row("fixed", iv_all[[2]], pt[2], 2L))
  out <- pk_finish(rows, s, r)
  out$model <- c(nv_aic$terms, nv_bic$terms, model_name(FULL_TERMS), model_name(FULL_TERMS),
                 model_name(FULL_TERMS))
  out
}
