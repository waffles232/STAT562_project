# Split-wins scenarios 7 and 8: simulation functions.
# Sourced after R/pipeline_functions.R (and R/split_wins_common.R, which
# defines sw_seed() and run_scenario()). Adds functions only; nothing in
# pipeline_functions.R changes.
#
# Each sim function returns one row per method with the columns of the
# run_scenario() contract: setting, rep, method, reported, est, lo, hi,
# truth (the true beta), failed, covers_all, plus extras (se, status, model,
# yz_kept, ...). "failed" = the fit failed or the MLE does not give beta
# (status not "exists" / "boundary_estimable"); such rows are kept, never
# dropped. covers_all counts a failed fit as a miss, as cov_all does.

# Contract columns from a list of xy_interval()-style results.
sw_rows <- function(methods, s, r, beta) {
  rows <- lapply(methods, as.data.frame)
  out  <- do.call(rbind, rows)
  out$method   <- names(rows)
  out$setting  <- s$setting
  out$rep      <- r
  out$truth    <- beta
  out$reported <- out$kept %in% TRUE
  out$failed   <- !out$status %in% c("exists", "boundary_estimable")
  out$covers_all <- ifelse(!out$reported, beta == 0,
                           !out$failed & (out$lo <= beta & beta <= out$hi) %in% TRUE)
  rownames(out) <- NULL
  out
}

# ---- Scenario 7: threshold confounder -------------------------------------------
# Truth "weak_conf" with YZ weight yz_w = c_yz / sqrt(n), so the noncentrality
# of the test for YZ stays fixed as n grows. XY kept in every model. Reuses
# simulate_one() unchanged; simulate_one() re-seeds with the same seed as
# sw_seed(), so the draws are those of sw_seed(s, r).
# Grid columns used: setting, n, beta, K, rule, eps, c_yz (and seed_id).
s7_sim <- function(s, r) {
  sw_seed(s, r)
  s1 <- s
  s1$truth   <- "weak_conf"
  s1$keep_xy <- TRUE
  s1$yz_w    <- s$c_yz / sqrt(s$n)
  s1$mh <- FALSE; s1$sat <- FALSE
  if (is.null(s1$seed_id)) s1$seed_id <- s$setting
  o <- simulate_one(s1, r)
  o$truth      <- s$beta
  o$reported   <- TRUE                          # XY always kept: ordinary coverage
  o$failed     <- !o$status %in% c("exists", "boundary_estimable")
  o$covers_all <- !o$failed & (o$lo <= s$beta & s$beta <= o$hi) %in% TRUE
  o$yz_w       <- s1$yz_w
  rownames(o) <- NULL
  o
}

# ---- Scenario 8: 2 x 2 x K x 2 table (X, Y, Z, W) ----------------------------------
# X fastest, then Y, Z, W. W is a second binary stratifier.
make_cells_w <- function(K) {
  sites <- if (K <= 26) LETTERS[seq_len(K)] else sprintf("Z%02d", seq_len(K))
  expand.grid(X = c("no", "yes"), Y = c("no", "yes"), Z = sites, W = c("no", "yes"))
}

W_FULL_TERMS     <- c("X:Y", "X:Z", "Y:Z", "X:W", "Y:W", "Z:W")
W_NUISANCE_TERMS <- setdiff(W_FULL_TERMS, "X:Y")

make_formula_w <- function(terms) reformulate(c("X", "Y", "Z", "W", terms), response = "n")

# Cell probabilities. All two-way terms, no three-way term, so the conditional
# XY log odds ratio given (Z, W) is exactly beta in every stratum.
# w_term: which W term is real ("Y:W" or "X:W"), with weight w_w.
# xz: site pattern of the XZ term (the one of true_probs "current").
# Optional weak YZ confounder (yz_w * (0, 1, -1)), default 0 = off.
true_probs_w <- function(beta, K, w_term = "Y:W", w_w = 0.5, yz_w = 0) {
  cells <- make_cells_w(K)
  x <- cells$X == "yes"; y <- cells$Y == "yes"; w <- cells$W == "yes"
  k <- as.integer(cells$Z)
  z_main <- rep_len(c(0, 0.4, -0.1), K)[k]
  xz     <- rep_len(c(0, 0.5, -0.4), K)[k]
  yz     <- yz_w * rep_len(c(0, 1, -1), K)[k]
  xw <- if (w_term == "X:W") w_w else 0
  yw <- if (w_term == "Y:W") w_w else 0
  eta <- -0.2 * x - 0.3 * y + z_main + 0.2 * w + beta * x * y + xz * x + yz * y +
    xw * x * w + yw * y * w
  exp(eta) / sum(exp(eta))
}

# Design matrix per (layout, model), cached. Own cache, so it never collides
# with design_matrix() for the 3-way tables.
.design_cache_w <- new.env()
design_matrix_w <- function(cells, terms) {
  key <- paste(nrow(cells), paste(terms, collapse = ","))
  hit <- .design_cache_w[[key]]
  if (is.null(hit) || !identical(hit$cells, cells)) {
    hit <- list(cells = cells,
                X = model.matrix(make_formula_w(terms), data = cbind(cells, n = 0)))
    assign(key, hit, envir = .design_cache_w)
  }
  hit$X
}

# IC of one candidate: glm.fit() on the cached design (fit cached per table).
sel_ic_w <- function(counts, cells, terms, k) {
  X <- design_matrix_w(cells, terms)
  fast_ic(cached_fit(counts, X, paste("w8", paste(terms, collapse = ","))), k)
}

# Backward elimination over the five nuisance terms; XY never dropped.
# Same rule as select_back(): drop the term whose removal most lowers the IC;
# stop when no drop helps. AIC k = 2, BIC k = log(N of the table).
select_back_w <- function(counts, cells, rule) {
  k <- if (rule == "AIC") 2 else log(sum(counts))
  cur <- W_FULL_TERMS
  cur_ic <- sel_ic_w(counts, cells, cur, k)
  repeat {
    droppable <- intersect(cur, W_NUISANCE_TERMS)
    if (!length(droppable)) break
    cand <- sapply(droppable, function(d) sel_ic_w(counts, cells, setdiff(cur, d), k))
    if (min(cand) >= cur_ic) break
    cur <- setdiff(cur, names(which.min(cand))); cur_ic <- min(cand)
  }
  cur
}

# MLE existence for beta, as check_mle() but on the 4-way design.
check_mle_w <- function(counts, cells, terms) {
  X <- design_matrix_w(cells, terms)
  cvec <- as.numeric(colnames(X) == "Xyes:Yyes")
  if (all(counts > 0)) return(list(status = "exists", keep = rep(TRUE, length(counts))))
  if (sum(counts > 0) < 2) return(list(status = "not_estimable", keep = counts > 0))
  fs <- facial_set(data = cbind(cells, n = counts), formula = make_formula_w(terms))
  keep <- fs$face$facial_set == 1
  if (all(keep)) return(list(status = "exists", keep = keep))
  XF <- X[keep, , drop = FALSE]
  estimable <- qr(XF)$rank == qr(rbind(XF, cvec))$rank
  list(status = if (estimable) "boundary_estimable" else "not_estimable", keep = keep)
}

# Wald interval for beta, as xy_interval() but on the 4-way design. XY is
# always in the model here. Fit on the facial set when the MLE is on the boundary.
xy_interval_w <- function(counts, cells, terms) {
  out <- list(kept = TRUE, est = NA, se = NA, lo = NA, hi = NA, status = NA)
  X <- design_matrix_w(cells, terms)
  tryCatch({
    tid <- paste("w8", paste(terms, collapse = ","))
    chk <- check_mle_w(counts, cells, terms)
    out$status <- chk$status
    if (chk$status == "not_estimable") {
      out$lo <- -Inf; out$hi <- Inf
    } else {
      if (any(sapply(cells[chk$keep, c("X", "Y", "Z", "W")], function(v) length(unique(v)) < 2)))
        stop("a factor has one level in the facial set")
      fit <- fast_coef_se(cached_fit(counts[chk$keep], X[chk$keep, , drop = FALSE],
                                     paste(tid, paste(which(chk$keep), collapse = "."))), "Xyes:Yyes")
      if (is.na(fit$se)) stop("XY coefficient aliased")
      out$est <- fit$est; out$se <- fit$se
      out$lo  <- out$est - 1.96 * out$se; out$hi <- out$est + 1.96 * out$se
    }
    out
  }, error = function(e) { out$status <- "error"; out$lo <- -Inf; out$hi <- Inf; out })
}

# XY coefficient of a model fitted to the true expected counts (pseudo-true
# value for that model). For the full model this must equal beta.
xy_on_expected_w <- function(beta, K, terms = W_FULL_TERMS, n = 1000, ...) {
  cells <- make_cells_w(K)
  mu <- n * true_probs_w(beta, K, ...)
  fit <- glm.fit(design_matrix_w(cells, terms), mu, family = poisson(),
                 control = glm.control(epsilon = 1e-12, maxit = 100))
  suppressWarnings(fit$coefficients[["Xyes:Yyes"]])
}

# One replication. Grid columns: setting, n, beta, K, rule, eps, w_term, w_w,
# yz_w (and seed_id). Methods: naive (select on all, fit on all), split
# (select on half A, fit on half B), full (all six two-way terms, all data).
s8_sim <- function(s, r) {
  sw_seed(s, r)
  rm(list = ls(.fit_cache), envir = .fit_cache)     # fits are cached per table
  cells  <- make_cells_w(s$K)
  counts <- as.vector(rmultinom(1, s$n, true_probs_w(s$beta, s$K, s$w_term, s$w_w,
                                                     if (is.null(s$yz_w)) 0 else s$yz_w)))
  sel   <- select_back_w(counts, cells, s$rule)
  naive <- xy_interval_w(counts, cells, sel)

  person <- rep(seq_along(counts), counts)          # one entry per person
  inA    <- runif(length(person)) < s$eps
  cA <- tabulate(person[inA],  nbins = length(counts))
  cB <- tabulate(person[!inA], nbins = length(counts))
  selA  <- select_back_w(cA, cells, s$rule)
  split <- xy_interval_w(cB, cells, selA)

  full  <- xy_interval_w(counts, cells, W_FULL_TERMS)

  out <- sw_rows(list(naive = naive, split = split, full = full), s, r, s$beta)
  models <- list(sel, selA, W_FULL_TERMS)
  out$model      <- vapply(models, model_name, "")
  out$n_terms    <- lengths(models)
  out$yz_kept    <- vapply(models, function(m) "Y:Z" %in% m, TRUE)
  out$w_kept     <- vapply(models, function(m) s$w_term %in% m, TRUE)
  out$zero_cells <- sum(counts == 0)
  out
}
