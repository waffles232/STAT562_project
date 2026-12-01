# Pipeline functions for the STAT 562 project:
# inference after loglinear model selection in sparse contingency tables.
#
# Sourced by run_simulation.R (to run the grid) and main.Rmd (for the worked
# examples). Requires the eMLEloglin package (and its dependency lpSolveAPI).

suppressPackageStartupMessages(library(eMLEloglin))

SEED <- 562   # base seed; each replication sets its own seed from this

# ---- The table and the true model -------------------------------------------
# 2 x 2 x K table: smoker X (no/yes), disease Y (no/yes), site Z with K levels.
# X varies fastest, then Y, then Z (this order is used everywhere).
# Sites are A, B, C, ... up to K = 26; beyond that, Z01, Z02, ... (LETTERS has
# only 26 entries). Both sort in site order, so as.integer(Z) is the site number.
make_cells <- function(K) {
  sites <- if (K <= 26) LETTERS[seq_len(K)] else sprintf("Z%02d", seq_len(K))
  expand.grid(X = c("no", "yes"), Y = c("no", "yes"), Z = sites)
}

# Cell probabilities from the homogeneous-association model (XY, XZ, YZ)
# with true conditional XY log odds ratio beta. Site effects for K = 3 are the
# ones in the worked example; for larger K the same pattern repeats: site k
# takes the effects of site ((k - 1) %% 3) + 1, so K = 50 is 16 full copies of
# the 3-site pattern plus sites 1-2 again.
# truth sets which site effects are real, so that selection has something it
# can rightly drop: "current" (XZ and YZ real), "no_xz", "no_yz", "neither".
TRUTHS <- c("current", "no_xz", "no_yz", "neither")
# "xyz" (not in TRUTHS, so the old grids are unchanged): XZ and YZ real, plus a
# three-way term, so the XY log odds ratio differs by site: site k has
# beta + het * d_k with d = (+1, -1, 0) repeating. For K a multiple of 3 the
# d_k sum to zero, so beta is the plain mean of the site log odds ratios.
# No fitted model below contains XYZ, so under this truth every model is wrong.
# "weak_conf" (also not in TRUTHS): a weak confounder. XZ is strong
# (1.5 * (0, 1, -1)) and YZ is weak (yz_w * (0, 1, -1)), with the same sign
# pattern, so dropping YZ pools over a real confounder and biases beta upward.
# A weak YZ is hard to detect, so selection drops it often: the case where
# post-selection inference should undercover even with XY kept (Leeb and
# Potscher 2005). No XYZ term, so the full model holds the truth.
ALL_TRUTHS <- c(TRUTHS, "xyz", "weak_conf")
true_probs <- function(beta, K, truth = "current", het = 0, yz_w = 0.4) {
  stopifnot(truth %in% ALL_TRUTHS)
  cells <- make_cells(K)
  x <- cells$X == "yes"; y <- cells$Y == "yes"; k <- as.integer(cells$Z)
  z_main <- rep_len(c(0,  0.4, -0.1), K)[k]
  xz     <- rep_len(c(0,  0.5, -0.4), K)[k]
  yz     <- rep_len(c(0,  0.0,  0.6), K)[k]
  if (truth %in% c("no_xz", "neither")) xz <- 0 * xz
  if (truth %in% c("no_yz", "neither")) yz <- 0 * yz
  if (truth == "weak_conf") {
    xz <- 1.5  * rep_len(c(0, 1, -1), K)[k]
    yz <- yz_w * rep_len(c(0, 1, -1), K)[k]
  }
  xyz    <- if (truth == "xyz") het * rep_len(c(1, -1, 0), K)[k] else 0 * k
  eta <- -0.2 * x - 0.3 * y + z_main + beta * x * y + xz * x + yz * y + xyz * x * y
  exp(eta) / sum(exp(eta))
}

# Site-average interval: the mean of the K site log odds ratios, each from its
# own 2 x 2 table (the saturated model), with a Wald interval. Its target is
# the mean site log OR, which is beta under every truth here, with or without
# XYZ. Not estimable if any site has a zero cell (no continuity correction).
# Same output shape as xy_interval(). No RNG used.
sat_interval <- function(counts, K) {
  out <- list(kept = TRUE, est = NA, se = NA, lo = -Inf, hi = Inf,
              status = "not_estimable", heur_fail = NA)
  m <- matrix(counts, nrow = 4)          # rows: (no,no) (yes,no) (no,yes) (yes,yes)
  if (any(m == 0)) return(out)
  lor <- log(m[4, ] * m[1, ] / (m[2, ] * m[3, ]))
  v   <- colSums(1 / m)
  out$est <- mean(lor); out$se <- sqrt(sum(v)) / K
  out$lo <- out$est - 1.96 * out$se; out$hi <- out$est + 1.96 * out$se
  out$status <- "exists"
  out
}

# ---- Model fitting ------------------------------------------------------------
FULL_TERMS <- c("X:Y", "X:Z", "Y:Z")

make_formula <- function(terms) reformulate(c("X", "Y", "Z", terms), response = "n")

model_name <- function(terms) {
  if (length(terms)) paste0("(", gsub(":", "", paste(terms, collapse = ", ")), ")") else "(X, Y, Z)"
}

fit_ll <- function(counts, cells, formula) {
  suppressWarnings(glm(formula, family = poisson, data = cbind(cells, n = counts)))
}

# Information criterion: -2 log-likelihood + k * (number of parameters)
ic <- function(fit, k) -2 * as.numeric(logLik(fit)) + k * length(coef(fit))

# ---- Fast fitting for the simulation -------------------------------------------
# glm() rebuilds the formula, model frame and design matrix on every call; for
# 12- or 24-cell tables that setup costs about twice the fit itself. The
# simulation therefore builds each model's design matrix once per table shape
# and calls glm.fit() directly, and the coefficient, SE and log-likelihood
# below repeat the steps of coef(), summary.glm()/vcov() and logLik.glm().
# On the full table glm() fits this same matrix. On a facial-set subset glm()
# drops unused factor levels and fits a smaller matrix; without an XYZ term the
# XY estimate and SE do not depend on that coding, and xy_interval() repeats
# glm()'s error when a factor is left with one level. In the 200-rep grid the
# results match glm() to about 1e-15; selections, coverage and summaries are
# identical. fit_ll() and ic() above stay for the worked examples in main.Rmd.
.design_cache <- new.env()

design_matrix <- function(cells, terms) {
  key <- paste(nrow(cells), paste(terms, collapse = ","))
  hit <- .design_cache[[key]]
  if (is.null(hit) || !identical(hit$cells, cells)) {   # a different layout rebuilds
    hit <- list(cells = cells,
                X = model.matrix(make_formula(terms), data = cbind(cells, n = 0)))
    assign(key, hit, envir = .design_cache)
  }
  hit$X
}

fast_fit <- function(counts, X) {
  suppressWarnings(glm.fit(X, counts, family = poisson()))
}

# Within one replication the same model is often fitted to the same counts more
# than once (the full model in selection, then for the naive and full
# intervals). cached_fit() keeps each fit until simulate_one() clears the cache
# for the next table. glm.fit() is deterministic, so this changes no result.
.fit_cache <- new.env()
cached_fit <- function(counts, X, id) {
  key <- paste(id, paste(counts, collapse = ","))
  hit <- .fit_cache[[key]]
  if (is.null(hit)) { hit <- fast_fit(counts, X); assign(key, hit, envir = .fit_cache) }
  hit
}

# -2 log-likelihood + k p for one candidate in selection. Every model below the
# full one is decomposable, so its fitted counts have a closed form (margins
# multiplied and divided; 0/0 = 0) and need no iterative fit. Only the full
# (XY, XZ, YZ) model is fitted with glm.fit(). p = number of design columns,
# as length(coef()) counts them. The closed form is the exact MLE; glm.fit()
# reaches it to its convergence tolerance (deviance change < 1e-8), so the IC
# values agree to that tolerance. On the old 200-rep grid (K = 3, 6) that
# tolerance flipped the selection in a handful of near-tied tables out of
# 64,000, so to reproduce old results exactly the closed form is used only for
# K > CLOSED_FORM_MIN_K = 6; K = 3 and 6 keep glm.fit() for every candidate.
# The closed form makes selection about 4 times faster at K = 50, where
# glm.fit() runs 25 iterations on sparse tables.
CLOSED_FORM_MIN_K <- 6
sel_ic <- function(counts, cells, terms, k) {
  X <- design_matrix(cells, terms)
  K <- nrow(cells) / 4
  if (K <= CLOSED_FORM_MIN_K || setequal(terms, FULL_TERMS))
    return(fast_ic(cached_fit(counts, X, paste(terms, collapse = ",")), k))
  a <- array(counts, c(2, 2, K)); N <- sum(counts)
  mxy <- apply(a, c(1, 2), sum); mxz <- apply(a, c(1, 3), sum); myz <- apply(a, c(2, 3), sum)
  mx <- rowSums(mxy); my <- colSums(mxy); mz <- colSums(mxz)
  i <- rep(1:2, 2 * K); j <- rep(rep(1:2, each = 2), K); l <- rep(seq_len(K), each = 4)
  key <- if (length(terms)) paste(sort(terms), collapse = ",") else "none"
  m <- switch(key,
    none            = mx[i] * my[j] * mz[l] / N^2,
    "X:Y"           = mxy[cbind(i, j)] * mz[l] / N,
    "X:Z"           = mxz[cbind(i, l)] * my[j] / N,
    "Y:Z"           = myz[cbind(j, l)] * mx[i] / N,
    "X:Y,X:Z"       = mxy[cbind(i, j)] * mxz[cbind(i, l)] / mx[i],
    "X:Y,Y:Z"       = mxy[cbind(i, j)] * myz[cbind(j, l)] / my[j],
    "X:Z,Y:Z"       = mxz[cbind(i, l)] * myz[cbind(j, l)] / mz[l],
    stop("unknown model ", key))
  m[is.nan(m)] <- 0
  -2 * sum(dpois(counts, m, log = TRUE)) + k * ncol(X)
}

# Same as ic(glm(...), k): logLik.glm for Poisson is rank - aic / 2.
fast_ic <- function(fit, k) -2 * (fit$rank - fit$aic / 2) + k * length(fit$coefficients)

# Estimate and SE of one coefficient, as coef() and sqrt(diag(vcov())) give them
# (NA when the coefficient is aliased).
fast_coef_se <- function(fit, name) {
  est <- fit$coefficients[[name]]
  p1  <- seq_len(fit$rank)
  piv <- fit$qr$pivot[p1]
  cov <- chol2inv(fit$qr$qr[p1, p1, drop = FALSE])
  j   <- match(name, names(fit$coefficients)[piv])
  list(est = est, se = if (is.na(j)) NA_real_ else sqrt(cov[j, j]))
}

# ---- MLE existence with eMLEloglin ---------------------------------------------
# Returns status = "exists", "boundary_estimable", "not_estimable" (or "boundary"
# when the model has no XY term), plus `keep` = cells in the facial set.
#
# Works around two problems in eMLEloglin 1.0.1:
#  1. facial_set() crashes ("object 'new_y' not found") when no cell is zero,
#     so that case is handled here without calling it (the MLE always exists).
#  2. Its help page has the facial_set column backwards: in the code,
#     1 = cell is in the facial set (keep), 0 = problem cell.
# beta is estimable iff the unit vector for the XY coefficient lies in the row
# space of the design matrix restricted to the facial set (a rank test). Do not
# use "glm's XY coefficient is not NA": glm may alias a different column.
check_mle <- function(counts, cells, formula, terms = NULL) {
  X <- if (is.null(terms)) model.matrix(formula, data = cbind(cells, n = counts)) else design_matrix(cells, terms)
  cvec <- as.numeric(colnames(X) == "Xyes:Yyes")
  if (all(counts > 0)) return(list(status = "exists", keep = rep(TRUE, length(counts))))
  if (sum(counts > 0) < 2) return(list(status = "not_estimable", keep = counts > 0))
  fs <- facial_set(data = cbind(cells, n = counts), formula = formula)
  keep <- fs$face$facial_set == 1
  if (all(keep)) return(list(status = "exists", keep = keep))
  if (!any(cvec == 1)) return(list(status = "boundary", keep = keep))
  XF <- X[keep, , drop = FALSE]
  estimable <- qr(XF)$rank == qr(rbind(XF, cvec))$rank
  list(status = if (estimable) "boundary_estimable" else "not_estimable", keep = keep)
}

# ---- Selection ----------------------------------------------------------------
# Backward elimination over the two-way terms, all main effects kept. Each round
# drops the term whose removal most lowers the IC; stops when no drop helps.
# AIC: k = 2. BIC: k = log(number of people in the table being selected on).
# keep = terms that are never dropped. keep = "X:Y" forces XY into every
# candidate model, so selection runs only over XZ and YZ. The default (keep
# nothing) is the original selection, unchanged.
select_back <- function(counts, cells, rule, keep = character()) {
  k <- if (rule == "AIC") 2 else log(sum(counts))
  cur <- FULL_TERMS
  cur_ic <- sel_ic(counts, cells, cur, k)
  path <- model_name(cur)
  repeat {
    droppable <- setdiff(cur, keep)
    if (!length(droppable)) break
    cand <- sapply(droppable, function(d) sel_ic(counts, cells, setdiff(cur, d), k))
    if (min(cand) >= cur_ic) break
    cur <- setdiff(cur, names(which.min(cand))); cur_ic <- min(cand)
    path <- c(path, model_name(cur))
  }
  list(terms = cur, formula = make_formula(cur), path = path)
}

# ---- Interval for beta ----------------------------------------------------------
# kept = FALSE if the model has no XY term (analyst reports no interval).
# heur_fail = the rough rule (|beta-hat| > 10 or SE > 5) from the ordinary glm fit,
# kept only to compare with eMLEloglin.
xy_interval <- function(counts, cells, terms) {
  out <- list(kept = "X:Y" %in% terms, est = NA, se = NA, lo = NA, hi = NA,
              status = NA, heur_fail = NA)
  if (!out$kept) return(out)
  f <- make_formula(terms)
  X <- design_matrix(cells, terms)
  tryCatch({
    tid <- paste(terms, collapse = ",")
    raw <- fast_coef_se(cached_fit(counts, X, tid), "Xyes:Yyes")
    b_raw <- raw$est; s_raw <- raw$se
    out$heur_fail <- abs(b_raw) > 10 || s_raw > 5
    chk <- check_mle(counts, cells, f, terms)
    out$status <- chk$status
    if (chk$status == "not_estimable") {
      out$lo <- -Inf; out$hi <- Inf
    } else {
      # glm() fails ("contrasts can be applied only to factors with 2 or more
      # levels") when the kept cells leave a factor with one level; do the same.
      if (any(sapply(cells[chk$keep, c("X", "Y", "Z")], function(v) length(unique(v)) < 2)))
        stop("a factor has one level in the facial set")
      fit <- fast_coef_se(cached_fit(counts[chk$keep], X[chk$keep, , drop = FALSE],
                                     paste(tid, paste(which(chk$keep), collapse = "."))), "Xyes:Yyes")
      out$est <- fit$est
      out$se  <- fit$se
      out$lo  <- out$est - 1.96 * out$se; out$hi <- out$est + 1.96 * out$se
    }
    out
  }, error = function(e) { out$status <- "error"; out$lo <- -Inf; out$hi <- Inf; out })
}

# ---- Mantel-Haenszel interval ------------------------------------------------------
# Mantel-Haenszel common XY odds ratio across sites, on the log scale, with the
# Robins-Breslow-Greenland variance and a 95% Wald interval. No model selection.
# Same output shape as xy_interval(). In site k, with a = n(X yes, Y yes),
# b = n(yes, no), c = n(no, yes), d = n(no, no): R_k = a d / n_k, S_k = b c / n_k.
# A site with n_k < 2, or with a zero row or column, has R_k = S_k = 0 and adds
# nothing. If sum(R_k) or sum(S_k) is 0 the log odds ratio is not estimable:
# status "not_estimable", infinite interval (a miss in cov_all, as elsewhere).
# Matches mantelhaen.test(exact = FALSE) estimate and conf.int.
mh_interval <- function(counts, cells) {
  out <- list(kept = TRUE, est = NA, se = NA, lo = -Inf, hi = Inf,
              status = "not_estimable", heur_fail = NA)
  m <- matrix(counts, nrow = 4)          # rows: (no,no), (yes,no), (no,yes), (yes,yes)
  d <- m[1, ]; b <- m[2, ]; cc <- m[3, ]; a <- m[4, ]
  nk <- a + b + cc + d
  use <- nk >= 2
  a <- a[use]; b <- b[use]; cc <- cc[use]; d <- d[use]; nk <- nk[use]
  R <- a * d / nk; S <- b * cc / nk; P <- (a + d) / nk; Q <- (b + cc) / nk
  sR <- sum(R); sS <- sum(S)
  if (!length(nk) || sR == 0 || sS == 0) return(out)
  v <- sum(P * R) / (2 * sR^2) + sum(P * S + Q * R) / (2 * sR * sS) + sum(Q * S) / (2 * sS^2)
  out$est <- log(sR / sS); out$se <- sqrt(v); out$status <- "exists"
  out$lo <- out$est - 1.96 * out$se; out$hi <- out$est + 1.96 * out$se
  out
}

# ---- One replication -------------------------------------------------------------
# s = one row of the settings grid (n, beta, K, rule, eps, truth, setting); r = replication.
# Optional columns: keep_xy (TRUE = naive and split never drop XY; default FALSE),
# mh (TRUE = also report the Mantel-Haenszel interval; default FALSE)
# and seed_id (the setting number the seed is taken from; default setting).
# A keep_xy = TRUE setting uses its keep_xy = FALSE twin's seed_id, so both see
# the same tables and differ only in selection.
# Each replication sets its own seed, so results do not depend on the number of cores.
simulate_one <- function(s, r) {
  seed_id <- if (is.null(s$seed_id)) s$setting else s$seed_id
  keep    <- if (isTRUE(s$keep_xy)) "X:Y" else character()
  set.seed(SEED * 1e6 + seed_id * 1e4 + r)
  rm(list = ls(.fit_cache), envir = .fit_cache)     # fits are cached per table
  cells  <- make_cells(s$K)
  counts <- as.vector(rmultinom(1, s$n, true_probs(s$beta, s$K, s$truth, if (is.null(s$het)) 0 else s$het,
                                             if (is.null(s$yz_w)) 0.4 else s$yz_w)))

  sel   <- select_back(counts, cells, s$rule, keep)
  naive <- xy_interval(counts, cells, sel$terms)

  person <- rep(seq_along(counts), counts)          # one entry per person
  inA    <- runif(length(person)) < s$eps
  cA <- tabulate(person[inA],  nbins = length(counts))
  cB <- tabulate(person[!inA], nbins = length(counts))
  selA  <- select_back(cA, cells, s$rule, keep)
  split <- xy_interval(cB, cells, selA$terms)

  full  <- xy_interval(counts, cells, FULL_TERMS)

  methods <- list(naive = naive, split = split, full = full)
  if (isTRUE(s$mh)) methods$mh <- mh_interval(counts, cells)   # no RNG used: old draws unchanged
  if (isTRUE(s$sat)) methods$sat <- sat_interval(counts, s$K)  # no RNG used
  rows <- lapply(methods, as.data.frame)
  out  <- do.call(rbind, rows)
  out$method     <- names(rows)
  out$rep        <- r
  out$setting    <- s$setting
  out$zero_cells <- sum(counts == 0)
  # Did the method's model keep YZ? (naive, split: as selected; full: always;
  # mh, sat: not a loglinear model). No RNG used.
  out$yz_kept    <- c(naive = "Y:Z" %in% sel$terms, split = "Y:Z" %in% selA$terms,
                      full = TRUE, mh = NA, sat = NA)[names(rows)]
  out
}

# ---- Summary ---------------------------------------------------------------------
# One row per setting and method; see main.Rmd for what each column means.
summarise_results <- function(raw) {
  summ <- do.call(rbind, lapply(split(raw, list(raw$setting, raw$method), drop = TRUE), function(d) {
    rep_int <- d[d$kept, ]
    ok      <- rep_int[rep_int$status %in% c("exists", "boundary_estimable"), ]
    covered <- ok$lo <= d$beta[1] & d$beta[1] <= ok$hi
    cov     <- if (nrow(ok)) mean(covered) else NA
    # Fair coverage: scored on every replication, so all three methods share one
    # denominator. When selection drops XY, the analyst's answer is beta = 0 (no
    # association), which catches the truth only when beta really is 0. When beta
    # is not estimable, no usable interval was reported: a miss in cov_all, and an
    # infinite interval that covers in cov_all_inf.
    good    <- d$kept & d$status %in% c("exists", "boundary_estimable")   # NA status -> not good
    hit     <- ifelse(!d$kept, d$beta[1] == 0,
                      ifelse(good, (d$lo <= d$beta[1] & d$beta[1] <= d$hi) %in% TRUE, FALSE))
    cov_all <- mean(hit)
    data.frame(
      setting = d$setting[1], method = d$method[1], n = d$n[1], K = d$K[1],
      per_cell = round(d$n[1] / (4 * d$K[1]), 1), beta = d$beta[1], rule = d$rule[1],
      truth = if (is.null(d$truth)) "current" else d$truth[1],
      keep_xy = if (is.null(d$keep_xy)) FALSE else d$keep_xy[1],
      R = nrow(d), keep = mean(d$kept), n_int = nrow(rep_int),
      fail = if (nrow(rep_int)) mean(rep_int$status %in% c("not_estimable", "error")) else NA,
      boundary = if (nrow(rep_int)) mean(rep_int$status == "boundary_estimable") else NA,
      cov = cov, mcse = if (nrow(ok)) sqrt(cov * (1 - cov) / nrow(ok)) else NA,
      cov_inf = if (nrow(rep_int)) (sum(covered) + sum(!rep_int$status %in% c("exists", "boundary_estimable"))) / nrow(rep_int) else NA,
      cov_all = cov_all, mcse_all = sqrt(cov_all * (1 - cov_all) / nrow(d)),
      cov_all_inf = mean(hit | (d$kept & !good)),
      width = if (nrow(ok)) median(ok$hi - ok$lo) else NA,
      heur_agree = if (nrow(rep_int)) mean(rep_int$heur_fail == (rep_int$status == "not_estimable"), na.rm = TRUE) else NA,
      # Estimate of beta, over the replications with a usable interval (the
      # same ones as cov): bias = mean(est - beta), med_bias = median(est - beta),
      # sd_est = spread of est, med_se = median reported SE.
      bias     = if (nrow(ok)) mean(ok$est - d$beta[1]) else NA,
      med_bias = if (nrow(ok)) median(ok$est - d$beta[1]) else NA,
      sd_est   = if (nrow(ok) > 1) sd(ok$est) else NA,
      med_se   = if (nrow(ok)) median(ok$se) else NA
    )
  }))
  summ <- summ[order(match(summ$truth, TRUTHS), summ$keep_xy, summ$rule, summ$K, summ$beta, summ$n, summ$method), ]
  num <- sapply(summ, is.numeric)
  summ[num] <- lapply(summ[num], function(v) round(v, 3))
  rownames(summ) <- NULL
  summ
}

