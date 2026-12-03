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
make_cells <- function(K) {
  expand.grid(X = c("no", "yes"), Y = c("no", "yes"), Z = LETTERS[seq_len(K)])
}

# Cell probabilities from a loglinear model with true conditional XY log odds
# ratio beta. Site effects for K = 3 are the ones in the worked example; for
# larger K the same pattern repeats. The scenario sets which nuisance terms
# are truly non-zero:
#   A: (XY, XZ, YZ)  smoking and disease both vary by site (the full model)
#   B: (XY, XZ)      disease does not vary by site, so YZ = 0
#   C: (XY, Z)       neither varies by site, so XZ = YZ = 0
SCENARIOS <- c("A", "B", "C")

true_probs <- function(beta, K, scenario = "A") {
  stopifnot(scenario %in% SCENARIOS)
  cells <- make_cells(K)
  x <- cells$X == "yes"; y <- cells$Y == "yes"; k <- as.integer(cells$Z)
  z_main <- rep_len(c(0,  0.4, -0.1), K)[k]
  xz     <- rep_len(c(0,  0.5, -0.4), K)[k] * (scenario %in% c("A", "B"))
  yz     <- rep_len(c(0,  0.0,  0.6), K)[k] * (scenario == "A")
  eta <- -0.2 * x - 0.3 * y + z_main + beta * x * y + xz * x + yz * y
  exp(eta) / sum(exp(eta))
}

# ---- Model fitting ------------------------------------------------------------
FULL_TERMS <- c("X:Y", "X:Z", "Y:Z")

make_formula <- function(terms) reformulate(c("X", "Y", "Z", terms), response = "n")

model_name <- function(terms) {
  if (length(terms)) paste0("(", gsub(":", "", paste(terms, collapse = ", ")), ")") else "(X, Y, Z)"
}

# glm() versions, used by main.Rmd for the worked example.
fit_ll <- function(counts, cells, formula) {
  suppressWarnings(glm(formula, family = poisson, data = cbind(cells, n = counts)))
}

# Information criterion: -2 log-likelihood + k * (number of parameters)
ic <- function(fit, k) -2 * as.numeric(logLik(fit)) + k * length(coef(fit))

# Fast versions, used by the simulation. glm() rebuilds the model frame and
# design matrix from the formula on every call, which was most of the run time.
# There are only 8 models per K, so each design matrix is built once and cached,
# and glm.fit is called directly. Gives identical results to the glm() versions
# (checked on 600 replications: same selected models, statuses and intervals).
.POI    <- poisson()
.XCACHE <- new.env()

get_X <- function(K, terms) {
  key <- paste(K, paste(terms, collapse = "+"))
  X <- .XCACHE[[key]]
  if (is.null(X)) {
    X <- model.matrix(make_formula(terms), data = cbind(make_cells(K), n = 0))
    assign(key, X, envir = .XCACHE)
  }
  X
}

fast_fit <- function(y, X) suppressWarnings(glm.fit(X, y, family = .POI))

# Same value as ic(fit_ll(...), k): -2 log-likelihood + k * (number of columns)
fast_ic <- function(fit, y, k) -2 * sum(dpois(y, fit$fitted.values, log = TRUE)) + k * length(fit$coefficients)

# Coefficient and SE for column j; NA if glm.fit aliased it (as coef() and vcov() give)
coef_se <- function(fit, j) {
  b <- fit$coefficients[[j]]
  if (is.na(b)) return(c(NA, NA))
  p1  <- seq_len(fit$rank)
  piv <- fit$qr$pivot[p1]
  cv  <- chol2inv(fit$qr$qr[p1, p1, drop = FALSE])
  c(b, sqrt(diag(cv))[match(j, piv)])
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
check_mle <- function(counts, cells, formula,
                      X = model.matrix(formula, data = cbind(cells, n = counts))) {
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
select_back <- function(counts, cells, rule) {
  K <- nrow(cells) / 4
  k <- if (rule == "AIC") 2 else log(sum(counts))
  icf <- function(t) fast_ic(fast_fit(counts, get_X(K, t)), counts, k)
  cur <- FULL_TERMS
  cur_ic <- icf(cur)
  path <- model_name(cur)
  repeat {
    if (!length(cur)) break
    cand <- sapply(cur, function(d) icf(setdiff(cur, d)))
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
  X <- get_X(nrow(cells) / 4, terms)
  j <- which(colnames(X) == "Xyes:Yyes")
  tryCatch({
    raw <- coef_se(fast_fit(counts, X), j)
    out$heur_fail <- abs(raw[1]) > 10 || raw[2] > 5
    chk <- check_mle(counts, cells, make_formula(terms), X)
    out$status <- chk$status
    if (chk$status == "not_estimable") {
      out$lo <- -Inf; out$hi <- Inf
    } else {
      es <- coef_se(fast_fit(counts[chk$keep], X[chk$keep, , drop = FALSE]), j)
      out$est <- es[1]; out$se <- es[2]
      out$lo  <- out$est - 1.96 * out$se; out$hi <- out$est + 1.96 * out$se
    }
    out
  }, error = function(e) { out$status <- "error"; out$lo <- -Inf; out$hi <- Inf; out })
}

# ---- One replication -------------------------------------------------------------
# s = one row of the settings grid (n, beta, K, rule, eps, scenario, setting);
# r = replication. Each replication sets its own seed, so results do not depend
# on the number of cores. A grid without a scenario column means scenario A.
simulate_one <- function(s, r) {
  set.seed(SEED * 1e6 + s$setting * 1e4 + r)
  scenario <- if (is.null(s$scenario)) "A" else s$scenario
  cells  <- make_cells(s$K)
  counts <- as.vector(rmultinom(1, s$n, true_probs(s$beta, s$K, scenario)))

  sel   <- select_back(counts, cells, s$rule)
  naive <- xy_interval(counts, cells, sel$terms)

  person <- rep(seq_along(counts), counts)          # one entry per person
  inA    <- runif(length(person)) < s$eps
  cA <- tabulate(person[inA],  nbins = length(counts))
  cB <- tabulate(person[!inA], nbins = length(counts))
  selA  <- select_back(cA, cells, s$rule)
  split <- xy_interval(cB, cells, selA$terms)

  full  <- xy_interval(counts, cells, FULL_TERMS)

  rows <- lapply(list(naive = naive, split = split, full = full), as.data.frame)
  out  <- do.call(rbind, rows)
  out$method     <- names(rows)
  out$rep        <- r
  out$setting    <- s$setting
  out$zero_cells <- sum(counts == 0)
  out
}

# ---- Summary ---------------------------------------------------------------------
# One row per setting and method; see main.Rmd for what each column means.
summarise_results <- function(raw) {
  if (is.null(raw$scenario)) raw$scenario <- "A"
  summ <- do.call(rbind, lapply(split(raw, list(raw$setting, raw$method), drop = TRUE), function(d) {
    rep_int <- d[d$kept, ]
    ok      <- rep_int[rep_int$status %in% c("exists", "boundary_estimable"), ]
    covered <- ok$lo <= d$beta[1] & d$beta[1] <= ok$hi
    cov     <- if (nrow(ok)) mean(covered) else NA
    data.frame(
      setting = d$setting[1], scenario = d$scenario[1], method = d$method[1], n = d$n[1], K = d$K[1],
      per_cell = round(d$n[1] / (4 * d$K[1]), 1), beta = d$beta[1], rule = d$rule[1],
      R = nrow(d), keep = mean(d$kept), n_int = nrow(rep_int),
      fail = if (nrow(rep_int)) mean(rep_int$status %in% c("not_estimable", "error")) else NA,
      boundary = if (nrow(rep_int)) mean(rep_int$status == "boundary_estimable") else NA,
      cov = cov, mcse = if (nrow(ok)) sqrt(cov * (1 - cov) / nrow(ok)) else NA,
      cov_inf = if (nrow(rep_int)) (sum(covered) + sum(!rep_int$status %in% c("exists", "boundary_estimable"))) / nrow(rep_int) else NA,
      width = if (nrow(ok)) median(ok$hi - ok$lo) else NA,
      heur_agree = if (nrow(rep_int)) mean(rep_int$heur_fail == (rep_int$status == "not_estimable"), na.rm = TRUE) else NA
    )
  }))
  summ <- summ[order(summ$scenario, summ$rule, summ$K, summ$beta, summ$n, summ$method), ]
  num <- sapply(summ, is.numeric)
  summ[num] <- lapply(summ[num], function(v) round(v, 3))
  rownames(summ) <- NULL
  summ
}

