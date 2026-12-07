# ==============================================================================
# STAT 562 | Post-selection inference for 2 x 2 x K contingency tables
# Complete standalone simulation (data generation, selection, inference, output)
#
# Run in RStudio: open this file, then click Source.
# Numerical results are written to a new timestamped directory in getwd().
# Figures are printed directly to the interactive RStudio Plots pane.
# No PNG, PDF or other figure files are written.
# Dependencies: lpSolve (simulation), ggplot2 (interactive plots).
# ==============================================================================

# 0. USER SETTINGS -------------------------------------------------------------
N_VALUES       <- c(50L, 200L, 500L)  # TOTAL individuals across all K sites
K_VALUES       <- c(3L)              # change to c(3L, 6L) for more sparsity
BETA_VALUES    <- c(0, 0.1, 0.2)     # null, moderate and strong XY association
XZ_ON          <- c(FALSE, TRUE)     # generate absent/present XZ interaction
YZ_ON          <- c(FALSE, TRUE)     # generate absent/present YZ interaction
XZ_STRENGTH    <- 1                  # e.g. c(0.5, 1, 2) for sensitivity analysis
YZ_STRENGTH    <- 1
N_REP          <- 2000L               # per DGP setting; change to 1000 or 2000
EPS            <- 0.5               # proportion allocated to model selection
SPLIT_MODE     <- "exact"            # exact random 50:50 TOTAL; not per-cell
# Set SPLIT_MODE <- "bernoulli" to reproduce original independent person-level
# Bernoulli splitting, for which 50:50 is an expected rather than fixed ratio.
RULES          <- c("AIC", "BIC")
SEARCH_MODE    <- "backward"         # original procedure; or "exhaustive"
ADD_FORCED_XY  <- TRUE               # also select nuisance terms with XY forced
CHECK_HEURISTIC <- TRUE              # compare old |beta| > 10 or SE > 5 rule
SAVE_COUNTS    <- TRUE               # save each generated table and its split
BASE_SEED      <- 562L
QUICK_TEST     <- FALSE              # TRUE = just 5 reps per DGP for a trial run
N_CORES        <- 8L                 # Mac/Linux: optionally 2 or 4; Windows = 1
CONF_LEVEL     <- 0.95
OUTPUT_ROOT    <- getwd()
RUN_MODE       <- "simulate"       # "existing" = read previous simulation_results.rds
PLOT_RESULTS   <- FALSE             # print all figures after the run
# In existing mode, a file picker opens; select simulation_results.rds.
# Existing numerical results are not overwritten. No figures are saved.

# Main comparisons preserve the original naive / split / full methods.
# New controls: naive_half, oracle_full, oracle_split, plus optional forced XY.
# For beta=0, the oracle *inference* model includes XY anyway, so beta can be
# estimated and a CI reported. This differs from the minimal true model.
# The full / oracle baselines do not use a selection criterion; their identical
# rows are repeated under AIC and BIC solely to simplify side-by-side summaries.

if (RUN_MODE == "simulate" && !requireNamespace("lpSolve", quietly = TRUE)) {
  install.packages("lpSolve", repos = "https://cloud.r-project.org")
}
if (RUN_MODE == "simulate" && !requireNamespace("lpSolve", quietly = TRUE)) {
  stop("lpSolve is required. Run install.packages('lpSolve') and try again.")
}
stopifnot(RUN_MODE %in% c("simulate", "existing"))
stopifnot(all(N_VALUES >= 2), all(N_VALUES == as.integer(N_VALUES)),
          all(K_VALUES >= 3), all(K_VALUES == as.integer(K_VALUES)),
          all(is.finite(BETA_VALUES)), all(XZ_STRENGTH > 0), all(YZ_STRENGTH > 0),
          EPS > 0, EPS < 1, N_REP >= 1, N_CORES >= 1,
          all(RULES %in% c("AIC", "BIC")),
          SEARCH_MODE %in% c("backward", "exhaustive"),
          SPLIT_MODE %in% c("exact", "bernoulli"), CONF_LEVEL > 0, CONF_LEVEL < 1)
if (QUICK_TEST) N_REP <- min(N_REP, 5L)
if (.Platform$OS.type == "windows") N_CORES <- 1L
Z_CRIT <- qnorm(1 - (1 - CONF_LEVEL) / 2)

# 1. MODEL REPRESENTATION -------------------------------------------------------
# Each interaction is represented by a bit: XY=1, XZ=2, YZ=4.
# Thus 0=main effects only, 7=all two-way interactions; 2^3=8 candidate models.
# All candidate models contain the intercept and all three main effects.
BITS <- c(XY = 1L, XZ = 2L, YZ = 4L)
FULL_MASK <- 7L
HAS_XY <- function(mask) !is.na(mask) && bitwAnd(as.integer(mask), 1L) != 0L
model_terms <- function(mask) {
  if (is.na(mask)) return(character(0))
  names(BITS)[bitwAnd(as.integer(mask), BITS) != 0L]
}
model_name <- function(mask) {
  if (is.na(mask)) return(NA_character_)
  terms <- model_terms(mask)
  if (!length(terms)) "(X, Y, Z)" else paste0("(", paste(terms, collapse = ", "), ")")
}

make_cells <- function(K) {
  # X varies fastest, then Y, then Z, matching original rmultinom code.
  expand.grid(x = 0:1, y = 0:1, z = seq_len(K), KEEP.OUT.ATTRS = FALSE)
}

make_design <- function(cells, mask) {
  # Explicit treatment coding: baseline x=0, y=0, z=1.
  # Keeping this same design on the facial set avoids factor releveling.
  x <- cells$x; y <- cells$y; z <- cells$z; K <- max(z)
  zd <- outer(z, 2:K, FUN = "==") * 1
  colnames(zd) <- paste0("Z", 2:K)
  D <- cbind(Intercept = 1, X = x, Y = y, zd)
  if (bitwAnd(mask, 1L) != 0L) D <- cbind(D, XY = x * y)
  if (bitwAnd(mask, 2L) != 0L) {
    v <- zd * x; colnames(v) <- paste0("XZ", 2:K); D <- cbind(D, v)
  }
  if (bitwAnd(mask, 4L) != 0L) {
    v <- zd * y; colnames(v) <- paste0("YZ", 2:K); D <- cbind(D, v)
  }
  storage.mode(D) <- "double"
  D
}

# 2. TRUE DATA GENERATION -------------------------------------------------------
# log p_xyk = alpha0 - .2*x - .3*y + a_k + beta*x*y + b_k*x + c_k*y
# alpha0 is the log normalizing constant. The two nuisance interaction switches
# allow every one of the eight true structures to be generated.
# K>=3 ensures the original repeating b and c patterns both contain nonzero
# contrasts whenever their switches are on.
true_probs <- function(cells, beta, xz_on, yz_on, xz_strength = 1, yz_strength = 1) {
  K <- max(cells$z); z <- cells$z; x <- cells$x; y <- cells$y
  a <- rep_len(c(0, 0.4, -0.1), K)
  b <- as.numeric(xz_on) * xz_strength * rep_len(c(0, 0.5, -0.4), K)
  c_eff <- as.numeric(yz_on) * yz_strength * rep_len(c(0, 0, 0.6), K)
  eta <- -0.2 * x - 0.3 * y + a[z] + beta * x * y + b[z] * x + c_eff[z] * y
  # Numerically stable softmax: sum(p)=1. All cells have positive probability.
  w <- exp(eta - max(eta)); p <- w / sum(w)
  list(p = p, eta = eta, a = a, b = b, c = c_eff)
}

make_grid <- function() {
  # Avoid redundant strength settings when an interaction is absent.
  xz <- unique(rbind(data.frame(xz_on = FALSE, xz_strength = 0),
                     data.frame(xz_on = TRUE, xz_strength = XZ_STRENGTH)))
  yz <- unique(rbind(data.frame(yz_on = FALSE, yz_strength = 0),
                     data.frame(yz_on = TRUE, yz_strength = YZ_STRENGTH)))
  xz <- xz[xz$xz_on %in% XZ_ON, , drop = FALSE]
  yz <- yz[yz$yz_on %in% YZ_ON, , drop = FALSE]
  g <- merge(expand.grid(n = N_VALUES, K = K_VALUES, beta = BETA_VALUES,
                         KEEP.OUT.ATTRS = FALSE), merge(xz, yz, by = NULL), by = NULL)
  g$true_mask <- as.integer(g$beta != 0) + 2L * as.integer(g$xz_on) + 4L * as.integer(g$yz_on)
  g$oracle_mask <- bitwOr(g$true_mask, 1L) # target-inclusive true model
  g$true_model <- vapply(g$true_mask, model_name, character(1))
  g$oracle_model <- vapply(g$oracle_mask, model_name, character(1))
  g <- g[order(g$K, g$true_mask, g$beta, g$xz_strength, g$yz_strength, g$n), ]
  rownames(g) <- NULL
  g$setting <- seq_len(nrow(g)); g$eps <- EPS; g$split_mode <- SPLIT_MODE
  g$R <- N_REP
  g
}

split_counts <- function(counts, eps = EPS, mode = SPLIT_MODE) {
  n <- sum(counts)
  if (mode == "bernoulli") {
    # Equivalent in distribution to original code: each individual goes to A
    # independently with probability eps; independent binomials given counts.
    a <- rbinom(length(counts), size = counts, prob = eps)
  } else {
    # Uniformly sample floor(n*eps) individuals WITHOUT replacement overall.
    # Conditional on the original counts, A is multivariate hypergeometric.
    # Do not round each cell separately or stratify on X,Y,Z.
    person <- rep(seq_along(counts), counts)
    a <- tabulate(person[sample.int(n, floor(n * eps), replace = FALSE)],
                  nbins = length(counts))
  }
  list(A = as.integer(a), B = as.integer(counts - a))
}

# 3. FACIAL SET AND EXISTENCE OF THE MLE ----------------------------------------
# For design D (rows=cells), sufficient statistic t=D' y. The facial set is
# the union of supports of nonnegative vectors u satisfying D' u=t.
# For a zero observed cell j, maximize u_j subject to these constraints.
# Positive optimum => the cell is in the face. A zero observed count by itself
# does NOT imply nonexistence of the ordinary MLE.
# Ref: Fienberg & Rinaldo (2012), Maximum likelihood estimation in log-linear
# models, Annals of Statistics 40(2), 996-1023 (arXiv:1104.3618).
# This direct LP replaces eMLEloglin's version-dependent facial_set interface.
rank_mat <- function(D) {
  if (!nrow(D) || !ncol(D)) return(0L)
  qr(D, tol = 1e-9)$rank
}
find_face <- function(y, D) {
  m <- length(y); positive <- y > 0
  if (!any(positive)) stop("Empty inference/selection sample")
  # If the positive-count rows span the full row space, the MLE exists.
  if (all(positive) || rank_mat(D[positive, , drop = FALSE]) == ncol(D)) {
    return(rep(TRUE, m))
  }
  keep <- positive; stat <- as.vector(crossprod(D, y))
  for (j in which(!positive)) {
    objective <- numeric(m); objective[j] <- 1
    opt <- lpSolve::lp(direction = "max", objective.in = objective,
                       const.mat = t(D), const.dir = rep("=", ncol(D)),
                       const.rhs = stat)
    if (opt$status != 0L || !is.finite(opt$objval)) {
      stop(sprintf("Facial LP failed (status=%s, cell=%d)", opt$status, j))
    }
    if (any(!is.finite(opt$solution)) || min(opt$solution) < -1e-7 ||
        max(abs(as.vector(crossprod(D, opt$solution)) - stat)) > 1e-6 * max(1, sum(y))) {
      stop("Facial LP returned an inaccurate feasible solution")
    }
    keep[j] <- opt$objval > 1e-7
  }
  keep
}

# 4. POISSON GLM, EXTENDED MLE, AND WALD INTERVAL -------------------------------
# Multinomial sampling with fixed total n and Poisson log-linear likelihood
# give the same association estimates when the intercept is included.
# With a boundary MLE, fit only facial cells (the other fitted means are 0).
# For a target contrast c'beta to be estimable, c must be in Row(D_F).
# Fit an independent column basis of D_F, maintaining original parameter coding.
# Wald inference on a face is a heuristic finite-sample procedure, not a proof
# of nominal coverage. In particular, we assess it empirically in the simulation.

capture_glm <- function(D, y) {
  warnings <- character(0)
  fit <- tryCatch(withCallingHandlers(
    glm.fit(x = D, y = y, family = poisson(),
            control = glm.control(epsilon = 1e-10, maxit = 100L)),
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning")
    }), error = function(e) e)
  list(fit = fit, warning = paste(unique(warnings), collapse = " | "))
}

# Variance of a contrast in a full-column-rank GLM basis: (D' W D)^(-1).
# Weighted QR is more stable than explicitly inverting D' W D.
contrast_se <- function(D, mu, cvec) {
  Q <- qr(D * sqrt(mu), tol = 1e-10)
  if (Q$rank != ncol(D)) return(NA_real_)
  R <- qr.R(Q)[seq_len(ncol(D)), seq_len(ncol(D)), drop = FALSE]
  v <- tryCatch(forwardsolve(t(R), cvec[Q$pivot]), error = function(e) NA_real_)
  sqrt(sum(v^2))
}

raw_heuristic <- function(D, y, target_idx) {
  # Reproduce the old threshold diagnostic for an ordinary (uncorrected) GLM.
  # Undefined / nonfinite raw coefficients or SEs are left as NA.
  z <- capture_glm(D, y)$fit
  if (inherits(z, "error") || any(!is.finite(z$coefficients))) return(NA)
  cvec <- numeric(ncol(D)); cvec[target_idx] <- 1
  se <- contrast_se(D, z$fitted.values, cvec)
  if (!is.finite(se)) return(NA)
  abs(z$coefficients[target_idx]) > 10 || se > 5
}

fit_model <- function(y, D, mask, face_known_full = FALSE) {
  kept <- HAS_XY(mask)
  out <- list(mask = mask, kept = kept, ll = NA_real_, df = ncol(D),
              mle_exists = NA, estimable = NA, n_face = NA_integer_,
              status = "error", est = NA_real_, se = NA_real_,
              lo = NA_real_, hi = NA_real_, heur_fail = NA,
              warning = "", error = "")
  tryCatch({
    F <- if (face_known_full) rep(TRUE, length(y)) else find_face(y, D)
    out$mle_exists <- all(F); out$n_face <- sum(F)
    DF <- D[F, , drop = FALSE]; yf <- y[F]
    decomp <- qr(DF, tol = 1e-9); r <- decomp$rank
    if (r == 0L) stop("Zero-rank facial design")
    basis <- decomp$pivot[seq_len(r)]
    DB <- DF[, basis, drop = FALSE]
    # Fit full-rank facial design, using the original columns rather than
    # calling glm(formula, data=subset) which can change factor contrasts.
    tmp <- capture_glm(DB, yf); fit <- tmp$fit; out$warning <- tmp$warning
    if (inherits(fit, "error")) stop(conditionMessage(fit))
    mu <- fit$fitted.values
    if (!isTRUE(fit$converged) || any(!is.finite(fit$coefficients)) ||
        any(!is.finite(mu)) || any(mu <= 0)) stop("Invalid/nonconverged Poisson fit")
    score <- as.vector(crossprod(DB, yf - mu))
    if (max(abs(score)) > 1e-6 * max(1, sum(y))) stop("Large likelihood score residual")
    # Outside F: observed count=0, fitted mean=0, Poisson log likelihood=0.
    out$ll <- sum(dpois(yf, lambda = mu, log = TRUE))
    if (!is.finite(out$ll)) stop("Nonfinite log likelihood")
    if (!kept) {
      out$status <- "not_selected"
      return(out)
    }
    target <- match("XY", colnames(D))
    cvec <- numeric(ncol(D)); cvec[target] <- 1
    out$estimable <- rank_mat(rbind(DF, cvec)) == r
    if (CHECK_HEURISTIC && !all(F)) {
      out$heur_fail <- tryCatch(raw_heuristic(D, y, target), error = function(e) NA)
    }
    if (!out$estimable) {
      out$status <- "not_estimable"; out$lo <- -Inf; out$hi <- Inf
      return(out)
    }
    # Any estimable contrast can be computed from coefficients in a column
    # basis. For a coordinate contrast, cvec[basis] is its representation when
    # all nonbasis coefficients are fixed to zero; estimability makes it unique.
    cb <- cvec[basis]
    out$est <- sum(cb * fit$coefficients)
    out$se <- contrast_se(DB, mu, cb)
    if (!is.finite(out$est) || !is.finite(out$se) || out$se <= 0) {
      stop("Target estimate or standard error is invalid")
    }
    out$lo <- out$est - Z_CRIT * out$se
    out$hi <- out$est + Z_CRIT * out$se
    if (!all(is.finite(c(out$lo, out$hi)))) stop("Invalid CI endpoints")
    out$status <- if (all(F)) "exists" else "boundary_estimable"
    if (CHECK_HEURISTIC && all(F)) out$heur_fail <- abs(out$est) > 10 || out$se > 5
    out
  }, error = function(e) {
    # Keep a valid maximized ll if only the CI calculation failed. Selection
    # depends on ll, not on the availability of a particular target SE.
    out$status <- "error"; out$error <- conditionMessage(e)
    out$est <- NA_real_; out$se <- NA_real_
    if (kept) { out$lo <- -Inf; out$hi <- Inf }
    out
  })
}

fit_all <- function(counts, designs) {
  # Each table needs at most eight fits; cache them for both AIC and BIC and all
  # comparison methods. If the FULL model has an ordinary MLE, every submodel
  # does too (its sufficient-statistic fiber contains the full-model fiber).
  ans <- vector("list", 8L)
  ans[[8L]] <- fit_model(counts, designs[[8L]], 7L)
  full_face <- isTRUE(ans[[8L]]$mle_exists)
  for (mask in 0:6) ans[[mask + 1L]] <- fit_model(counts, designs[[mask + 1L]],
                                                  mask, face_known_full = full_face)
  ans
}

# 5. MODEL SELECTION ------------------------------------------------------------
# IC = -2 * supremum log likelihood + penalty * nominal model dimension.
# AIC penalty=2, BIC penalty=log(number of individuals IN THE SELECTION SAMPLE).
# At a boundary the extended maximized likelihood is used, but the original
# nominal number of parameters is retained. This convention is not a claim
# that regular AIC/BIC asymptotic derivations hold at the boundary.
# The original project used ordinary glm logLik and backward elimination.
# Default keeps backward selection; SEARCH_MODE="exhaustive" compares all 8.
# Tie-break: if ICs equal within tolerance prefer fewer nominal parameters,
# then lower model mask. Backward stops if no strictly improving deletion.

select_model <- function(fits, n, rule, force_xy = FALSE, mode = SEARCH_MODE) {
  bad <- function(msg, path = "") list(mask = NA_integer_, path = path,
                                       ic = NA_real_, error = msg)
  if (n <= 0) return(bad("Empty selection sample"))
  d <- vapply(fits, function(f) f$df, numeric(1))
  ll <- vapply(fits, function(f) f$ll, numeric(1))
  IC <- -2 * ll + (if (rule == "AIC") 2 else log(n)) * d
  allowed <- if (force_xy) c(1L, 3L, 5L, 7L) else 0:7
  best <- function(masks) {
    vals <- IC[masks + 1L]
    tied <- masks[vals <= min(vals) + 1e-8]
    tied[order(d[tied + 1L], tied)][1L]
  }
  if (mode == "exhaustive") {
    if (any(!is.finite(IC[allowed + 1L]))) return(bad("At least one candidate IC unavailable"))
    m <- best(allowed)
    return(list(mask = m, path = paste("exhaustive", model_name(m), sep = ": "),
                ic = IC[m + 1L], error = ""))
  }
  m <- FULL_MASK; path <- model_name(m)
  if (!is.finite(IC[m + 1L])) return(bad("Full model IC unavailable", path))
  repeat {
    removable <- as.integer(BITS[bitwAnd(m, BITS) != 0L])
    if (force_xy) removable <- setdiff(removable, 1L)
    if (!length(removable)) break
    candidates <- m - removable
    if (any(!is.finite(IC[candidates + 1L]))) {
      return(bad("At least one backward candidate IC unavailable", path))
    }
    next_m <- best(candidates)
    if (IC[next_m + 1L] >= IC[m + 1L] - 1e-8) break
    m <- next_m; path <- paste(path, model_name(m), sep = " -> ")
  }
  list(mask = m, path = path, ic = IC[m + 1L], error = "")
}

fixed_model <- function(mask) list(mask = as.integer(mask), path = "fixed",
                                   ic = NA_real_, error = "")

# 6. ONE MONTE CARLO REPLICATION ------------------------------------------------
# All methods and both IC rules use the SAME generated data and SAME split.
#   naive         : select full data, infer full data
#   split         : select A, infer B
#   naive_half    : select A, infer A (same selection and sample size as split
#                   under exact split; useful control for data reuse)
#   full          : always fit all 3 two-way interactions on full data
#   oracle_full   : know the true nuisance structure; always include XY; full
#   oracle_split  : same oracle model, use only B
#   naive_forced  : always keep XY, select XZ/YZ using full data, infer full
#   split_forced  : always keep XY, select XZ/YZ using A, infer B
# No CI is reported if the unconstrained selected model excludes XY.
# No resplitting or conditioning on a desired model is used.

result_row <- function(method, rule, s, r, selection, inference_fits,
                       counts, inference_counts, selection_counts = NULL) {
  m <- selection$mask; true_mask <- s$true_mask; target_mask <- s$oracle_mask
  if (is.na(m)) {
    f <- list(kept = NA, status = "selection_error", mle_exists = NA,
              estimable = NA, est = NA_real_, se = NA_real_, lo = NA_real_,
              hi = NA_real_, heur_fail = NA, n_face = NA_integer_,
              ll = NA_real_, df = NA_integer_, warning = "", error = selection$error)
    missing_term <- extra_term <- NA
  } else {
    f <- inference_fits[[m + 1L]]
    missing_term <- bitwAnd(m, true_mask) != true_mask
    extra_term <- bitwAnd(m, true_mask) != m
  }
  finite_ci <- isTRUE(f$kept) && f$status %in% c("exists", "boundary_estimable") &&
    all(is.finite(c(f$est, f$se, f$lo, f$hi))) && f$se > 0
  covered <- if (finite_ci) f$lo <= s$beta && s$beta <= f$hi else NA
  data.frame(setting = s$setting, rep = r, method = method, rule = rule,
             n = s$n, K = s$K, beta = s$beta, eps = s$eps,
             split_mode = s$split_mode, search_mode = SEARCH_MODE,
             xz_on = s$xz_on, yz_on = s$yz_on,
             xz_strength = s$xz_strength, yz_strength = s$yz_strength,
             true_mask = true_mask, true_model = s$true_model,
             oracle_mask = target_mask, oracle_model = s$oracle_model,
             selected_mask = m, selected_model = model_name(m),
             selected_XY = if (is.na(m)) NA else HAS_XY(m),
             selected_XZ = if (is.na(m)) NA else bitwAnd(m, 2L) != 0L,
             selected_YZ = if (is.na(m)) NA else bitwAnd(m, 4L) != 0L,
             correct_model = if (is.na(m)) NA else m == true_mask,
             correct_target_model = if (is.na(m)) NA else m == target_mask,
             missing_true_term = missing_term, extra_term = extra_term,
             selection_path = selection$path, selection_ic = selection$ic,
             n_select = if (is.null(selection_counts)) NA_integer_ else sum(selection_counts),
             n_infer = sum(inference_counts), zero_cells = sum(counts == 0),
             zero_select = if (is.null(selection_counts)) NA_integer_ else sum(selection_counts == 0),
             zero_infer = sum(inference_counts == 0),
             kept = f$kept, status = f$status, mle_exists = f$mle_exists,
             estimable = f$estimable, n_face = f$n_face, est = f$est, se = f$se,
             lo = f$lo, hi = f$hi, finite_ci = finite_ci, covered = covered,
             heur_fail = f$heur_fail, fit_ll = f$ll, nominal_df = f$df,
             fit_warning = f$warning, error = f$error, stringsAsFactors = FALSE)
}

simulate_one <- function(s, r, cells, probs, designs) {
  # Deterministic seed independent of core count and execution order.
  set.seed(as.integer((BASE_SEED + 100000 * s$setting + r) %% 2147483646))
  counts <- as.integer(rmultinom(1, size = s$n, prob = probs))
  spl <- split_counts(counts, s$eps, s$split_mode)
  A <- spl$A; B <- spl$B
  stopifnot(sum(counts) == s$n, all(A + B == counts))
  if (s$split_mode == "exact") stopifnot(sum(A) == floor(s$n * s$eps))
  fN <- fit_all(counts, designs); fA <- fit_all(A, designs); fB <- fit_all(B, designs)
  rows <- list()
  for (rule in RULES) {
    selN <- select_model(fN, sum(counts), rule)
    selA <- select_model(fA, sum(A), rule)
    row <- function(method, sel, fits, infer, select = NULL) {
      result_row(method, rule, s, r, sel, fits, counts, infer, select)
    }
    rows[[length(rows) + 1L]] <- row("naive", selN, fN, counts, counts)
    rows[[length(rows) + 1L]] <- row("split", selA, fB, B, A)
    rows[[length(rows) + 1L]] <- row("full", fixed_model(FULL_MASK), fN, counts)
    rows[[length(rows) + 1L]] <- row("naive_half", selA, fA, A, A)
    rows[[length(rows) + 1L]] <- row("oracle_full", fixed_model(s$oracle_mask), fN, counts)
    rows[[length(rows) + 1L]] <- row("oracle_split", fixed_model(s$oracle_mask), fB, B)
    if (ADD_FORCED_XY) {
      selNF <- select_model(fN, sum(counts), rule, force_xy = TRUE)
      selAF <- select_model(fA, sum(A), rule, force_xy = TRUE)
      rows[[length(rows) + 1L]] <- row("naive_forced", selNF, fN, counts, counts)
      rows[[length(rows) + 1L]] <- row("split_forced", selAF, fB, B, A)
    }
  }
  tab <- if (SAVE_COUNTS) data.frame(setting = s$setting, rep = r, cells,
                                     p = probs, count = counts, count_A = A, count_B = B) else NULL
  list(results = do.call(rbind, rows), counts = tab)
}

# 7. SUMMARIES AND DENOMINATORS -------------------------------------------------
# Original-style fields: R, keep, n_int, fail, boundary, cov, mcse, cov_inf,
# width, heur_agree. All rates are proportions, not percentages.
#   keep     = number retaining XY / all R
#   n_int    = number retaining XY (NOT necessarily valid CIs)
#   fail     = no valid finite CI / number retaining XY
#   boundary = boundary_estimable status / number retaining XY
#   cov      = # covered / # valid finite CIs
#   cov_inf  = (# covered + # failed after retaining XY) / # retaining XY
#              Legacy diagnostic counting [-Inf,Inf] as coverage. Not evidence
#              of valid/useful inference; numerical errors count here only to
#              reproduce the original metric, NOT as genuine reported CIs.
#   width    = median finite CI width; also record mean_width
#   mcse     = binomial Monte Carlo SE of conditional coverage
# Additional metrics use all R unless otherwise labeled, or finite CI subset.
# Selection failures are counted separately and never silently dropped.

safe_mean <- function(x) if (length(x)) mean(x) else NA_real_
safe_median <- function(x) if (length(x)) median(x) else NA_real_
ratio <- function(a, b) if (b > 0) a / b else NA_real_
rate_true <- function(x) sum(x %in% TRUE) / length(x)

summarise_group <- function(d) {
  R <- nrow(d); retained <- d$kept %in% TRUE; ok <- d$finite_ci %in% TRUE
  n_int <- sum(retained); n_ok <- sum(ok); n_cover <- sum(d$covered %in% TRUE)
  cvr <- ratio(n_cover, n_ok)
  beta <- d$beta[1L]; errors <- d$est[ok] - beta
  wid <- d$hi[ok] - d$lo[ok]
  sel_ok <- !is.na(d$selected_mask)
  missing <- d$missing_true_term %in% TRUE; extra <- d$extra_term %in% TRUE
  heu_ok <- retained & !is.na(d$heur_fail) &
    d$status %in% c("exists", "boundary_estimable", "not_estimable")
  regular <- ok & d$status == "exists"; bound_ok <- ok & d$status == "boundary_estimable"
  data.frame(setting = d$setting[1L], method = d$method[1L], rule = d$rule[1L],
             n = d$n[1L], K = d$K[1L], per_cell = d$n[1L] / (4 * d$K[1L]),
             beta = beta, true_mask = d$true_mask[1L], true_model = d$true_model[1L],
             xz_on = d$xz_on[1L], yz_on = d$yz_on[1L],
             xz_strength = d$xz_strength[1L], yz_strength = d$yz_strength[1L],
             eps = d$eps[1L], split_mode = d$split_mode[1L], search_mode = d$search_mode[1L],
             R = R, keep = n_int / R, n_int = n_int,
             fail = ratio(sum(retained & !ok), n_int),
             boundary = ratio(sum(retained & d$status == "boundary_estimable"), n_int),
             cov = cvr, mcse = if (n_ok > 0) sqrt(cvr * (1 - cvr) / n_ok) else NA_real_,
             cov_inf = ratio(n_cover + sum(retained & !ok), n_int),
             width = safe_median(wid),
             heur_agree = safe_mean(d$heur_fail[heu_ok] == (d$status[heu_ok] == "not_estimable")),
             n_finite = n_ok, n_cover = n_cover, finite_rate = n_ok / R,
             success_cover = n_cover / R,
             cover_given_regular = ratio(sum(d$covered[regular] %in% TRUE), sum(regular)),
             cover_given_boundary = ratio(sum(d$covered[bound_ok] %in% TRUE), sum(bound_ok)),
             n_regular = sum(regular), n_boundary = sum(bound_ok),
             not_estimable_rate = ratio(sum(retained & d$status == "not_estimable"), n_int),
             numerical_error_rate = ratio(sum(retained & d$status == "error"), n_int),
             inference_error_all = mean(d$status == "error"),
             selection_fail = mean(!sel_ok),
             model_accuracy = rate_true(d$correct_model),
             target_model_accuracy = rate_true(d$correct_target_model),
             select_XY = rate_true(d$selected_XY), select_XZ = rate_true(d$selected_XZ),
             select_YZ = rate_true(d$selected_YZ),
             underfit_only = sum(sel_ok & missing & !extra) / R,
             overfit_only = sum(sel_ok & !missing & extra) / R,
             mixed_misspecification = sum(sel_ok & missing & extra) / R,
             bias = safe_mean(errors), rmse = sqrt(safe_mean(errors^2)),
             empirical_sd = if (n_ok > 1L) sd(d$est[ok]) else NA_real_,
             mean_se = safe_mean(d$se[ok]), mean_width = safe_mean(wid),
             mean_n_select = safe_mean(d$n_select[!is.na(d$n_select)]),
             mean_n_infer = mean(d$n_infer),
             mean_zero_cells = mean(d$zero_cells), mean_zero_infer = mean(d$zero_infer),
             p_any_zero_infer = mean(d$zero_infer > 0), stringsAsFactors = FALSE)
}

summarise_results <- function(raw) {
  groups <- split(raw, list(raw$setting, raw$rule, raw$method), drop = TRUE)
  out <- do.call(rbind, lapply(groups, summarise_group)); rownames(out) <- NULL
  method_order <- c("naive", "split", "full", "naive_half", "oracle_full",
                    "oracle_split", "naive_forced", "split_forced")
  out <- out[order(out$setting, match(out$rule, RULES), match(out$method, method_order)), ]
  rownames(out) <- NULL; out
}

summarise_by_model <- function(raw) {
  # Conditional on exact selected model. Report counts because some models are
  # rarely selected. Coverage differences need not be pure selection bias.
  raw$selected_group <- ifelse(is.na(raw$selected_mask), "SELECTION_ERROR", as.character(raw$selected_mask))
  groups <- split(raw, list(raw$setting, raw$rule, raw$method, raw$selected_group), drop = TRUE)
  out <- do.call(rbind, lapply(groups, function(d) {
    s <- summarise_group(d)
    s$selected_model <- d$selected_model[1L]; s$selected_mask <- d$selected_mask[1L]
    s$correct_model_group <- d$correct_model[1L]
    s$correct_target_group <- d$correct_target_model[1L]
    s$selection_frequency <- nrow(d) / N_REP
    s
  }))
  rownames(out) <- NULL; out
}

summarise_by_correctness <- function(raw) {
  raw$correct_group <- ifelse(is.na(raw$correct_model), "SELECTION_ERROR",
                              ifelse(raw$correct_model, "correct", "incorrect"))
  groups <- split(raw, list(raw$setting, raw$rule, raw$method, raw$correct_group), drop = TRUE)
  out <- do.call(rbind, lapply(groups, function(d) {
    s <- summarise_group(d); s$correct_group <- d$correct_group[1L]
    s$group_frequency <- nrow(d) / N_REP; s
  }))
  rownames(out) <- NULL; out
}

# Pairwise diagnostics: identical replications, but methods may report CIs on
# different subsets. On the common finite-CI subset, compare coverage, width
# and estimation error. This is a descriptive conditional comparison, not a
# causal decomposition of selection bias.
paired_diagnostics <- function(raw) {
  pairs <- list(c("naive", "split"), c("naive_half", "split"),
                c("oracle_full", "oracle_split"), c("split", "oracle_split"),
                c("naive", "oracle_full"), c("full", "oracle_full"))
  if (ADD_FORCED_XY) pairs <- c(pairs, list(c("naive_forced", "split_forced")))
  groups <- split(raw, list(raw$setting, raw$rule), drop = TRUE)
  out <- lapply(groups, function(d) do.call(rbind, lapply(pairs, function(pair) {
    a <- d[d$method == pair[1L], ]; b <- d[d$method == pair[2L], ]
    a <- a[order(a$rep), ]; b <- b[order(b$rep), ]
    stopifnot(identical(a$rep, b$rep))
    both <- a$finite_ci & b$finite_ci; R <- nrow(a)
    wdiff <- (a$hi[both] - a$lo[both]) - (b$hi[both] - b$lo[both])
    cdiff <- as.numeric(a$covered[both]) - as.numeric(b$covered[both])
    data.frame(setting = a$setting[1L], rule = a$rule[1L], n = a$n[1L], K = a$K[1L],
               beta = a$beta[1L], true_model = a$true_model[1L],
               method_A = pair[1L], method_B = pair[2L], R = R,
               n_both_finite = sum(both), both_finite_rate = mean(both),
               finite_A_only = mean(a$finite_ci & !b$finite_ci),
               finite_B_only = mean(b$finite_ci & !a$finite_ci),
               both_finite_cov_A = safe_mean(a$covered[both]),
               both_finite_cov_B = safe_mean(b$covered[both]),
               cov_diff_A_minus_B = safe_mean(cdiff),
               paired_cov_diff_mcse = if (length(cdiff) > 1) sd(cdiff) / sqrt(length(cdiff)) else NA_real_,
               mean_width_diff_A_minus_B = safe_mean(wdiff),
               mean_est_diff_A_minus_B = safe_mean(a$est[both] - b$est[both]))
  })))
  out <- do.call(rbind, out); rownames(out) <- NULL; out
}


# 7B. MATCHED POST-SELECTION INFERENCE -----------------------------------------
# For each replication, A selects one model. Naive Half fits it on A; Split
# fits exactly that SAME model on B. Neither method reselects on inference data.
# Match by (setting, rule, rep), never by row position in the entire raw table.
# Report both conditional coverage and success-and-cover rates on a common
# selected-XY denominator. Also separate the four possible XY-containing
# selected models. No repeated splitting until a desired model is selected.
# IMPORTANT: conditioning on both finite intervals is descriptive and can
# itself induce selection effects; it is not a proof of selective validity.
matched_summary <- function(raw) {
  a <- raw[raw$method == "naive_half", ]
  b <- raw[raw$method == "split", ]
  key <- c("setting", "rule", "rep")
  stopifnot(nrow(a) > 0L, nrow(a) == nrow(b),
            !anyDuplicated(a[key]), !anyDuplicated(b[key]))
  a <- a[order(a$setting, a$rule, a$rep), ]
  b <- b[order(b$setting, b$rule, b$rep), ]
  stopifnot(all(a$setting == b$setting), all(a$rule == b$rule),
            all(a$rep == b$rep), identical(a$selected_mask, b$selected_mask),
            all(a$beta == b$beta))
  if (any(a$n_infer != b$n_infer)) warning("Matched methods have unequal inference sample sizes in some replications.")
  groups <- split(seq_len(nrow(a)), list(a$setting, a$rule), drop = TRUE)
  out <- lapply(groups, function(idx) {
    aa <- a[idx, ]; bb <- b[idx, ]; R <- nrow(aa)
    one <- function(mask) {
      # mask = NA: aggregate all XY-containing selected models.
      # Otherwise restrict to one particular model selected on A.
      eligible <- aa$selected_mask %in% c(1L, 3L, 5L, 7L)
      if (!is.na(mask)) eligible <- eligible & aa$selected_mask %in% mask
      n_sel <- sum(eligible)
      both <- eligible & aa$finite_ci %in% TRUE & bb$finite_ci %in% TRUE
      n_both <- sum(both)
      ac <- aa$covered %in% TRUE; bc <- bb$covered %in% TRUE
      diff <- as.numeric(ac[both]) - as.numeric(bc[both])
      common <- data.frame(setting = aa$setting[1], rule = aa$rule[1],
                           n = aa$n[1], K = aa$K[1], beta = aa$beta[1],
                           xz_on = aa$xz_on[1], yz_on = aa$yz_on[1],
                           xz_strength = aa$xz_strength[1], yz_strength = aa$yz_strength[1],
                           true_model = aa$true_model[1], selected_mask = mask,
                           selected_model = if (is.na(mask)) "All selected XY models" else model_name(mask),
                           R = R, n_selected = n_sel, n_both_finite = n_both,
                           selected_rate = n_sel / R, both_finite_rate = ratio(n_both, n_sel),
                           paired_diff = safe_mean(diff),
                           paired_diff_mcse = if (n_both > 1L) sd(diff)/sqrt(n_both) else NA_real_)
      row <- function(d, label, covered) {
        ok <- eligible & d$finite_ci %in% TRUE
        est <- d$est[both]; se <- d$se[both]; err <- est - d$beta[1]
        cov <- ratio(sum(covered & both), n_both)
        cbind(common, data.frame(method = label, n_finite = sum(ok),
                                 paired_cov = cov,
                                 paired_mcse = if (n_both > 0L) sqrt(cov * (1-cov)/n_both) else NA_real_,
                                 conditional_cov = ratio(sum(covered & ok), sum(ok)),
                                 success_cover_selected = ratio(sum(covered & ok), n_sel),
                                 failure_selected = ratio(sum(eligible & !ok), n_sel),
                                 paired_bias = safe_mean(err), paired_rmse = sqrt(safe_mean(err^2)),
                                 paired_width = safe_median(d$hi[both] - d$lo[both]),
                                 paired_mean_se = safe_mean(se)))
      }
      rbind(row(aa, "naive_half", ac), row(bb, "split", bc))
    }
    do.call(rbind, lapply(c(NA_integer_, 1L, 3L, 5L, 7L), one))
  })
  ans <- do.call(rbind, out); rownames(ans) <- NULL
  ans
}

# 8. BUILT-IN SMOKE TESTS --------------------------------------------------------
# These run before the long experiment and stop on major logic failures.
self_test <- function() {
  cells <- make_cells(3L); designs <- lapply(0:7, function(m) make_design(cells, m))
  pr <- true_probs(cells, 0.7, TRUE, TRUE)$p
  stopifnot(length(pr) == 12, all(pr > 0), abs(sum(pr) - 1) < 1e-12)
  for (k in 1:3) {
    p <- pr[cells$z == k]  # order 00,10,01,11
    stopifnot(abs(log(p[1] * p[4] / (p[2] * p[3])) - 0.7) < 1e-10)
  }
  stopifnot(ncol(designs[[8]]) == 10L, ncol(designs[[1]]) == 5L)
  for (D in designs) stopifnot(rank_mat(D) == ncol(D))
  set.seed(BASE_SEED); y <- as.integer(rmultinom(1, 100, pr))
  spl <- split_counts(y, 0.5, "exact")
  stopifnot(sum(spl$A) == 50L, sum(spl$B) == 50L, all(spl$A + spl$B == y))
  # Full positive table: ordinary MLE exists, beta=0 for a constant table.
  f <- fit_model(rep(5, 12), designs[[8]], 7L)
  stopifnot(f$status == "exists", abs(f$est) < 1e-8,
            abs(f$se - sqrt(4 / 15)) < 1e-6)
  # Whole site absent: full-model MLE does not exist but common XY is estimable.
  yb <- ifelse(cells$z == 3, 0, 5)
  f <- fit_model(yb, designs[[8]], 7L)
  stopifnot(f$status == "boundary_estimable", f$n_face == 8L,
            abs(f$est) < 1e-8, abs(f$se - sqrt(4 / 10)) < 1e-6)
  # All X=1 cells absent: no estimable XY interaction.
  yn <- ifelse(cells$x == 1, 0, 5)
  f <- fit_model(yn, designs[[8]], 7L)
  stopifnot(f$status == "not_estimable", is.infinite(f$lo), is.infinite(f$hi))
  ff <- fit_all(rep(5, 12), designs)
  for (rule in RULES) {
    stopifnot(select_model(ff, 60, rule)$mask == 0L)
    stopifnot(select_model(ff, 60, rule, force_xy = TRUE)$mask == 1L)
  }
  # End-to-end integration test: one simulation, all methods, then summaries.
  s <- make_grid()[1L, , drop = FALSE]
  cells_s <- make_cells(s$K)
  pp <- true_probs(cells_s, s$beta, s$xz_on, s$yz_on, s$xz_strength, s$yz_strength)$p
  dd <- lapply(0:7, function(m) make_design(cells_s, m))
  test <- simulate_one(s, 1L, cells_s, pp, dd)$results
  stopifnot(nrow(test) == length(RULES) * (if (ADD_FORCED_XY) 8L else 6L),
            all(summarise_results(test)$R == 1L))
  for (rule in RULES) {
    a <- test[test$rule == rule & test$method == "naive_half", ]
    b <- test[test$rule == rule & test$method == "split", ]
    stopifnot(identical(a$selected_mask, b$selected_mask))
    if (SPLIT_MODE == "exact" && s$n %% 2 == 0 && EPS == 0.5) {
      stopifnot(a$n_infer == b$n_infer, a$n_infer == s$n / 2)
    }
  }
  # Check matched summaries (the overall paired count cannot exceed selected count).
  mt <- matched_summary(test)
  stopifnot(all(mt$n_both_finite <= mt$n_selected), all(mt$n_selected <= mt$R))
  cat("Built-in probability, splitting, selection, facial-set and integration tests passed.\n")
}

# 9. RUN AND SAVE ---------------------------------------------------------------
# Intermediate .rds files are saved for each completed setting. They can be
# combined with readRDS if a long run is interrupted. The output directory is
# unique, so old results cannot accidentally be mixed with new results.
write_gz_csv <- function(d, path) {
  con <- gzfile(path, open = "wt"); on.exit(close(con), add = TRUE)
  write.csv(d, con, row.names = FALSE, na = "NA")
}
round_for_display <- function(d, digits = 4L) {
  cols <- vapply(d, is.numeric, logical(1)); d[cols] <- lapply(d[cols], round, digits = digits); d
}

main <- function() {
  vars <- ls(globalenv()); cl <- parallel::makeCluster(7L); parallel::clusterExport(cl, vars, envir = globalenv()); .CL <<- cl
  self_test()
  grid <- make_grid()
  stopifnot(nrow(grid) > 0L, N_REP < 100000L)
  dir.create(OUTPUT_ROOT, recursive = TRUE, showWarnings = FALSE)
  outdir <- tempfile(pattern = paste0("STAT562_simulation_", format(Sys.time(), "%Y%m%d_%H%M%S"), "_"),
                     tmpdir = OUTPUT_ROOT)
  dir.create(outdir, recursive = TRUE); dir.create(file.path(outdir, "checkpoints"))
  write.csv(grid, file.path(outdir, "settings.csv"), row.names = FALSE)
  capture.output(sessionInfo(), file = file.path(outdir, "sessionInfo.txt"))
  settings_text <- c(paste("Base seed:", BASE_SEED), paste("Replications:", N_REP),
                     paste("Rules:", paste(RULES, collapse = ", ")),
                     paste("Search:", SEARCH_MODE), paste("Split:", SPLIT_MODE, EPS),
                     paste("Forced XY methods:", ADD_FORCED_XY), paste("Heuristic check:", CHECK_HEURISTIC),
                     paste("Confidence level:", CONF_LEVEL), paste("Cores:", N_CORES))
  writeLines(settings_text, file.path(outdir, "run_settings.txt"))
  cat("Output directory:", outdir, "\n")
  cat("DGP settings:", nrow(grid), "| replications per setting:", N_REP,
      "| generated tables:", nrow(grid) * N_REP, "\n")
  start <- Sys.time()
  all_raw <- vector("list", nrow(grid)); all_counts <- vector("list", nrow(grid))
  all_probs <- vector("list", nrow(grid))
  for (ii in seq_len(nrow(grid))) {
    s <- grid[ii, , drop = FALSE]
    cells <- make_cells(s$K)
    truth <- true_probs(cells, s$beta, s$xz_on, s$yz_on, s$xz_strength, s$yz_strength)
    designs <- lapply(0:7, function(m) make_design(cells, m))
    all_probs[[ii]] <- data.frame(setting = s$setting, n = s$n, K = s$K, beta = s$beta,
                                  true_model = s$true_model, cells, p = truth$p,
                                  expected_count = s$n * truth$p,
                                  a_k = truth$a[cells$z], b_k = truth$b[cells$z],
                                  c_k = truth$c[cells$z])
    cat(sprintf("[%d/%d] n=%d K=%d beta=%.2f truth=%s ... ",
                ii, nrow(grid), s$n, s$K, s$beta, s$true_model))
    flush.console(); t0 <- Sys.time()
    worker <- function(r) simulate_one(s, r, cells, truth$p, designs)
    reps <- if (N_CORES > 1L && .Platform$OS.type != "windows") {
      parallel::mclapply(seq_len(N_REP), worker, mc.cores = N_CORES, mc.set.seed = FALSE)
    } else { f <- function(r, s, cells, p, designs) simulate_one(s, r, cells, p, designs); environment(f) <- globalenv(); parallel::parLapplyLB(.CL, seq_len(N_REP), f, s = s, cells = cells, p = truth$p, designs = designs) }
    if (any(vapply(reps, inherits, logical(1), what = "try-error"))) {
      stop("A parallel worker failed. Re-run with N_CORES <- 1 to diagnose.")
    }
    raw <- do.call(rbind, lapply(reps, `[[`, "results")); rownames(raw) <- NULL
    cnt <- if (SAVE_COUNTS) do.call(rbind, lapply(reps, `[[`, "counts")) else NULL
    all_raw[[ii]] <- raw; all_counts[ii] <- list(cnt)
    saveRDS(list(setting = s, probabilities = all_probs[[ii]], raw = raw, counts = cnt),
            file.path(outdir, "checkpoints", sprintf("setting_%03d.rds", s$setting)))
    cat(sprintf("done (%.1f s)\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))
    flush.console()
  }
  raw <- do.call(rbind, all_raw); rownames(raw) <- NULL
  summary <- summarise_results(raw)
  by_model <- summarise_by_model(raw)
  by_correct <- summarise_by_correctness(raw)
  paired <- paired_diagnostics(raw)
  matched <- matched_summary(raw)
  probs <- do.call(rbind, all_probs)
  counts <- if (SAVE_COUNTS) do.call(rbind, all_counts) else NULL
  expected_rows <- nrow(grid) * N_REP * length(RULES) * (if (ADD_FORCED_XY) 8L else 6L)
  stopifnot(nrow(raw) == expected_rows,
            all(summary$R == N_REP), all(summary$n_cover <= summary$n_finite),
            all(summary$n_finite <= summary$n_int),
            all(summary$n_int <= summary$R),
            all(abs(summary$model_accuracy + summary$underfit_only + summary$overfit_only +
                      summary$mixed_misspecification + summary$selection_fail - 1) < 1e-10))
  # Full precision in machine-readable CSV. Only console display is rounded.
  write.csv(summary, file.path(outdir, "summary_all_methods.csv"), row.names = FALSE)
  core <- summary[summary$method %in% c("naive", "split", "full"), ]
  original_cols <- c("setting", "method", "n", "K", "per_cell", "beta", "rule", "R",
                     "keep", "n_int", "fail", "boundary", "cov", "mcse", "cov_inf", "width",
                     "heur_agree", "true_model", "eps", "finite_rate", "success_cover",
                     "model_accuracy", "bias", "rmse", "empirical_sd", "mean_se")
  core <- core[, original_cols]
  write.csv(core, file.path(outdir, "summary_original_style.csv"), row.names = FALSE)
  write.csv(by_model, file.path(outdir, "summary_by_selected_model.csv"), row.names = FALSE)
  write.csv(by_correct, file.path(outdir, "summary_by_model_correctness.csv"), row.names = FALSE)
  write.csv(paired, file.path(outdir, "paired_diagnostics.csv"), row.names = FALSE)
  write.csv(matched, file.path(outdir, "summary_matched_post_inference.csv"), row.names = FALSE)
  write.csv(probs, file.path(outdir, "cell_probabilities.csv"), row.names = FALSE)
  write_gz_csv(raw, file.path(outdir, "raw_results.csv.gz"))
  if (SAVE_COUNTS) write_gz_csv(counts, file.path(outdir, "generated_counts.csv.gz"))
  # RDS preserves logical types and infinite interval endpoints exactly.
  saveRDS(list(settings = grid, summary = summary, original_style = core,
               by_model = by_model, by_correct = by_correct, paired = paired, matched = matched,
               probabilities = probs, raw = raw, counts = counts),
          file.path(outdir, "simulation_results.rds"))
  # Write a compact diagnostic file, even when no numerical errors occurred.
  bad <- raw[raw$status %in% c("error", "selection_error") | nzchar(raw$fit_warning), ]
  write_gz_csv(bad, file.path(outdir, "fit_diagnostics.csv.gz"))
  show_cols <- c("setting", "method", "n", "beta", "rule", "true_model", "keep", "fail",
                 "cov", "width", "finite_rate", "model_accuracy", "bias", "rmse")
  cat("\nOriginal three methods (first 36 summary rows; complete results in CSV):\n")
  print(round_for_display(head(core[, show_cols], 36)), row.names = FALSE)
  cat("\nTotal elapsed minutes:", round(as.numeric(difftime(Sys.time(), start, units = "mins")), 2), "\n")
  cat("Results saved in:", outdir, "\n")
  cat("For follow-up analysis, share simulation_results.rds or summary_all_methods.csv,\n",
      "summary_by_selected_model.csv, summary_by_model_correctness.csv and paired_diagnostics.csv.\n", sep = "")
  invisible(list(outdir = outdir, summary = summary, original_style = core,
                 matched = matched, by_model = by_model, paired = paired))
}

# 10. INTERACTIVE FIGURES -------------------------------------------------------
# All plots are printed via print(p) in RStudio. No ggsave(), png(), pdf(),
# or other file device is used. The returned named list keeps every plot in
# memory, so you can redraw any one even if RStudio's plot history is limited.
# A non-interactive Rscript session would otherwise open Rplots.pdf by default;
# explicitly skip display there to honor the no-image-files requirement.
make_figures <- function(summary, matched) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    install.packages("ggplot2", repos = "https://cloud.r-project.org")
  }
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("ggplot2 is required for plotting")
  library(ggplot2)
  labels <- c(naive = "Naive", split = "Split", full = "Full",
              naive_half = "Naive Half", oracle_full = "Oracle Full",
              oracle_split = "Oracle Split", naive_forced = "Naive Forced",
              split_forced = "Split Forced")
  decorate <- function(d, methods) {
    d$method <- factor(d$method, levels = methods, labels = unname(labels[methods]))
    d$beta_label <- factor(paste0("Beta = ", d$beta),
                           levels = paste0("Beta = ", sort(unique(d$beta))))
    d$scenario <- paste0("XZ=", as.integer(d$xz_on), ", YZ=", as.integer(d$yz_on))
    # Include additional settings in the facet when users expand the grid.
    if (length(unique(d$K)) > 1L) d$scenario <- paste0("K=", d$K, "; ", d$scenario)
    if (length(unique(d$xz_strength[d$xz_on %in% TRUE])) > 1L ||
        length(unique(d$yz_strength[d$yz_on %in% TRUE])) > 1L) {
      d$scenario <- paste0(d$scenario, " (", d$xz_strength, ", ", d$yz_strength, ")")
    }
    d
  }
  make_plot <- function(d, metric, ylabel, title, subtitle, reference = NULL,
                        probability = FALSE, mark_n = FALSE) {
    # NA coverage (zero eligible intervals) is missing, NOT zero.
    p <- ggplot(d, aes(x = n, y = .data[[metric]], colour = method,
                       shape = method, group = method)) +
      geom_line(linewidth = 0.7, na.rm = TRUE) +
      geom_point(size = 2.3, na.rm = TRUE) +
      facet_grid(scenario ~ beta_label) +
      scale_x_continuous(breaks = sort(unique(d$n))) +
      labs(x = "Total sample size", y = ylabel, title = title, subtitle = subtitle,
           colour = "Method", shape = "Method") +
      theme_bw(base_size = 11) +
      theme(legend.position = "bottom", panel.grid.minor = element_blank(),
            plot.title = element_text(face = "bold"),
            strip.text = element_text(face = "bold", size = 9))
    if (!is.null(reference)) p <- p + geom_hline(yintercept = reference, linetype = "dashed")
    if (probability) p <- p + coord_cartesian(ylim = c(0, 1))
    if (mark_n) {
      # Annotate denominator once per x/facet (the two methods share it).
      ann <- d[!duplicated(d[c("scenario", "beta_label", "n")]), ]
      p <- p + geom_text(data = ann, aes(x = n, y = 0.05, label = n_both_finite),
                         inherit.aes = FALSE, size = 2.4, colour = "grey35")
    }
    p
  }
  plots <- list()
  add <- function(name, plot) { plots[[name]] <<- plot }
  core_methods <- c("naive", "split", "full")
  pair_methods <- c("naive_half", "split")
  core <- decorate(summary[summary$method %in% core_methods, ], core_methods)
  md <- decorate(matched, pair_methods)
  # Same 8 figures as the old visualization script, for each criterion.
  specs <- list(
    Coverage = list("cov", "Conditional coverage", CONF_LEVEL, TRUE),
    Width = list("width", "Median CI width", NULL, FALSE),
    Model_Accuracy = list("model_accuracy", "Exact model selection rate", NULL, TRUE),
    Keep_Rate = list("keep", "XY retention rate", NULL, TRUE),
    Bias = list("bias", "Estimation bias", 0, FALSE),
    RMSE = list("rmse", "RMSE", NULL, FALSE),
    Failure_Rate = list("fail", "Failure rate given XY retained", NULL, TRUE),
    Finite_Rate = list("finite_rate", "Finite CI rate", NULL, TRUE))
  for (criterion in unique(as.character(summary$rule))) {
    d <- core[core$rule == criterion, , drop = FALSE]
    m <- md[md$rule == criterion & is.na(md$selected_mask), , drop = FALSE]
    for (nm in names(specs)) {
      sp <- specs[[nm]]
      add(paste(criterion, nm, sep = "_"), make_plot(d, sp[[1]], sp[[2]],
                                                     paste(nm, "-", criterion), "Original three methods; method-specific denominators",
                                                     sp[[3]], sp[[4]]))
    }
    # Primary post-inference comparison: same A-selected model and common reps.
    add(paste0(criterion, "_Matched_Coverage"), make_plot(m, "paired_cov", "Paired coverage",
                                                          paste("Naive Half vs Split -", criterion),
                                                          "Same A-selected model; common finite CIs; numbers show paired denominator",
                                                          CONF_LEVEL, TRUE, TRUE))
    add(paste0(criterion, "_Matched_Success_Cover"), make_plot(m, "success_cover_selected",
                                                               "Finite CI and cover / selected XY", paste("Matched success and coverage -", criterion),
                                                               "Common selected-XY denominator; failures do not count as successes", NULL, TRUE))
    add(paste0(criterion, "_Matched_Width"), make_plot(m, "paired_width", "Median CI width",
                                                       paste("Matched CI width -", criterion), "Common finite CIs"))
    add(paste0(criterion, "_Matched_Bias"), make_plot(m, "paired_bias", "Estimation bias",
                                                      paste("Matched bias -", criterion), "Common finite CIs", 0))
    add(paste0(criterion, "_Matched_RMSE"), make_plot(m, "paired_rmse", "RMSE",
                                                      paste("Matched RMSE -", criterion), "Common finite CIs"))
    # Four separate selected-model strata; not pooled across different models.
    # An empty stratum is retained as NA so its zero denominator is visible.
    for (mask in c(1L, 3L, 5L, 7L)) {
      mm <- md[md$rule == criterion & md$selected_mask %in% mask, , drop = FALSE]
      add(paste0(criterion, "_Selected_Model_", mask), make_plot(mm, "paired_cov", "Paired coverage",
                                                                 paste("Selected model", model_name(mask), "-", criterion),
                                                                 "Same selected model; numbers show common finite CI denominator",
                                                                 CONF_LEVEL, TRUE, TRUE))
    }
  }
  plots
}

show_figures <- function(plots) {
  if (!interactive()) {
    message("Non-interactive session: plots not displayed (no figure files created). Use RStudio to display them.")
    return(invisible(plots))
  }
  for (nm in names(plots)) {
    cat("Displaying:", nm, "\n")
    print(plots[[nm]])
  }
  cat("Displayed", length(plots), "plots. Use the Plots pane back/forward arrows,\n",
      "or print(plots[[name]]) to redraw any figure. No figures saved.\n", sep = " ")
  invisible(plots)
}

# 11. ENTRY POINT --------------------------------------------------------------
# Open this file in RStudio and click Source (not Rscript for visual output).
# RUN_MODE='existing' allows replotting old runs without repeating simulations.
if (RUN_MODE == "simulate") {
  simulation <- main()
} else {
  path <- file.choose()
  if (!grepl("\\.rds$", path, ignore.case = TRUE)) stop("Select simulation_results.rds, not a CSV file.")
  old <- readRDS(path)
  stopifnot(is.list(old), !is.null(old$summary), !is.null(old$raw))
  simulation <- list(outdir = dirname(path), summary = old$summary,
                     original_style = old$original_style,
                     matched = matched_summary(old$raw), by_model = old$by_model,
                     paired = old$paired)
  # Keep new matched table separate from the previous numerical results.
  # In existing mode it remains in memory; no existing files are overwritten.
  rm(old)
}
if (PLOT_RESULTS) {
  plots <- make_figures(simulation$summary, simulation$matched)
  show_figures(plots)
}
# Examples (after sourcing):
# names(plots)
# print(plots[["AIC_Matched_Coverage"]])
# print(plots[["BIC_Selected_Model_7"]])
# View(simulation$matched)
