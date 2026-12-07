### Case study analysis for the STAT 562 project:
### Compares 6 methods matching the simulation study (full, mh, naive_kept,
### split_kept, naive_drop, split_drop) on two canonical 2 x 2 x K datasets
### from Agresti:
###   1. 8-Center Clinical Trial (K = 8, n = 273; sparse with 2 zero cells)
###   2. Dayton High School Drug Survey (K = 2, n = 2,276; dense contrast)
###
### Usage:
###   Rscript run_case_study.R        # default: 500 random 50/50 splits
###   Rscript run_case_study.R full   # 2,000 random 50/50 splits

source("R/pipeline_functions.R")

args  <- commandArgs(trailingOnly = TRUE)
B     <- if ("full" %in% args) 2000L else 500L
EPS   <- 0.5
RULES <- c("AIC", "BIC")

### ---- 1. Define the real datasets -------------------------------------------
### Counts match make_cells(K) order: X varies fastest ("no", "yes"),
### then Y ("no", "yes"), then Z ("A", "B", ...).
### Within each stratum Z: (X=no/Y=no, X=yes/Y=no, X=no/Y=yes, X=yes/Y=yes).

datasets <- list(
  eight_center = list(
    label  = "8-Center Clinical Trial",
    K      = 8L,
    # X = Treatment (no = Control, yes = Drug)
    # Y = Response  (no = Failure, yes = Success)
    # Z = Center 1..8 (A..H)
    counts = c(
      27, 25, 10, 11,   # Center 1
      10,  4, 22, 16,   # Center 2
      12,  5,  7, 14,   # Center 3
      16, 14,  1,  2,   # Center 4
      12, 11,  0,  6,   # Center 5
      10, 10,  0,  1,   # Center 6
       8,  4,  1,  1,   # Center 7
       1,  2,  6,  4    # Center 8
    )
  ),
  dayton = list(
    label  = "Dayton Drug Survey",
    K      = 2L,
    # X = Cigarettes (no, yes)
    # Y = Marijuana  (no, yes)
    # Z = Alcohol    (A = No, B = Yes)
    counts = c(
      279,  43,  2,   3,  # Alcohol = No
      456, 538, 44, 911   # Alcohol = Yes
    )
  )
)

### ---- 2. Local helpers for MH and keep_xy = TRUE ----------------------------

### Backward elimination over nuisance terms (X:Z, Y:Z) while keeping X:Y fixed
select_back_keep_xy <- function(counts, cells, rule) {
  k      <- if (rule == "AIC") 2 else log(sum(counts))
  cur    <- FULL_TERMS
  cur_ic <- ic(fit_ll(counts, cells, make_formula(cur)), k)
  path   <- model_name(cur)
  repeat {
    droppable <- setdiff(cur, "X:Y")
    if (!length(droppable)) break
    cand <- sapply(droppable, function(d) {
      ic(fit_ll(counts, cells, make_formula(setdiff(cur, d))), k)
    })
    if (min(cand) >= cur_ic) break
    cur    <- setdiff(cur, names(which.min(cand)))
    cur_ic <- min(cand)
    path   <- c(path, model_name(cur))
  }
  list(terms = cur, formula = make_formula(cur), path = path)
}

### Mantel-Haenszel common log odds ratio and 95% CI (Robins-Breslow-Greenland)
mh_interval <- function(counts, K) {
  out <- list(kept = TRUE, est = NA_real_, se = NA_real_,
              lo = NA_real_, hi = NA_real_, status = NA_character_,
              heur_fail = NA)
  tryCatch({
    arr <- array(counts, dim = c(2L, 2L, K))
    res <- stats::mantelhaen.test(arr, correct = FALSE)
    or  <- unname(res$estimate)
    ci  <- unname(res$conf.int)
    if (is.finite(or) && or > 0 && all(is.finite(ci)) && all(ci > 0)) {
      out$est    <- log(or)
      out$lo     <- log(ci[1])
      out$hi     <- log(ci[2])
      out$se     <- (out$hi - out$lo) / (2 * qnorm(0.975))
      out$status <- "exists"
    } else {
      out$status <- "not_estimable"
      out$lo     <- -Inf
      out$hi     <- Inf
    }
    out
  }, error = function(e) {
    out$status <- "error"
    out$lo     <- -Inf
    out$hi     <- Inf
    out
  })
}

### ---- 3. Run all 6 methods for one dataset x rule ---------------------------

run_one_case <- function(ds_id, ds, rule, B, eps) {
  cells  <- make_cells(ds$K)
  counts <- ds$counts
  n_tot  <- sum(counts)
  z_obs  <- sum(counts == 0)

  # Single-dataset fits on 100% of the data
  res_full       <- xy_interval(counts, cells, FULL_TERMS)
  res_mh         <- mh_interval(counts, ds$K)
  sel_naive_kept <- select_back_keep_xy(counts, cells, rule)
  res_naive_kept <- xy_interval(counts, cells, sel_naive_kept$terms)
  sel_naive_drop <- select_back(counts, cells, rule)
  res_naive_drop <- xy_interval(counts, cells, sel_naive_drop$terms)

  # Repeated 50/50 sample splitting (paired halves for split_kept & split_drop)
  person    <- rep(seq_along(counts), counts)
  base_seed <- SEED * 1000L + match(ds_id, names(datasets)) * 100L +
               match(rule, RULES) * 10L

  make_split_row <- function(method_name, b, terms, sp, zA, zB) {
    data.frame(
      dataset      = ds_id,
      label        = ds$label,
      rule         = rule,
      method       = method_name,
      split_id     = b,
      model        = model_name(terms),
      kept         = sp$kept,
      est          = sp$est,
      se           = sp$se,
      lo           = sp$lo,
      hi           = sp$hi,
      width        = if (isTRUE(sp$kept) && is.finite(sp$lo) && is.finite(sp$hi))
                       sp$hi - sp$lo else NA_real_,
      status       = as.character(sp$status),
      heur_fail    = sp$heur_fail,
      zero_cells_A = zA,
      zero_cells_B = zB,
      stringsAsFactors = FALSE
    )
  }

  split_kept_list <- vector("list", B)
  split_drop_list <- vector("list", B)

  for (b in seq_len(B)) {
    set.seed(base_seed + b)
    inA <- runif(length(person)) < eps
    cA  <- tabulate(person[inA],  nbins = length(counts))
    cB  <- tabulate(person[!inA], nbins = length(counts))
    zA  <- sum(cA == 0)
    zB  <- sum(cB == 0)

    selA_kept <- select_back_keep_xy(cA, cells, rule)
    sp_kept   <- xy_interval(cB, cells, selA_kept$terms)
    split_kept_list[[b]] <- make_split_row("split_kept", b, selA_kept$terms, sp_kept, zA, zB)

    selA_drop <- select_back(cA, cells, rule)
    sp_drop   <- xy_interval(cB, cells, selA_drop$terms)
    split_drop_list[[b]] <- make_split_row("split_drop", b, selA_drop$terms, sp_drop, zA, zB)
  }

  splits_kept_df <- do.call(rbind, split_kept_list)
  splits_drop_df <- do.call(rbind, split_drop_list)

  make_summary_row <- function(method, model_str, keep_rate, fail_rate,
                               boundary_rate, est, se, lo, hi, width,
                               est_iqr = NA_real_) {
    data.frame(
      dataset       = ds_id,
      label         = ds$label,
      n             = n_tot,
      K             = ds$K,
      zero_cells    = z_obs,
      rule          = rule,
      method        = method,
      B             = if (grepl("^split", method)) B else 1L,
      model         = model_str,
      keep_rate     = keep_rate,
      fail_rate     = fail_rate,
      boundary_rate = boundary_rate,
      est           = est,
      est_iqr       = est_iqr,
      se            = se,
      lo            = lo,
      hi            = hi,
      width         = width,
      stringsAsFactors = FALSE
    )
  }

  summarise_single <- function(method, model_str, res) {
    make_summary_row(
      method        = method,
      model_str     = model_str,
      keep_rate     = as.numeric(res$kept),
      fail_rate     = if (res$kept)
                        as.numeric(res$status %in% c("not_estimable", "error")) else NA_real_,
      boundary_rate = if (res$kept)
                        as.numeric(res$status == "boundary_estimable") else NA_real_,
      est           = res$est,
      se            = res$se,
      lo            = res$lo,
      hi            = res$hi,
      width         = if (res$kept && is.finite(res$lo) && is.finite(res$hi))
                        res$hi - res$lo else NA_real_
    )
  }

  summarise_splits <- function(method, df) {
    rep_int <- df[df$kept, , drop = FALSE]
    ok      <- rep_int[rep_int$status %in% c("exists", "boundary_estimable"), , drop = FALSE]
    top_mod <- names(sort(table(df$model), decreasing = TRUE))[1]

    make_summary_row(
      method        = method,
      model_str     = paste0("mode: ", top_mod),
      keep_rate     = mean(df$kept),
      fail_rate     = if (nrow(rep_int))
                        mean(rep_int$status %in% c("not_estimable", "error")) else NA_real_,
      boundary_rate = if (nrow(rep_int))
                        mean(rep_int$status == "boundary_estimable") else NA_real_,
      est           = if (nrow(ok)) median(ok$est) else NA_real_,
      est_iqr       = if (nrow(ok)) IQR(ok$est) else NA_real_,
      se            = if (nrow(ok)) median(ok$se) else NA_real_,
      lo            = if (nrow(ok)) median(ok$lo) else NA_real_,
      hi            = if (nrow(ok)) median(ok$hi) else NA_real_,
      width         = if (nrow(ok)) median(ok$width) else NA_real_
    )
  }

  summary_rows <- rbind(
    summarise_single("full",       model_name(FULL_TERMS),          res_full),
    summarise_single("mh",         "Mantel-Haenszel",               res_mh),
    summarise_single("naive_kept", model_name(sel_naive_kept$terms), res_naive_kept),
    summarise_splits("split_kept", splits_kept_df),
    summarise_single("naive_drop", model_name(sel_naive_drop$terms), res_naive_drop),
    summarise_splits("split_drop", splits_drop_df)
  )

  list(
    summary = summary_rows,
    splits  = rbind(splits_kept_df, splits_drop_df)
  )
}

### ---- 4. Run all dataset x rule combinations and save -----------------------

cat(sprintf("Running case studies with B = %d random splits (eps = %.2f)...\n", B, EPS))

all_summary <- list()
all_splits  <- list()
idx <- 1L

for (ds_id in names(datasets)) {
  for (rule in RULES) {
    res <- run_one_case(ds_id, datasets[[ds_id]], rule, B = B, eps = EPS)
    all_summary[[idx]] <- res$summary
    all_splits[[idx]]  <- res$splits
    idx <- idx + 1L
  }
}

summary_df <- do.call(rbind, all_summary)
splits_df  <- do.call(rbind, all_splits)

num_cols <- c("keep_rate", "fail_rate", "boundary_rate", "est", "est_iqr", "se", "lo", "hi", "width")
summary_df[num_cols] <- lapply(summary_df[num_cols], function(v) round(v, 3))

dir.create("results", showWarnings = FALSE)
write.csv(summary_df, "results/case_study_summary.csv", row.names = FALSE)
write.csv(splits_df,  "results/case_study_splits.csv",  row.names = FALSE)

cat("\nSaved results/case_study_summary.csv and results/case_study_splits.csv\n\n")
print(summary_df[, c("dataset", "rule", "method", "model", "keep_rate",
                     "fail_rate", "boundary_rate", "est", "width")],
      row.names = FALSE)