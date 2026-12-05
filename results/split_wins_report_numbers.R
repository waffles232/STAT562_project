# Analysis script for results/SPLIT_WINS_REPORT.md and results/SPLIT_WINS_DETAILS.md.
# Run from the repo root:  Rscript results/split_wins_report_numbers.R
# Read-only: reads only results/summary_s*_*.csv; prints every number the two files cite.
options(width = 220)
rd <- function(f) read.csv(file.path("results", f), stringsAsFactors = FALSE)
S <- list(s1 = rd("summary_s1_2000.csv"), s2 = rd("summary_s2_1000.csv"),
          s3 = rd("summary_s3_2000.csv"), s4 = rd("summary_s4_2000.csv"),
          s5 = rd("summary_s5_2000.csv"), s6 = rd("summary_s6_2000.csv"),
          s7 = rd("summary_s7_2000.csv"), s8 = rd("summary_s8_1000.csv"))

# "consistent with 95%": cov + 2 MCSE >= 0.95. "clearly below": cov + 2 MCSE < 0.95.
ok    <- function(cov, se) !is.na(cov) & cov + 2 * se >= 0.95
below <- function(cov, se) !is.na(cov) & cov + 2 * se <  0.95
fmt <- function(cov, se, n) ifelse(is.na(cov), "none reported",
          sprintf("%.1f ± %.1f (N=%d)", 100 * cov, 200 * se, n))

wide <- function(d, keys, methods) {
  out <- unique(d[, keys, drop = FALSE])
  for (m in methods) {
    x <- d[d$method == m, c(keys, "cov", "cov_mcse", "cov_n", "report_rate", "med_width", "cov_all", "bias")]
    names(x)[-(seq_along(keys))] <- paste0(names(x)[-(seq_along(keys))], ".", m)
    out <- merge(out, x, by = keys, all.x = TRUE)
  }
  out
}
verdict <- function(w, comp = c("naive", "full")) {
  sp <- ok(w$cov.split, w$cov_mcse.split)
  cb <- Reduce(`&`, lapply(comp, function(m) below(w[[paste0("cov.", m)]], w[[paste0("cov_mcse.", m)]])))
  allok <- Reduce(`&`, lapply(c("split", comp), function(m) ok(w[[paste0("cov.", m)]], w[[paste0("cov_mcse.", m)]])))
  w$win <- sp & cb; w$allok <- allok; w$splitfail <- below(w$cov.split, w$cov_mcse.split)
  w
}
show <- function(w, cols) print(w[, cols], row.names = FALSE)
line <- function(w, m) fmt(w[[paste0("cov.", m)]], w[[paste0("cov_mcse.", m)]], w[[paste0("cov_n.", m)]])
row_out <- function(tag, w, ms) {
  cat(sprintf("\n[%s] setting %s\n", tag, w$setting))
  for (m in ms) cat(sprintf("  %-9s cov %s  report %.3f  width %.2f  cov_all %.1f  bias %.3f\n", m,
      line(w, m), w[[paste0("report_rate.", m)]], w[[paste0("med_width.", m)]],
      100 * w[[paste0("cov_all.", m)]], w[[paste0("bias.", m)]]))
}
tally <- function(tag, w, by = NULL) {
  cat(sprintf("\n== %s: %d settings; split wins %d; all fine %d; split clearly below %d\n",
              tag, nrow(w), sum(w$win), sum(w$allok), sum(w$splitfail)))
  if (!is.null(by)) {
    x <- cbind(w[, by, drop = FALSE], cells = 1, win = w$win, allok = w$allok, splitfail = w$splitfail)
    print(aggregate(x[, c("cells", "win", "allok", "splitfail")], by = x[, by, drop = FALSE], FUN = sum), row.names = FALSE)
  }
}
fm <- c("naive", "full", "split", "full_all")

## ---- S1 ----
k1 <- c("setting", "n", "beta", "K", "rule")
w1 <- verdict(wide(S$s1, k1, fm))
tally("S1", w1, c("beta", "rule"))
tally("S1 beta<=0.1", w1[w1$beta <= 0.1, ], c("K", "rule"))
show(w1[w1$beta >= 0.2, ], c(k1, "win", "allok", "splitfail"))
row_out("S1 clearest", w1[w1$n == 250 & w1$beta == 0 & w1$K == 3 & w1$rule == "AIC", ], fm)
cat("S1 full_all coverage range:", range(100 * w1$cov.full_all), "\n")
cat("S1 split low cells (cov+2se<.95):\n"); show(w1[w1$splitfail, ], c(k1, "cov.split", "cov_mcse.split", "cov_n.split"))
cat("S1 naive cov > 95 (cov - 2se > .95):\n"); show(w1[w1$cov.naive - 2 * w1$cov_mcse.naive > 0.95, ], c(k1, "cov.naive", "cov_n.naive"))
cat("S1 split / full_all width ratio at beta=0:", summary(w1$med_width.split / w1$med_width.full_all), "\n")
cat("S1 min cov_n split:", min(w1$cov_n.split), " naive:", min(w1$cov_n.naive), " full:", min(w1$cov_n.full), "\n")

## ---- S2 ----
k2 <- c("setting", "n", "beta", "K", "rule", "truth")
w2 <- verdict(wide(S$s2, k2, fm))
tally("S2", w2, c("truth", "beta"))
for (tr in c("current", "neither")) { cat("\n-- S2", tr, "\n"); show(w2[w2$truth == tr, ], c(k2, "cov.naive", "cov.full", "cov.split", "cov.full_all", "cov_n.split", "report_rate.split", "win", "splitfail")) }
row_out("S2 clearest", w2[w2$truth == "neither" & w2$beta == 0 & w2$K == 50 & w2$n == 500 & w2$rule == "AIC", ], fm)
row_out("S2 current same", w2[w2$truth == "current" & w2$beta == 0 & w2$K == 50 & w2$n == 500 & w2$rule == "AIC", ], fm)

## ---- S6 ----
k6 <- c("setting", "n", "beta", "rule", "eps")
w6 <- verdict(wide(S$s6, k6, fm))
tally("S6", w6, c("eps", "beta"))
show(w6, c(k6, "cov.naive", "cov.full", "cov.split", "cov_n.split", "report_rate.split", "med_width.split", "med_width.full_all", "win", "splitfail"))
for (e in c(0.3, 0.5, 0.7)) row_out(paste("S6 eps", e), w6[w6$n == 250 & w6$beta == 0 & w6$rule == "AIC" & w6$eps == e, ], fm)

## ---- S3 ---- (no full-model filter; naive = pick + estimate on all data)
k3 <- c("setting", "n_site", "beta", "K")
m3 <- c("naive", "split", "full", "fixed")
w3 <- verdict(wide(S$s3, k3, m3), comp = "naive")
tally("S3", w3)
show(w3, c(k3, "cov.naive", "cov.split", "cov_n.split", "cov.full", "cov.fixed", "med_width.split", "med_width.full", "bias.naive", "bias.split", "win"))
fr3 <- S$s3[S$s3$method == "split", c("setting", "n_site", "K", "beta", "fail_rate")]; cat("S3 split fail_rate:\n"); print(fr3, row.names = FALSE)
cat("S3 all-method fail_rate > 0:\n"); print(S$s3[S$s3$fail_rate > 0, c("setting", "n_site", "K", "beta", "method", "fail_rate")], row.names = FALSE)
row_out("S3 clearest", w3[w3$n_site == 100 & w3$beta == 0 & w3$K == 12, ], m3)

## ---- S4 ----
k4 <- c("setting", "n", "m", "truth")
m4 <- c("naive", "naive_bic", "full", "split", "fixed")
w4 <- verdict(wide(S$s4, k4, m4))
tally("S4", w4)
show(w4, c(k4, "cov.naive", "cov.naive_bic", "cov.full", "cov.split", "cov.fixed", "report_rate.naive", "med_width.full", "med_width.split", "win"))
row_out("S4 clearest", w4[w4$n == 250 & w4$m == 10 & w4$truth == "all02", ], m4)

## ---- S5 ----
k5 <- c("setting", "n", "slope", "K", "pt1", "pt2", "pt3")
m5 <- c("naive", "naive_bic", "full", "split", "fixed")
w5 <- verdict(wide(S$s5, k5, m5))
tally("S5", w5)
show(w5, c(k5, "cov.naive", "cov.full", "cov.split", "cov.fixed", "med_width.full", "med_width.split", "bias.full", "win"))
row_out("S5 clearest", w5[w5$n == 250 & w5$slope == 0.15 & w5$K == 3, ], m5)

## ---- S7 ---- (control; every replication scored)
k7 <- c("setting", "n", "beta", "K", "rule", "c_yz", "yz_w")
m7 <- c("naive", "full", "split")
w7 <- wide(S$s7, k7, m7)
w7$naive_low <- below(w7$cov.naive, w7$cov_mcse.naive); w7$split_low <- below(w7$cov.split, w7$cov_mcse.split); w7$full_ok <- ok(w7$cov.full, w7$cov_mcse.full)
cat(sprintf("\n== S7: %d settings; naive below %d; split below %d; full ok %d\n", nrow(w7), sum(w7$naive_low), sum(w7$split_low), sum(w7$full_ok)))
show(w7, c(k7, "cov.naive", "cov.split", "cov.full", "med_width.naive", "med_width.split", "med_width.full", "naive_low", "split_low", "full_ok"))
cat("S7 yz_kept:\n"); print(S$s7[S$s7$method != "full", c("setting", "n", "K", "rule", "method", "yz_kept")][1:16, ], row.names = FALSE)
row_out("S7 clearest", w7[w7$n == 500 & w7$beta == 0.5 & w7$K == 3 & w7$rule == "AIC", ], m7)

## ---- S8 ----
k8 <- c("setting", "n", "beta", "K", "rule", "yz_w")
w8 <- wide(S$s8, k8, m7)
for (m in m7) w8[[paste0("ok.", m)]] <- ok(w8[[paste0("cov.", m)]], w8[[paste0("cov_mcse.", m)]])
for (y in c(0, 0.4)) { x <- w8[w8$yz_w == y, ]
  cat(sprintf("\n== S8 yz_w=%.1f: %d settings; ok naive %d split %d full %d; range naive %.1f-%.1f split %.1f-%.1f full %.1f-%.1f; max |bias| naive %.3f\n",
    y, nrow(x), sum(x$ok.naive), sum(x$ok.split), sum(x$ok.full), 100 * min(x$cov.naive), 100 * max(x$cov.naive),
    100 * min(x$cov.split), 100 * max(x$cov.split), 100 * min(x$cov.full), 100 * max(x$cov.full), max(abs(x$bias.naive)))) }
show(w8, c(k8, "cov.naive", "cov.split", "cov.full", "med_width.naive", "med_width.split", "med_width.full", "bias.naive"))
row_out("S8 yz0", w8[w8$n == 250 & w8$beta == 0.5 & w8$K == 6 & w8$rule == "AIC" & w8$yz_w == 0, ], m7)
row_out("S8 yz0.4", w8[w8$n == 250 & w8$beta == 0.5 & w8$K == 6 & w8$rule == "AIC" & w8$yz_w == 0.4, ], m7)

## ---- errors and reps ----
cat("\nreps per scenario / total n_error:\n")
for (s in names(S)) cat(s, unique(S[[s]]$n_rep), sum(S[[s]]$n_error), "\n")

## ---- extra numbers used in the report ----
cat("\nS2 wins by truth (all beta / beta<=0.1) and split clearly below:\n")
for (tr in c("current", "neither")) { x <- w2[w2$truth == tr, ]; y <- x[x$beta <= 0.1, ]
  cat(tr, sum(x$win), "/", nrow(x), " beta<=0.1:", sum(y$win), "/", nrow(y), " split below:", sum(x$splitfail),
      " BIC split cov_n range:", range(x$cov_n.split[x$rule == "BIC"]), "\n") }
cat("S2 cells with split cov_n < 50:", sum(w2$cov_n.split < 50), "of", nrow(w2), "\n")
cat("S1 report rate at beta=0, split range:", range(w1$report_rate.split[w1$beta == 0]), " naive:", range(w1$report_rate.naive[w1$beta == 0]), "\n")
cat("S1 split width / full_all width, all settings:", range(round(w1$med_width.split / w1$med_width.full_all, 2)), "\n")
cat("S6 by eps: wins, split below, median width ratio split/full_all:\n")
for (e in c(0.3, 0.5, 0.7)) { x <- w6[w6$eps == e, ]
  cat(e, sum(x$win), sum(x$splitfail), round(median(x$med_width.split / x$med_width.full_all), 2), "\n") }
cat("S3 naive coverage range by K:\n"); for (k in c(3, 6, 12)) cat(k, range(100 * w3$cov.naive[w3$K == k]), "\n")
cat("S3 split / fixed width ratio:", range(round(w3$med_width.split / w3$med_width.fixed, 2)), "\n")
cat("S4 split / full width ratio:", range(round(w4$med_width.split / w4$med_width.full, 2)), " naive range", range(100 * w4$cov.naive), " full range", range(100 * w4$cov.full), "\n")
cat("S5 split / full width ratio:", range(round(w5$med_width.split / w5$med_width.full, 2)), "\n")
cat("S7 coverage ranges naive/split/full:", range(100 * w7$cov.naive), "/", range(100 * w7$cov.split), "/", range(100 * w7$cov.full), "\n")
cat("S7 split below naive in", sum(w7$cov.split < w7$cov.naive), "of", nrow(w7), "\n")
row_out("S7 BIC", w7[w7$setting == 13024, ], m7)
row_out("S8 yz0.4 worst naive", w8[w8$setting == 14045, ], m7)
cat("\nmax fail_rate per scenario and method:\n")
for (s in names(S)) { a <- aggregate(fail_rate ~ method, S[[s]], max); cat(s, paste(a$method, a$fail_rate, collapse = "  "), "\n") }
row_out("S8 table cell", w8[w8$setting == 14041, ], m7)
cat("S1 settings where all three fine at beta=0.5, n>=250:", sum(w1$allok & w1$beta == 0.5 & w1$n >= 250), "of", sum(w1$beta == 0.5 & w1$n >= 250), "\n")
cat("S1 naive max cov:", 100 * max(w1$cov.naive), "  S1 split min cov:", 100 * min(w1$cov.split), "\n")

## ---- checks added after review ----
cat("\nS1 naive above 95%: clearly (cov-2se>.95):", sum(w1$cov.naive - 2 * w1$cov_mcse.naive > 0.95),
    " point estimate (>0.95):", sum(w1$cov.naive > 0.95), "\n")
cat("S1 wins with split cov_n < 50:", sum(w1$win & w1$cov_n.split < 50), "of", sum(w1$win), "\n")
cat("S2 wins with split cov_n < 50:", sum(w2$win & w2$cov_n.split < 50), "of", sum(w2$win),
    "; min split cov_n among wins:", min(w2$cov_n.split[w2$win]), "\n")
cat("S2 full_all clearly below 95:", sum(below(w2$cov.full_all, w2$cov_mcse.full_all)), "of", nrow(w2),
    "; lowest:", 100 * min(w2$cov.full_all), "\n")
w3b <- verdict(wide(S$s3, k3, m3), comp = c("naive", "full"))
cat("S3 split beats naive:", sum(w3$win), "; beats naive and full:", sum(w3b$win), "; full range:", range(100 * w3$cov.full),
    "; fixed range:", range(100 * w3$cov.fixed), "; full ok:", sum(ok(w3$cov.full, w3$cov_mcse.full)), "; fixed ok:", sum(ok(w3$cov.fixed, w3$cov_mcse.fixed)), "\n")
print(w3b[w3b$win, c(k3, "cov.naive", "cov.full", "cov.split")], row.names = FALSE)
cat("S3 split cov at n_site 50:", sprintf("%.1f", 100 * w3$cov.split[w3$n_site == 50]), "\n")
w8v <- verdict(w8)
cat("S8 split beats naive and full:", sum(w8v$win), "of", nrow(w8v), "\n")
print(w8v[w8v$win, c(k8, "cov.naive", "cov_mcse.naive", "cov.full", "cov_mcse.full", "cov.split", "cov_mcse.split")], row.names = FALSE)
cat("S4 naive_bic below naive (AIC) in", sum(w4$cov.naive_bic < w4$cov.naive), "of", nrow(w4), "\n")
cat("S5 naive_bic below naive (AIC) in", sum(w5$cov.naive_bic < w5$cov.naive), "of", nrow(w5), "\n")

## ---- S9: fifty sites (no filter; methods naive, split, full, mh) ----
# full = homogeneous (XY, XZ, YZ) model on all data, no selection; identical in
# the keep_xy FALSE / TRUE twins (same seed). naive / split: XY may drop when
# keep_xy = FALSE (cov = among reported intervals).
s9 <- rd("summary_s9_1000.csv")
cat("\nS9 reps:", unique(s9$n_rep), " errors:", sum(s9$n_error), " settings:", length(unique(s9$setting)), "\n")
k9 <- c("setting", "n", "beta", "rule", "truth", "keep_xy")
w9 <- verdict(wide(s9, k9, c("naive", "full", "split", "mh")))
w9$full_low <- below(w9$cov.full, w9$cov_mcse.full); w9$split_ok <- ok(w9$cov.split, w9$cov_mcse.split)
w9$split_beats_full <- w9$split_ok & w9$full_low
tally("S9", w9, c("keep_xy", "n"))
cat("S9 split beats full (any naive):\n"); print(aggregate(cbind(cells = 1, sbf = w9$split_beats_full, full_low = w9$full_low, split_low = w9$splitfail) ~ keep_xy + n, data = w9, FUN = sum), row.names = FALSE)
cat("S9 full fail_rate by n (max):\n"); print(aggregate(fail_rate ~ n, s9[s9$method == "full", ], max), row.names = FALSE)
cat("S9 split fail_rate by n (max):\n"); print(aggregate(fail_rate ~ n, s9[s9$method == "split", ], max), row.names = FALSE)
cat("S9 min cov_n by method and n:\n"); print(aggregate(cov_n ~ method + n, s9, min), row.names = FALSE)
f9 <- w9[w9$keep_xy == FALSE, ]
cat("S9 full by n (32 cells each, twins identical): mean cov, range, n clearly low, mean bias, range bias\n")
for (nn in sort(unique(f9$n))) { x <- f9[f9$n == nn, ]
  cat(nn, sprintf("%.1f", 100 * mean(x$cov.full)), sprintf("%.1f-%.1f", 100 * min(x$cov.full), 100 * max(x$cov.full)), sum(x$full_low),
      sprintf("%.3f", mean(x$bias.full)), sprintf("%.3f..%.3f", min(x$bias.full), max(x$bias.full)), "\n") }
# Earlier run: run_manysites.R, K = 50 rows (R = 150)
ms <- rd("summary_manysites_1000.csv"); ms <- ms[ms$K == 50 & ms$method == "full" & ms$keep_xy == FALSE, ]
cat("Earlier many-sites (R =", unique(ms$R), ") full by n: mean cov, range, mean bias\n")
for (nn in sort(unique(ms$n))) { x <- ms[ms$n == nn, ]
  cat(nn, sprintf("%.1f", 100 * mean(x$cov)), sprintf("%.1f-%.1f", 100 * min(x$cov), 100 * max(x$cov)), sprintf("%.3f", mean(x$bias)), "\n") }
cat("S9 full at n=250 by beta: mean cov, mean bias\n"); print(aggregate(cbind(cov = 100 * cov.full, bias = bias.full) ~ beta, f9[f9$n == 250, ], mean), row.names = FALSE)
cat("Earlier full at n=250 by beta:\n"); print(aggregate(cbind(cov = 100 * cov, bias = bias) ~ beta, ms[ms$n == 250, ], mean), row.names = FALSE)
cat("S9 naive and split by keep_xy at n=250: ok counts\n")
for (kx in c(FALSE, TRUE)) { x <- w9[w9$keep_xy == kx & w9$n == 250, ]
  cat("keep_xy", kx, ": naive ok", sum(ok(x$cov.naive, x$cov_mcse.naive)), " split ok", sum(x$split_ok), " full ok", sum(ok(x$cov.full, x$cov_mcse.full)), " of", nrow(x),
      "; split width / full median", round(median(x$med_width.split / x$med_width.full), 2), "\n") }
cat("S9 split beats full (split ok, full clearly low):", sum(w9$split_beats_full), "of 384; keep_xy FALSE", sum(w9$split_beats_full[!w9$keep_xy]), " TRUE", sum(w9$split_beats_full[w9$keep_xy]), "\n")
cat("S9 wins: keep_xy FALSE", sum(w9$win[!w9$keep_xy]), " TRUE", sum(w9$win[w9$keep_xy]), "; wins with split cov_n < 50:", sum(w9$win & w9$cov_n.split < 50), "\n")
cat("S9 full clearly low:", sum(w9$full_low[!w9$keep_xy]), "of 192 unique cells\n")
cat("S9 mh ok:", sum(ok(w9$cov.mh, w9$cov_mcse.mh)[!w9$keep_xy]), "of 192; mh range", range(100 * w9$cov.mh), "\n")
cat("S9 naive ok by keep_xy (all n): FALSE", sum(ok(w9$cov.naive, w9$cov_mcse.naive)[!w9$keep_xy]), " TRUE", sum(ok(w9$cov.naive, w9$cov_mcse.naive)[w9$keep_xy]), "of 192\n")
cat("S9 wins, largest split N first:\n")
x <- w9[w9$win, ]; x <- x[order(-x$cov_n.split), ]
print(head(x[, c(k9, "cov.naive", "cov.full", "cov.split", "cov_n.split", "cov_n.naive")], 15), row.names = FALSE)
cat("S9 split width / full width, wins: range", range(round(x$med_width.split / x$med_width.full, 2)), "\n")
row_out("S9 table cell", w9[w9$setting == 15153, ], c("naive", "full", "split", "mh"))
row_out("S9 keep_xy TRUE example", w9[w9$setting == 15304, ], c("naive", "full", "split", "mh"))
cat("S9 split clearly low:", sum(w9$splitfail), "of 384; keep_xy FALSE", sum(w9$splitfail[!w9$keep_xy]), " TRUE", sum(w9$splitfail[w9$keep_xy]), "\n")
cat("S9 split width / full width, all cells, by n (median):\n"); print(aggregate(r ~ n, data.frame(n = w9$n, r = w9$med_width.split / w9$med_width.full), median), row.names = FALSE)

## ---- table: cov_all for the clearest cell of each scenario ----
cell <- function(tag, w, set, ms) { x <- w[w$setting == set, ]
  cat(sprintf("%s (%d): %s\n", tag, set, paste(sapply(ms, function(m) sprintf("%s cov_all %.1f",
      m, 100 * x[[paste0("cov_all.", m)]])), collapse = "; "))) }
cat("\n")
cell("S1", w1, 7003, c("naive", "full", "split")); cell("S2", w2, 8077, c("naive", "full", "split"))
cell("S3", w3, 9018, c("naive", "full", "split")); cell("S4", w4, 10005, c("naive", "full", "split"))
cell("S5", w5, 11002, c("naive", "full", "split")); cell("S6", w6, 12063, c("naive", "full", "split"))
cell("S7", w7, 13024, c("naive", "full", "split")); cell("S8", w8, 14041, c("naive", "full", "split"))
cell("S9", w9, 15153, c("naive", "full", "split"))

## ---- S9 honesty checks ----
x <- w9[w9$win, ]
cat("S9 wins with split report rate < 0.5:", sum(x$report_rate.split < 0.5), "of", nrow(x),
    "; split cov_all >= full cov_all:", sum(x$cov_all.split >= x$cov_all.full), "of", nrow(x), "\n")
y <- w9[w9$keep_xy, ]
cat("S9 XY kept: split report rate min", min(y$report_rate.split), "; split beats full", sum(y$split_beats_full),
    "of 192; of those naive also consistent", sum(y$split_beats_full & ok(y$cov.naive, y$cov_mcse.naive)), "\n")
row_out("S9 keep_xy TRUE example", w9[w9$setting == 15304, ], c("naive", "full", "split", "mh"))
cat("S9 XY kept, naive consistent:", sum(ok(y$cov.naive, y$cov_mcse.naive)), "of 192; naive beats full (naive ok, full low):",
    sum(ok(y$cov.naive, y$cov_mcse.naive) & y$full_low), "\n")
