summ   <- read.csv("results/case_study_summary.csv", stringsAsFactors = FALSE)
splits <- read.csv("results/case_study_splits.csv",  stringsAsFactors = FALSE)
B_splits <- max(summ$B, na.rm = TRUE)

# --- Figure 1: 8-Center Model Selection Breakdown ---
ec_splits <- splits[splits$dataset == "eight_center", ]
ec_splits$group <- paste(
  ec_splits$rule,
  ifelse(ec_splits$method == "split_kept", "XY kept", "XY may drop"),
  sep = " | "
)
grp_order <- c("AIC | XY kept", "AIC | XY may drop", "BIC | XY kept", "BIC | XY may drop")
ec_splits$group <- factor(ec_splits$group, levels = grp_order)

mod_tab <- as.data.frame.matrix(table(ec_splits$group, ec_splits$model))
mod_pct <- round(100 * mod_tab / rowSums(mod_tab), 1)
ord <- names(sort(colSums(mod_tab), decreasing = TRUE))

pdf("fig_8center_models.pdf", width = 9.2, height = 3.5)
layout(matrix(1:2, nrow = 1), widths = c(1.1, 1.9))
par(mar = c(5.4, 4.2, 2.6, 0.8), cex = 0.88)

for (m_type in c("XY kept", "XY may drop")) {
  rows <- paste(c("AIC", "BIC"), m_type, sep = " | ")
  mat  <- as.matrix(mod_pct[rows, ord, drop = FALSE])
  mat  <- mat[, colSums(mat) > 0, drop = FALSE]

  bp <- barplot(
    mat, beside = TRUE, col = c("#2b6cb0", "#dd6b20"), border = NA,
    ylim = c(0, 112), ylab = "Percentage of splits (%)",
    main = paste0("8-Center: Split (", m_type, ")"),
    las = 2, cex.names = 0.85, space = c(0.15, 0.8)
  )
  labs <- ifelse(mat > 0, sprintf("%.1f%%", mat), "")
  text(bp, mat + 3.5, labels = labs, cex = 0.72)
  legend("topright", legend = c("AIC", "BIC"), fill = c("#2b6cb0", "#dd6b20"),
         bty = "n", cex = 0.85)
}
dev.off()

# --- Figure 2: 8-Center Split-to-Split Beta Distributions ---
ec_combos <- list(
  list(rule = "AIC", sm = "split_kept", nm = "naive_kept", title = "8-Center | AIC | XY kept"),
  list(rule = "AIC", sm = "split_drop", nm = "naive_drop", title = "8-Center | AIC | XY may drop"),
  list(rule = "BIC", sm = "split_kept", nm = "naive_kept", title = "8-Center | BIC | XY kept"),
  list(rule = "BIC", sm = "split_drop", nm = "naive_drop", title = "8-Center | BIC | XY may drop")
)

pdf("fig_8center_beta.pdf", width = 8.5, height = 5.2)
par(mfrow = c(2, 2), mar = c(4.2, 4.2, 2.6, 1.0), cex = 0.88)
for (cb in ec_combos) {
  sub_sp <- splits[splits$dataset == "eight_center" & splits$rule == cb$rule &
                   splits$method == cb$sm & splits$kept &
                   splits$status %in% c("exists", "boundary_estimable"), ]
  sub_sm <- summ[summ$dataset == "eight_center" & summ$rule == cb$rule, ]

  full_est  <- sub_sm$est[sub_sm$method == "full"]
  mh_est    <- sub_sm$est[sub_sm$method == "mh"]
  naive_est <- sub_sm$est[sub_sm$method == cb$nm]

  xr  <- range(c(sub_sp$est, full_est, mh_est, naive_est), na.rm = TRUE)
  pad <- diff(xr) * 0.08

  hist(sub_sp$est, breaks = 20, col = "#cbd5e0", border = "white",
       xlim = c(xr[1] - pad, xr[2] + pad),
       xlab = expression(hat(beta)[XY] ~ "(inference half)"),
       main = sprintf("%s (%d/%d)", cb$title, nrow(sub_sp), B_splits),
       cex.main = 0.92,
       las = 1)

  abline(v = full_est, col = "#2b6cb0", lwd = 2.0)
  abline(v = mh_est,   col = "#805ad5", lwd = 1.8, lty = 4)
  if (!is.na(naive_est)) abline(v = naive_est, col = "#c53030", lwd = 2.0, lty = 2)
  abline(v = median(sub_sp$est), col = "#2f855a", lwd = 2.0, lty = 3)

  leg_lab <- if (!is.na(naive_est)) c("Full", "MH", "Naive", "Split median") else c("Full", "MH", "Split median")
  leg_col <- if (!is.na(naive_est)) c("#2b6cb0", "#805ad5", "#c53030", "#2f855a") else c("#2b6cb0", "#805ad5", "#2f855a")
  leg_lty <- if (!is.na(naive_est)) c(1, 4, 2, 3) else c(1, 4, 3)
  legend("topleft", legend = leg_lab, col = leg_col, lty = leg_lty, lwd = 1.8, bty = "n", cex = 0.80)
}
dev.off()

cat("Exported fig_8center_models.pdf and fig_8center_beta.pdf\n")