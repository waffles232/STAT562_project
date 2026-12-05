# Split wins — details

Companion to [SPLIT_WINS_REPORT.md](SPLIT_WINS_REPORT.md). Every number comes from `results/summary_s*_*.csv` through `Rscript results/split_wins_report_numbers.R`, run from the repo root.

Definitions. `cov` = coverage among reported, non-failed intervals. "Consistent with 95%" = cov + 2 MCSE ≥ 95%. "Clearly below" = cov + 2 MCSE < 95%. **Win** = split consistent, naive and full both clearly below.

Which "full" each count uses:
- S1, S2, S6: full = filtered full model (reports only when its Wald test rejects). Same selective claim as naive. `full_all` (unfiltered) is a reference only.
- S4: full = exposure picked on all data, full model on all data. Same selective claim.
- S5: full = cut picked on all data, full model on all data. Same selective claim.
- S3: full = common-β homogeneous model, no pick. No selective claim; a different target.
- S7, S8, S9: full = full model, no selection.

## Per scenario

**S1 · Significance filter (100 settings).** Split wins in 76 of 100, and in 39 of 40 with β ≤ 0.1. 8 of the 76 wins rest on fewer than 50 split intervals (as few as 23). Split width is 1.26–1.42 × `full_all`. At β = 0 split reports in 2.1–19.9% of replications. At β = 0.5, n ≥ 250, all three are fine in 10 of 12. Naive is clearly above 95% (more than 2 MCSE) in 10 settings, and above 95% by point estimate in 15 (up to 98.8%). Split is clearly low in 5 settings, all n ≥ 500 and β ≥ 0.1, four of them AIC (lowest 92.0%).

**S2 · Filter on many sparse sites (120 settings).** Split wins in 68: 35 of 60 under "neither", 33 of 60 under "current"; with β ≤ 0.1, 23 of 24 vs 21 of 24. 28 of the 68 wins rest on fewer than 50 split intervals (as few as 10); 29 of 120 cells have fewer than 50. Split is clearly low in 7 settings under "current" (as low as 88.0%) and 1 under "neither". This matches the brief's prediction, but the difference is small. At β = 0.5 all three are fine in 12 of 24. The unfiltered `full_all` undercovers clearly in 37 of 120 cells (lowest 90.1%): the sparse full model is itself off, so filtered full fails for two reasons.

**S3 · Strongest site (24 settings).** Split beats naive in 23 of 24 (the exception: K 3, n/site 50, naive 94.8 ± 1.0%). The unselected methods hold: full (common β) 93.5–95.8%, consistent with 95% in 22 of 24; fixed (site 1) 94.2–96.2%, consistent in 24 of 24. Split beats both naive and full only in 2 cells (K 6 n/site 50 β 0; K 12 n/site 100 β 0.5), where full is marginally low. Naive falls with K: 92.2–94.8% at K 3, 85.8–89.0% at K 6, 74.8–80.8% at K 12. Split width is 1.35–1.42 × fixed. At 50 per site split over-covers: 96.4–97.5% in all six K × β settings. There it also fails in 3.8–4.6% of replications (a zero cell in half B at the picked site); failures are counted, not dropped.

**S4 · Strongest exposure (12 settings).** Split wins in 10 of 12. Naive (AIC) 59.1–89.2%, full 65.7–89.8%. Naive with BIC is mostly worse than naive with AIC (lower in 10 of 12). In the other 2 cells (truth "one05": m 5 n 250; m 10 n 500) split is 93.8%, just below 95%. Split width 1.41–1.44 × full.

**S5 · Best cut-point (16 settings).** Split wins in 10 of 16: all 8 with slope 0.15, and slope 0.3 at n 120 (K 3 and 6). At slope 0.3, n ≥ 250, naive and split are fine in all 6; full is clearly low at K 6 (92.8–93.7%), so split only ties naive. Split width 1.41–1.51 × full. Caution: the three cuts have nearly equal true values (0.311 / 0.300 / 0.286 at slope 0.15), so a "wrong" pick costs little in truth; the loss is in the estimate.

**S6 · Split fraction (90 settings).** Split wins in 21 of 30 at each eps (0.3, 0.5, 0.7), including all 30 settings with β = 0. Median width over `full_all`: 1.16 at eps 0.3, 1.39 at 0.5, 1.83 at 0.7. Split is clearly low in 2 settings at eps 0.3, 2 at 0.5, none at 0.7. At the clearest setting (n 250, β 0, AIC) split is 92.3 ± 2.8 at eps 0.3, 93.5 ± 2.7 at 0.5 and 95.5 ± 2.1 at 0.7: a smaller selection half buys back width at a small cost in coverage.

**S7 · Control: threshold confounder (32 settings).** As expected. Naive is clearly low in 32 of 32 (66.2–92.1%), split in 31 of 32 (61.5–94.3%); full is consistent with 95% in 32 of 32 (94.0–96.9%). Split is even below naive in 5 of 32. Splitting does not repair a dropped confounder. Caution: one YZ weight cannot hold the selection rate for every rule and K, so c is set per (rule, K) from a pilot (see `run_s7.R`). At BIC K 6, c = 24 makes YZ strong at small n (weight 2.19 at n 120), yet YZ is kept in only 14.8–22.8% (naive) and 4.8–7.2% (split) of replications there. In those cells full and split fail fits in up to 6.0% and 8.7%.

**S8 · Larger model space (48 settings).** Under the brief's truth (YZ 0) selection cannot bias β: the XY odds ratio is collapsible over all 32 candidate models (pilot, `run_s8.R`). All three are fine: consistent with 95% in 23 (naive), 22 (split) and 24 (full) of 24. In the added YZ 0.4 arm, naive is consistent in only 11 of 24 (lowest 90.3%), split in 21, full in 22. Split wins in 2 of 48, both marginal (YZ 0.4, β 0, K 3, AIC): n 120 naive 92.4, full 93.2, split 94.7; n 250 naive 93.1, full 93.4, split 94.4. Split's coverage gain over naive comes from width, not repair: in the worst naive cell (BIC K 6 n 500 β 0) split's bias is 0.108 vs naive 0.105.

**S9 · Fifty sites (384 settings, 1,000 reps; 0 errored replications; 323.6 min).** No filter. Methods: naive (select and fit on all data), split, full (homogeneous model on all data, no selection) and mh (Mantel-Haenszel). Each setting has keep_xy twins: XY kept (TRUE) or free to drop (FALSE); full and mh are identical in the twins, so they are counted over 192 unique cells.
- The full model's failure holds up. Mean full coverage by n (32 cells each), now vs the earlier 150-rep run: n 60 94.1 vs 93.8; n 120 90.1 vs 90.2; n 250 91.7 vs 92.5; n 500 92.9 vs 93.3; n 1000 94.1 vs 93.6. Mean bias at n 250: +0.090 now vs +0.089 before. Full is clearly low in 102 of 192 cells: 9 of 32 at n 60, 32 of 32 at n 120, 29 at n 250, 23 at n 500, 9 at n 1000. At n 250 bias grows with β (mean +0.001, +0.075, +0.117, +0.167 at β 0, 0.3, 0.5, 0.7) and coverage falls (92.6, 92.9, 91.3, 90.1%).
- Split beats full (split consistent, full clearly low) in 195 of 384 settings: 99 with XY free to drop, 96 with XY kept. Split beats naive and full together in 55: 50 with XY free to drop, 5 with XY kept, because with XY kept naive is mostly fine (consistent in 175 of 192, vs 83 of 192 when XY may drop). 6 of the 55 wins rest on fewer than 50 split intervals. Split is clearly low in 15 of 384 (5 XY free, 10 XY kept).
- Width: split is narrower than full at small n (median ratio 0.67 at n 30, 0.71 at n 60, 0.94 at n 120) and wider at large n (1.14 at n 250, 1.26 at n 500, 1.33 at n 1000). On sparse 50-site tables half B often fits a smaller model, as the brief predicted.
- Clearest cell ("neither", β 0.3, n 120, AIC, XY free): naive 82.3 ± 4.5, full 90.6 ± 1.8, split 94.9 ± 3.0 (216 intervals), mh 95.6 ± 1.3. A cell with XY kept ("no_yz", β 0.5, n 250, AIC): naive 93.1 ± 1.6, full 89.0 ± 2.0, split 93.7 ± 1.5, mh 93.3 ± 1.6.
- Split's 55 wins over both are almost all conditional: in 49 of 55 split reports in under 50% of replications, and split's `cov_all` is at least full's in only 28 of 55. In the clearest cell split reports in 21.6% of replications; `cov_all` is 20.5% for split, 24.2% for naive, 90.6% for full.
- With XY kept, split always reports (report rate 1). There split beats full in 96 of 192 cells, and in 91 of those naive is also consistent with 95%: split matches naive. Naive alone beats full in 91 of 192. Example ("no_yz", β 0.5, n 250, AIC): split 93.7 ± 1.5, naive 93.1 ± 1.6 (just below the 2-MCSE band), full 89.0 ± 2.0.
- The Mantel-Haenszel interval fixes the sparse-site failure without halving the data.
- The Mantel-Haenszel interval is consistent with 95% in 189 of 192 cells (93.1–100%): on many sparse sites it is the reference that works, with no splitting.
- Caution: at n 30 full fails to fit in up to 65.4% of replications (split up to 11.0%); coverage there is among the fits that exist, so it is not comparable with larger n.

## Both scores at the clearest cell

`cov_all` (every replication; a non-report is the claim β = 0), naive / full / split: S1 94.5 / 94.8 / 99.2; S2 95.7 / 94.1 / 99.3; S3 75.8 / 95.0 / 95.3; S4 69.9 / 73.9 / 95.2; S5 52.7 / 88.6 / 95.0; S6 94.1 / 94.8 / 99.2; S7 78.6 / 94.8 / 81.6; S8 91.3 / 94.0 / 94.5; S9 24.2 / 90.6 / 20.5. In these filter cells (S1, S2, S6, all β 0) every method has `cov_all` near or above 95%, because a non-report is a correct claim there; split's high `cov_all` comes from reporting rarely. A filtered win is a claim about the reported intervals only.

## Cautions in full

- S9 moved from second to last in the queue: it took 323.6 min, more than all others together.
- S2, S8, S9 use 1,000 reps for time; the others 2,000. All nine runs had 0 errored replications.
- The win rule applies a 2-MCSE band per cell with no multiplicity correction, so a few wins and fails are expected by chance.
- Filter scenarios report few intervals in many cells (S1 as few as 23, S2 as few as 10); MCSE can exceed 5 points per side there.
- S2: the unfiltered `full_all` undercovers clearly in 37 of 120 cells (lowest 90.1%).
- S9: at n 30 full fails to fit in up to 65.4% of replications.

## Deviations and additions in full

- Branch `reuben/split-wins` is based on `reuben/weak-confounder`, not `reuben/many-sites`, because `run_xyz.R` and `run_weakconf.R` live there.
- Added reference methods: `full_all` (unfiltered full model; S1, S2, S6), `fixed` (no pick: site 1, exposure 1, middle cut; S3–S5), `naive_bic` (S4, S5).
- S3 "full" is the common-β model, the brief's no-selection reference.
- S8: added the YZ 0.4 arm, because the brief's truth cannot bias β.
- S7: c set per (rule, K) from a pilot recorded in `run_s7.R`.
- Queue order 1, 2, 6, 7, 3, 4, 5, 8, 9 (S9 last).
- `eMLEloglin` 1.0.1 installed from the CRAN archive.
