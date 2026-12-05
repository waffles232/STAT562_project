# Split wins — results (Dec 5, 2026)

Cells: `cov` ± 2 MCSE / `cov_all` in % (median width). `cov` scores reported intervals; `cov_all` scores all, a non-report as β = 0. **Wins**: split's `cov` within 2 MCSE of 95% or above, naive and full clearly below. Detail: [SPLIT_WINS_DETAILS.md](SPLIT_WINS_DETAILS.md).

| Scen. | Reps | Clearest setting | naive | full | split | Report n/f/s % |
|---|---|---|---|---|---|---|
| 1 Filter | 2,000 | β 0, K 3, n 250, AIC | 67.7±5.1/94.5 (1.03) | 0.0±0.0/94.8 (1.04) | 95.1±2.4/99.2 (1.43) | 17/5/16 |
| 2 Filter, 50 sites | 1,000 | "neither", β 0, K 50, n 500, AIC | 72.8±7.1/95.7 (0.72) | 0.0±0.0/94.1 (0.80) | 95.2±3.5/99.3 (1.01) | 16/6/15 |
| 3 Strongest site | 2,000 | β 0, K 12, n/site 100 | 75.8±1.9/75.8 (1.91) | 95.0±1.0/95.0 (0.47)* | 95.4±0.9/95.3 (2.66) | all 100 |
| 4 Strongest exposure | 2,000 | all β 0.2, m 10, n 250 | 74.4±2.0/69.9 (1.04) | 73.9±2.0/73.9 (1.05) | 95.2±1.0/95.2 (1.48) | 94/100/100 |
| 5 Best cut | 2,000 | slope 0.15, K 3, n 250 | 87.5±1.9/52.7 (1.12) | 88.6±1.4/88.6 (1.12) | 95.0±1.0/95.0 (1.60) | 60/100/100 |
| 6 Split fraction | 2,000 | β 0, n 250, AIC, eps 0.7 | 67.2±4.9/94.1 (1.03) | 0.0±0.0/94.8 (1.05) | 95.5±2.1/99.2 (1.90) | 18/5/19 |
| 7 Control | 2,000 | β 0.5, K 3, n 1000, BIC | 78.6±1.8/78.6 (0.61) | 94.8±1.0/94.8 (0.64) | 81.6±1.7/81.6 (0.82) | all 100 |
| 8 Model space | 1,000 | YZ 0.4, β 0.5, K 3, n 250, BIC | 91.3±1.8/91.3 (1.04) | 94.0±1.5/94.0 (1.09) | 94.5±1.4/94.5 (1.48) | all 100 |
| 9 Fifty sites | 1,000 | "neither", β 0.3, n 120, AIC, XY may drop | 82.3±4.5/24.2 (1.47) | 90.6±1.8/90.6 (2.21) | 94.9±3.0/20.5 (2.10) | 29/100/22 |

Full makes naive's selective claim in S1, S2, S6 (filtered; 0% at β 0 by construction), S4, S5. \* No selection in S3, S7–S9.

## Verdict per scenario

1. Split wins in 76 of 100 (39 of 40 with β ≤ 0.1), a conditional claim: at β 0 it reports in 2–20%.
2. Split wins in 35 of 60 ("neither") and 33 of 60 ("current"), conditional; 28 of 68 wins rest on under 50 intervals.
3. Split beats naive in 23 of 24, both only in 2; the unselected full holds in 22.
4. Split wins in 10 of 12 (93.8% in the other 2), at 1.41–1.44 × full's width.
5. Split wins in 10 of 16 (slope 0.15, and slope 0.3 at n 120); elsewhere it ties naive.
6. Split wins in 21 of 30 at each eps, conditional; width 1.16 / 1.39 / 1.83 × unfiltered full at eps 0.3 / 0.5 / 0.7.
7. Control, as expected: naive low in 32 of 32, split in 31, full holds in 32.
8. The brief's truth cannot bias β, so all three are fine; with added YZ 0.4, split wins 2 of 48, marginally.
9. Full's sparse-site failure holds up (n 250: 91.7%, bias +0.090; low in 102 of 192 cells). Split's 55 wins are conditional (49 report under 50%). With XY kept, split matches naive and beats full. Mantel-Haenszel holds in 189 of 192 without halving the data.

## Cautions

- Few intervals in some filter cells (as few as 10); no multiplicity correction.
- S2: unfiltered full undercovers in 37 of 120 cells. S9, n 30: full fails to fit in up to 65.4%.
- S2, S8, S9 ran 1,000 reps; S9 ran last. All nine: 0 errored replications.

## Deviations from the brief

Branch from `reuben/weak-confounder`. Added `full_all`, `fixed`, `naive_bic`, the S8 YZ 0.4 arm, S7 c per rule and K. Queue order 1, 2, 6, 7, 3, 4, 5, 8, 9. `eMLEloglin` 1.0.1 from the CRAN archive.

## Reproduce

```
Rscript run_s1.R 2000;  Rscript run_s2.R 1000;  Rscript run_s6.R 2000
Rscript run_s7.R 2000;  Rscript run_s3.R 2000;  Rscript run_s4.R 2000
Rscript run_s5.R 2000;  Rscript run_s8.R 1000;  Rscript run_s9.R 1000
bash run_split_wins_all.sh                    # all nine, in queue order
Rscript results/split_wins_report_numbers.R   # every number in both files
```
