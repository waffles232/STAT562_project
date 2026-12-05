# Split wins — results (Dec 5, 2026)

Score: `cov`, coverage among reported intervals, % ± 2 MCSE; median width in brackets. **Wins** = split is within 2 MCSE of 95% or above, and naive and full are both more than 2 MCSE below. In S1, S2, S4, S5, S6 "full" makes the same selective claim as naive (filtered, or picked on all data). In S3 it makes none. Detail and every per-cell count: [SPLIT_WINS_DETAILS.md](SPLIT_WINS_DETAILS.md).

| Scen. | Reps | Clearest setting | naive | full | split | Report n / f / s |
|---|---|---|---|---|---|---|
| 1 Significance filter | 2,000 | β 0, K 3, n 250, AIC | 67.7 ± 5.1 (1.03) | 0.0 ± 0.0 (1.04) | 95.1 ± 2.4 (1.43) | 16.9 / 5.2 / 16.4% |
| 2 Filter, sparse sites | 1,000 | "neither", β 0, K 50, n 500, AIC | 72.8 ± 7.1 (0.72) | 0.0 ± 0.0 (0.80) | 95.2 ± 3.5 (1.01) | 15.8 / 5.9 / 14.7% |
| 3 Strongest site | 2,000 | β 0, K 12, n/site 100 | 75.8 ± 1.9 (1.91) | 95.0 ± 1.0 (0.47)* | 95.4 ± 0.9 (2.66) | all 100% |
| 4 Strongest exposure | 2,000 | all β 0.2, m 10, n 250 | 74.4 ± 2.0 (1.04) | 73.9 ± 2.0 (1.05) | 95.2 ± 1.0 (1.48) | 94.0 / 100 / 100% |
| 5 Best cut-point | 2,000 | slope 0.15, K 3, n 250 | 87.5 ± 1.9 (1.12) | 88.6 ± 1.4 (1.12) | 95.0 ± 1.0 (1.60) | 60.2 / 100 / 100% |
| 6 Split fraction | 2,000 | β 0, n 250, AIC, eps 0.7 | 67.2 ± 4.9 (1.03) | 0.0 ± 0.0 (1.05) | 95.5 ± 2.1 (1.90) | 18.0 / 5.2 / 18.9% |
| 7 Control | 2,000 | β 0.5, K 3, n 1000, BIC | 78.6 ± 1.8 (0.61) | 94.8 ± 1.0 (0.64) | 81.6 ± 1.7 (0.82) | all 100% |
| 8 Larger model space | 1,000 | YZ 0.4, β 0.5, K 3, n 250, BIC | 91.3 ± 1.8 (1.04) | 94.0 ± 1.5 (1.09) | 94.5 ± 1.4 (1.48) | all 100% |
| 9 Fifty sites | 1,000 | still running | — | — | — | — |

\* S3 "full" is the common-β model: no pick, no selective claim. In filter scenarios, filtered full is 0% at β = 0 by construction; the unfiltered `full_all` is 94.8 ± 1.0 (S1), 94.1 ± 1.5 (S2), 94.8 ± 1.0 (S6).

## Verdict per scenario

1. Split wins in 76 of 100 (39 of 40 with β ≤ 0.1); 8 wins rest on fewer than 50 split intervals; it costs 1.26–1.42 × width.
2. Split wins in 35 of 60 under "neither", 33 of 60 under "current"; 28 of 68 wins rest on fewer than 50 intervals (as few as 10).
3. Split beats naive in 23 of 24, but beats both only in 2: the unselected full holds in 22 of 24.
4. Split wins in 10 of 12; in the other 2 it is 93.8%.
5. Split wins in 10 of 16, all slope 0.15 plus slope 0.3 at n 120; elsewhere it ties naive.
6. Split wins in 21 of 30 at each eps; width 1.16 / 1.39 / 1.83 × `full_all` at eps 0.3 / 0.5 / 0.7.
7. Control, as expected: naive is low in 32 of 32, split in 31 of 32, full holds in 32 of 32.
8. The brief's truth cannot bias β, so all three are fine; with the added YZ 0.4 split wins only 2 of 48, marginally.
9. Still running; no numbers.

## Cautions

- S9 is still running. It moved from second to last in the queue: it needs about six hours, more than all others together.
- S2, S8, S9 use 1,000 reps for time; the others 2,000. All eight finished runs had 0 errored replications.
- Filter cells with few reported intervals have wide MCSE (S1 as few as 23, S2 as few as 10).
- In S2 the unfiltered `full_all` itself undercovers in 37 of 120 cells (lowest 90.1%).
- 2-MCSE bands per cell, no multiplicity correction: some wins and fails are chance.
- S3: at 50 per site split fails in 3.8–4.6% (zero cell in half B) and over-covers.
- S5: the three cuts have nearly equal true values.
- S7: c per (rule, K); at BIC K 6 the YZ term is not weak at small n.

## Deviations and additions to the brief

- Branch based on `reuben/weak-confounder` (holds `run_xyz.R`, `run_weakconf.R`), not `reuben/many-sites`.
- Added references: `full_all`, `fixed`, `naive_bic`.
- S8: added a YZ 0.4 arm. S7: c set per rule and K from a pilot.
- Queue order 1, 2, 6, 7, 3, 4, 5, 8, 9.
- `eMLEloglin` 1.0.1 from the CRAN archive.

## Reproduce

```
Rscript run_s1.R 2000;  Rscript run_s2.R 1000;  Rscript run_s6.R 2000
Rscript run_s7.R 2000;  Rscript run_s3.R 2000;  Rscript run_s4.R 2000
Rscript run_s5.R 2000;  Rscript run_s8.R 1000;  Rscript run_s9.R 1000
bash run_split_wins_all.sh                 # all nine, in queue order
Rscript results/split_wins_report_numbers.R   # every number in both files
```
