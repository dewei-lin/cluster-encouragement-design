# A Cluster-Based Encouragement Design for Network A/B Testing with Noncompliance and Peer Influence

Code and simulation output for the final report of STAT 6250 (December 2026), Dewei Lin.

In an A/B test of a social feature, the platform can offer the feature but cannot impose the feature: users decide whether to adopt, one user's uptake changes the outcomes of the user's friends, and friends draw each other to adopt. The report proposes an encouragement randomized over clusters of the network, with a placebo prompt in control clusters, analyzed by the Wald estimator over the informative users of Liu, Zhou, Li and Hu (2024). A simulation compares the design with encouragements randomized over users, analyzed by the Wald estimator or by the LAOE estimator of Hoshino and Yanagi (2024). All data are simulated. Full references are in `refs.bib`.

## Where each result in the report comes from

| Report | Script | Command | Output |
|---|---|---|---|
| Table 2 (Section 3.4, m = 800) | `sim5_peer.R` | `Rscript sim5_peer.R summary 2` | `tab_sim5_lam2_m800.tex` |
| Table 3 (Appendix A, m = 1,500) | `sim5_peer.R` | `Rscript sim5_peer.R summary 2` | `tab_sim5_lam2_m1500.tex` |
| Estimand tau = 2.00 (Section 3.1, caption of Table 2) | `sim5_peer.R` with `truth_task4()` of `sim4_functions.R` | `truth 2`, then `summary 2` | `sim5_truth_lam2.csv` |
| Shares of informative users, Louvain community counts, standard error over spread, RMSE, MAE and SD ratios (Sections 3.4, 3.5, Appendix A) | `sim5_peer.R` | `Rscript sim5_peer.R summary 2` | `sim5_summary_lam2.csv` (columns `share_inf`, `K_louvain`, `rms_se_sd`, `rmse`, `mae`, `sd`) |
| Table 4 (Appendix C) | `sim7_stress.R` | `Rscript sim7_stress.R summary` | `tab_sim7.tex`, `sim7_summary.csv` |
| Paragraph "Detection" (Appendix C) and the community counts in the caption of Table 4 | `sim7_stress.R` | `Rscript sim7_stress.R summary` | printed block "networks" |
| Probe of the clustered standard error, 0.49, 0.86 and 1.05 (Appendix C) | `sim7_se_probe.R` | `Rscript sim7_se_probe.R 0.5 6 100` | `sim7_se_probe_mu0.5.csv`, column `se_over_within` of the printed block "decomposition" |
| Data generating process (Section 2.2, equation 1), informative users and the Wald estimator with its clustered standard error (Section 3.3) | `sim3_functions.R`, `sim4_functions.R` | sourced by the scripts above | |

## How the code is organized

```
sim3_functions.R          base model: parameters, outcome (equation 1), clusterings, Louvain communities,
 |                        informative users, the Wald estimator and its clustered standard error
 +- sim4_functions.R      population, uptake with peer influence, two-hop informative users, estimand draws
     +- sim5_peer.R       main simulation: Tables 2 and 3
     +- sim7_stress.R     stress test of detected communities: Table 4
         +- sim7_se_probe.R   probe of the clustered standard error in Appendix C
```

Each script opens with a header that states its role in the report, the files it reads and writes, the commands, the run time and the seeds. Inside the scripts, comments name the design, table row or section that each block of code produces; for example, the replication loop in `sim5_peer.R` marks the code for designs U, H and C and the table rows they fill.

The file numbers follow the history of the project; the other simulation studies are not part of the report and are not in this repository. `sim3_functions.R` and `sim4_functions.R` still hold functions written for those earlier studies, so every function in the two files carries a tag: `[REPORT]` with the part of the report that the function serves, or `[UNUSED]` when only the earlier studies call the function. The header of each file lists both groups.

## Files

| File | Role |
|---|---|
| `report.tex`, `refs.bib` | The report. `report.tex` reads the three table bodies `tab_sim5_lam2_m800.tex`, `tab_sim5_lam2_m1500.tex` and `tab_sim7.tex` with `\tabinput`. |
| `sim3_functions.R` | Base model and the Wald estimator (see above). |
| `sim4_functions.R` | Sources `sim3_functions.R`. Population, peer influence in uptake (scenario B), two-hop informative users, estimand draws (`truth_task4`). |
| `sim5_peer.R` | Main simulation. Sources `sim4_functions.R`. |
| `sim5_out_lam2/` | Raw output of the main simulation: `truth_r*_c*.csv` (estimand draws, 10 chunks of 20,000 clusters per r), `est_r*_m*_b*.csv` (replications, 20 blocks of 50 per (r, m)), run and summary logs. |
| `sim5_truth_lam2.csv`, `sim5_summary_lam2.csv` | Estimand and measures written by the summary step. |
| `sim7_stress.R` | Stress test of detected communities: power-law degrees, mixing mu in {0.1, 0.3, 0.5}, spillover partly through the cluster (alpha_c in {0, 0.5, 1}), c* = 0.35, m = 800, 1,000 replications per mu. |
| `sim7_out/`, `sim7_summary.csv` | Raw output (`est_mu*_b*.csv`, logs) and measures of the stress test. |
| `sim7_se_probe.R`, `sim7_se_probe_mu0.5.csv` | Probe of the clustered standard error at mu = 0.5: six populations, 100 assignments each. |

## Reproducing the results

From the stored output, which takes seconds:

```
Rscript sim5_peer.R summary 2       # -> sim5_truth_lam2.csv, sim5_summary_lam2.csv, tab_sim5_lam2_m800.tex, tab_sim5_lam2_m1500.tex
Rscript sim7_stress.R summary       # -> sim7_summary.csv, tab_sim7.tex
Rscript sim7_se_probe.R 0.5 6 100   # -> sim7_se_probe_mu0.5.csv (about 15 seconds)
pdflatex report; bibtex report; pdflatex report; pdflatex report
```

From scratch, after deleting `sim5_out_lam2/` and `sim7_out/`:

```
Rscript sim5_peer.R truth 2         # estimand draws    -> sim5_out_lam2/truth_*.csv
Rscript sim5_peer.R run 2           # replications      -> sim5_out_lam2/est_*.csv (about 16 minutes)
Rscript sim5_peer.R summary 2
Rscript sim7_stress.R run           # replications      -> sim7_out/est_*.csv (about 4 minutes)
Rscript sim7_stress.R summary
Rscript sim7_se_probe.R 0.5 6 100
```

- The argument `2` of `sim5_peer.R` is lambda, the strength of peer influence in uptake.
- Every task sets its own seed at the start, the base seed plus the task's row number in the task grid: `41261128 + task` over the (chunk, r) grid for the estimand draws, `31261128 + task` over the (block, r, m) grid for the replications of the main simulation, `71261203 + task` over the (block, mu) grid for the stress test, and `7700 + round(10 * mu)` for the probe.
- The truth and run steps skip any chunk or block whose output file already exists.
- The run steps use every core but one. The run times are from a Windows PC on 2026-11-28 and 2026-12-03.
- `sim5_peer.R` accepts an optional third argument that picks a second replication set with other run seeds (`Rscript sim5_peer.R run 2 2`). The report uses set 1 only, and the output of set 2 is not included.
- Requirements: R (tested with 4.6.1) with `data.table`, `Matrix` and `igraph` (`parallel` ships with R). The LAOE estimator and its network HAC standard error are coded in `sim5_peer.R`, so the `latenetwork` package is not needed. LaTeX needs `natbib`, `booktabs`, `tabularx`, `caption`, `tikz`, `enumitem` and `hyperref`.

Checked on 2026-12-11 with R 4.6.1 on Windows: the three summary and probe commands, run on the stored output, reproduce `sim5_truth_lam2.csv`, `sim5_summary_lam2.csv`, `tab_sim5_lam2_m800.tex`, `tab_sim5_lam2_m1500.tex`, `sim7_summary.csv`, `tab_sim7.tex` and `sim7_se_probe_mu0.5.csv` byte for byte.

## Numbers in the report without a script in this repository

Some numbers in the text come from short checks that are not included here.

- Computed from the stored replications in `sim5_out_lam2/est_*.csv`, by scripts not included: the Monte Carlo standard errors of the median bias in the captions of Tables 2 and 3 (bootstrap over replications); the paired gaps between the all-users and informative-user estimators and the rejection rates of tau = 0 (Section 3.4); the share of squared error carried by the 1% of replications with the most users (Section 3.5); the scaled standard errors, power and rejection rates of Appendix B.
- Not recoverable from the stored output, because the populations are not stored: the shares of adopters gained through friends' encouragement, about 40%, 35% and 20% (Section 2.2, "Peer influence in uptake"); the shares of edges cut by Louvain communities against true clusters, 4.6% against 6.3% and 12.8% against 14.9% (Section 3.5); and the 99% of users placed in the community that holds most of their cluster (Appendix C).
- From earlier simulations of the project, not included: the results quoted in Limitations (iii) and (v).
- The bandwidths of the network HAC standard error, fixed in `bw5()` of `sim5_peer.R`, come from a separate check (`cutshare_check.R`) that is not included.
