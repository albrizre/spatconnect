# Reproducing the paper

Run scripts from the repository root, after installing `spatconnect` and the analysis dependencies (`sf`, `spdep`, `ggplot2`, `RColorBrewer`, `dplyr`, `haven`, `igraph`, `patchwork`). Scripts are independent; run only the analysis of interest.

| Script | Purpose |
|---|---|
| `01_italy_case_study.R` | Italian application. By default, redraw the published profiles and bilateral Local Moran maps from archived results. Set `recompute_case <- TRUE` for the full analysis and remaining figures, including data downloads. Set `use_paper_results <- FALSE` together with `recompute_case <- TRUE` to plot the newly computed reference instead. |
| `02_simulation.R` | All five simulation modules (global, full-map local, paired, noise robustness, complete-null BH). Select modules at the top. |
| `03_figures.R` | Methodology and simulation figures, using archived simulation CSVs by default. |
| `04_italy_sensitivity.R` | Sensitivity to graph, reference and geographical domain. |
| `05_italy_perturbations.R` | Final conditional perturbation analysis (20 configurations). Summarizes the archived results by default; enable recomputation to repeat the matched 1,999-permutation tests. |

Example: `source("analysis/03_figures.R")`. Figures are saved under `Figures/` (with the filenames used in the manuscript). The full Italian and sensitivity analyses download public data; their computation, and especially the full-map local simulations, can be expensive. Completed simulations and conditional perturbations can resume from their checkpoints.

`data/` contains the reference Italian results (queen contiguity, mean reference; a single bilateral Local Moran reference per wave), the per-replicate simulation CSVs, the graph/reference sensitivity tables and the final perturbation results. The archived profile labels are derived from the nominal p-values and the sign of L, not from an activation cut-off. The Italian inputs originate from the COVID-19 European Regional Tracker and GISCO 2016 NUTS-3 geometries. The archive is distinct from newly computed output: Monte Carlo results can differ with software versions, ordering and seeds. In particular, the reference for the perturbation experiment is independently computed, as described in S1; it is not the main case-study reference.

The original individual realizations for the earlier score-only Gaussian analysis in S1 and the independent 19,999-permutation Bergamo–Brescia comparison were not retained in the available archive; their published summaries are in the supplement. The final conditional perturbation results and the selected-exchange inputs are included.
