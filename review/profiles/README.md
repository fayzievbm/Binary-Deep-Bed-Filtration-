# Objective refinement, local sensitivities and the Alem comparison

These calculations use the archived **one-component, constant-flow** reductions. The binary simulations remain unchanged. Held-out observations do not enter any optimization. The objective is the sum of squared residuals (SSE) in the dimensionless observation ratio. RMSE equals the square root of SSE divided by the number of observations, with the division inside the square root.

## Reproduce

Run from the research directory containing `validation/`, `strengthening/` and `review/`. Tested on Linux with Python 3.12, NumPy 2.3.5, SciPy 1.17.0 and g++ 14.2. Rebuilding writes the CSV and JSON files here. The numerical kernels compile in temporary directories.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -B review/profiles/study.py
python3 -B review/profiles/refit.py
python3 -B review/profiles/alem_uncertainty.py
python3 -B review/profiles/reading_bounds.py
python3 -B review/profiles/summarize.py
python3 -B review/profiles/verify_profiles.py
```

The first two commands after the thread settings automatically call `gitis_profile.py`, `polish.py` and `high.py` on 160 and 320 cells, respectively. Run them in that order because the finer-grid search uses the coarser results. Running only `summarize.py` recreates the summaries from the saved output. The final command checks both sets of corrected Gitis profile scores, the central-difference stencils and spectra against the files in this archive. For a single closure, pass `linear` or `multistage` to `alem_uncertainty.py`.

## What is held fixed

- Gitis et al. [doi:10.1016/j.cej.2010.07.044](https://doi.org/10.1016/j.cej.2010.07.044). Use the nine archived shallow observations at 0.82 m in `validation/gitis/figure6_experimental_points.csv` under the proportional mapping, 0.1 h offset and assumed inlet volume fraction 10⁻⁶. The updated reference point is the multistage base row of `review/statistics/results/assumptions.csv`. For reproducible finite differences the same numerical vector is recorded explicitly as `gpar` in `study.py`. The original fit under `validation/gitis/` is retained for history.
- Alem et al. [doi:10.1007/s11242-014-0402-8](https://doi.org/10.1007/s11242-014-0402-8). Use the 26 constant-flow concentration ratios in `validation/alem/data_breakthrough.csv` and fitted pairs in `validation/alem/results/fit_results.json`. Prediction indices in the CSV files follow input row order after filtering. The calibration schedule uses concentration observation times only. A run that also steps to hydraulic observation times can differ slightly.
- Multistage derivative coordinates are (α, χ, B₁/c₀) for Gitis and (α, capacity) for Alem with β fixed at 10⁻⁷. The Alem **statistical** pairs below vary (α, β) with the multistage capacity fixed at 0.02. Here α and β denote the static attachment and detachment coefficients. All dynamic coefficients are zero.

## Mesh, finite step and parameter coordinates

`study.py` replays the archived scalar solver. With the fitted parameter vector held fixed, it perturbs each positive parameter by multiplying by exp(±h). Five successive halvings start at h = 0.02 and end at 0.000625, giving six tested values including both endpoints. The log-coordinate Jacobian contains centered prediction differences divided by 2h and the observed root-mean-square ratio. Dividing column j by parameter j gives a coordinate rescaling of the same stencil. The reported objective gradient uses centered differences of the unscaled SSE itself. It can change rapidly as switches and adaptive step schedules change.

| Series | Cells | CFL | RMSE at saved fit | Smallest singular value in log coordinates | SSE gradient norm |
|---|---:|---:|---:|---:|---:|
| Gitis | 160 | 0.8 | 0.006406 | 0.0006999 | 0.00000260 |
| Gitis | 320 | 0.8 | 0.006829 | 0.388785 | 0.005662 |
| Gitis | 640 | 0.8 | 0.006949 | 0.929731 | 0.005402 |
| Gitis | 320 | 0.4 | 0.007064 | 0.839508 | 0.014592 |
| Alem | 120 | 0.8 | 0.090560 | 0.03276 | 0.013300 |
| Alem | 240 | 0.8 | 0.091086 | 0.03859 | 0.412001 |
| Alem | 480 | 0.8 | 0.091332 | 0.05133 | 0.357937 |
| Alem | 240 | 0.4 | 0.090963 | 0.03907 | 0.092614 |

The table uses h = 0.000625. For Gitis at CFL 0.8 the smallest singular value changes by more than three orders of magnitude between 160 and 640 cells. On 320 cells it increases from 0.3888 to 0.8395 when the CFL limit is halved. At 480 cells the Alem log-α derivative of SSE changes from +0.0142 at h = 0.0025 to −0.2523 at h = 0.000625. Rescaling the finest-grid columns to original units changes the smallest-to-largest singular value ratio from 0.08661 to 0.0005536 for Gitis and from 0.00646 to 0.00149 for Alem. These finite-step diagnostics are preliminary. The experiments do not establish derivative convergence or structural rank. Small changes to the prediction objective can coexist with large changes to the derivatives.

Files ending in `_stencils.csv` contain individual predictions and objectives. The `_SSE_gradients.csv` and `_singular_values.csv` files give step and mesh comparisons. Relative changes use the current norm as denominator. A low gradient norm near a fitted minimum can inflate relative changes. The time-step limit also depends on the source, so doubling cell count need not double the number of steps.

## Discrete objective profiles

The Gitis profiles use the corrected base estimate. The two Alem profiles use the existing points under `strengthening/identifiability/`. At each profile point, `study.py` holds the nuisance parameters fixed while changing cell count and CFL. In `_frozen_profiles.csv`, `absolute_delta_RMSE` is a signed difference in RMSE units and `relative_drift` is the signed fractional change in SSE. The script `refit.py` reoptimizes at twice the cell count and CFL 0.8. The `archived_RMSE` field for Gitis refers to the corrected 160-cell profile. See `_refitted_profiles.csv` and `profile_summary.csv`.

### Gitis threshold search

For each fixed ratio, `gitis_profile.py` first estimates the remaining two parameters in natural logarithms, using bounded least squares with α in [0.1,100] and χ in [0.01,1]. At 160 cells we start at the corrected fitted pair, (8,0.45), and (a,3.4/a) for a in {12,16,22,30}. At 320 cells we add the lowest-SSE 160-cell least-squares candidate from the first stage. SciPy uses the two-point Jacobian, its default difference step, ftol = gtol = 10⁻¹⁰, xtol = 10⁻⁹ and at most 80 function evaluations excluding finite-difference calls per start. All 91 searches appear in `Gitis_start_log_*.csv`. The evaluation limit was reached in 16 of 42 starts on 160 cells and 27 of 49 on 320 cells. All 32 subsequent derivative-free searches reported successful termination. We keep the best evaluated point across all starts as a seed, including the original points and stencil evaluations. These intermediate results are in the two `_precheck.csv` tables.

The derivative-free checks in `polish.py` work in (ln α, ln q) with q = αχ to follow changes in charging rate. At 160 cells, a 144-pair screen combines α in {6,8,10,12,15,18,21,25,30,36,45,55,70,80,95,100} with q in {2.8,3,3.2,3.4,3.5,3.6,3.8,4,4.2}. Two Nelder–Mead searches follow, starting from the least-squares candidate and the best grid pair. At 320 cells the second start uses the first-pass 160-cell pair saved in `Gitis_intermediate_160.csv`. The initial simplex changes ln α by +0.024 (−0.024 if α ≥ 96) or ln q by +0.004. Search bounds in α and χ remain the same. The solver limits each search to 250 iterations, with xatol = 10⁻⁶ and fatol = 10⁻¹². The two `Gitis_polish_*.csv` tables include the starting and selected pairs. Results of these two searches are in the `Gitis_intermediate_*.csv` tables.

For the two largest threshold ratios, `high.py` adds a third Nelder–Mead search on each mesh. Higher attachment rates were competitive in the first pass. The new starts come from a denser grid with α increments of 2.5 and q increments of 0.05. At 1.5 times the calibrated threshold, α runs from 35 to 75 and q from 3.25 to 3.75 (187 pairs). At twice the calibrated threshold, α runs from 55 to 100 and q from 3.70 to 4.75 (418 pairs). The 320-cell screen also includes the final 160-cell pair. The starts and results are in the two `Gitis_high_*.csv` files. At every threshold we retain the smallest evaluated SSE. Local searches and finite screens cannot establish a global optimum.

The constant-flux kernel `shallow.cpp` truncates the upwind update after the two cells used for shallow interpolation. The threshold update integrates the charging fraction of each dose first and applies any remainder at the full rate. Aging is inactive. We independently rescore each retained pair with the original full-column scalar solver and compare all nine predictions. The results are in `Gitis_B1_profile.csv` and `Gitis_refitted_profiles.csv`. The profile search never uses the deeper observations. The script also reruns fixed-parameter tests for inactive thresholds, inlet rescaling and unrefitted transfer to the other run in the source article. See `Gitis_inactive_thresholds.csv`, `Gitis_concentration_scale.csv` and `Gitis_figure7_transfer.csv`.

### Profile comparisons

- Seven Gitis threshold ratios were fixed in turn at 0.5, 0.7, 0.85, 1, 1.2, 1.5 and 2 times the corrected estimate of 75.06646. On 160 cells the RMSE was 0.006406 at this estimate, 0.035560 at half and 0.036493 at double. The corresponding values after refitting on 320 cells were 0.006667, 0.035976 and 0.037304. The nominal ratio gave the lowest RMSE among the seven levels on both grids. At the doubled ratio on 320 cells, α reached its upper bound of 100 (100.00000000000004 after exponentiating the logarithmic bound). The last score depends on the search bounds. The largest absolute change after refitting on the doubled grid was 0.001006.
- Five Alem capacities (0.01 to 0.04) were each held fixed for a bounded Nelder–Mead search in log₁₀(α, β) on [−3, 0.5] × [−7, 0.3]. Refitted RMSE spanned 0.090607–0.092257 at 240 cells while α times capacity spanned 0.003307–0.003417. At each of six fixed detachment values a bounded scalar search used the same α range in natural logs and capacity 0.02. For β = 0 and 10⁻⁷ the refitted RMSE gap was about 6.23 × 10⁻⁷, much smaller than either change from 120 to 240 cells (about 4.93 × 10⁻⁴).
- Maximum absolute frozen RMSE shifts from the initial to the finest mesh were 0.003310 (Gitis threshold), 0.000921 (Alem capacity) and 0.002197 (Alem detachment). For Gitis the largest fractional SSE change was 58.88% at 1.5 times the nominal threshold. These are tested mesh shifts only. The optimizations use discrete profile levels and local searches.

`accelerated.py` and `static.cpp` evaluate only the special fixed unit-flux problem with static coefficients. They skip pressure work that has no feedback, reuse exponential factors and call the original source update near switches. Nine checks in `speedup_benchmarks.csv`, every selected doubled-mesh refit and the first three selected refits of each statistical phase per law agreed with the original scalar kernel at the reported points (maximum discrepancy below 10⁻⁹).

## Alem conditional uncertainty

`alem_uncertainty.py` evaluates the 26 predictions for every candidate on 120 cells. At nominal pore volumes x the archived estimate θ₀ minimizes SSE on each finite grid.

- Linear grid (2009 pairs) uses α₀(1 + 0.005j) for j = −24,…,24 and β₀(1 + 0.01k) for k = −20,…,20.
- Multistage grid (774 pairs) uses α₀ exp(z) with z drawn from the union of 0.04 × {−15,…,15} and 0.005 × {−6,…,6}. The 18 β values extend from 10⁻⁷ to 0.015. The upper end was extended after pilot refits hit 0.006. All nodes appear in the JSON files.

For each closure, 199 parametric bootstrap samples take the form y* = f(θ₀, x + u) + v + σZ. Independent uniform reading perturbations cover ±0.542741 pore volumes and ±0.007421 ratio units. All shifted pore volumes remain positive and ordered. Z has independent standard normal entries. The working scale σ = √(SSE/24) is 0.0942581 for multistage and 0.0151877 for linear. The two laws use common random draws. NumPy's default generator uses SeedSequence([476510102, replicate index starting at 0, phase]), with phase 0 for the bootstrap and 1 for the reading-only study.

For each sample, minimize SSE over the candidate grid at nominal x. Calculate the improvement in synthetic SSE from θ₀ to this minimizer. Add the empirical 95th percentile of these improvements to the minimum observed SSE and retain grid pairs below or at the resulting limit. The projections below summarize the conditional joint sets. The projected rectangles can contain excluded pairs. No interpolation between nodes is implied.

| Closure | Minimum SSE | Added quantile | Limit | Pairs retained | α projection | β projection |
|---|---:|---:|---:|---:|---:|---:|
| Multistage | 0.21323015 | 0.05072670 | 0.26395685 | 200/774 | 0.14212–0.19572 | 10⁻⁷–0.0015 |
| Linear | 0.00553600 | 0.00161338 | 0.00714938 | 139/2009 | 1.96396–2.20296 | 0.016776–0.020690 |

Multistage β hit the lower grid edge in 93 of 199 refits. A positive lower endpoint is imposed by the grid. The separate deterministic detachment profile includes zero. The working Gaussian scale absorbs systematic error and may already include reading noise. Serial dependence, physical bounds and uncertain model structure are omitted. The nominal 95% levels characterize this assumed simulation law, with finite resampling and grid resolution. They cannot establish laboratory coverage or identification of physical rates.

- `Alem_grid_regions.csv` and the two `_joint_region.csv` files report the conditional sets. `_candidates.csv` and `_refits.csv` contain the prediction matrices, refitted pairs and losses. JSON summaries include separate marginal and Bonferroni-style quantile ranges for comparison.
- In `_intervals.csv`, the mean-response columns give pointwise 2.5%, 50% and 97.5% quantiles of the refitted curves. Predictive entries use the same quantiles of f(θ₀,x) + y*new − f(θ*fit,x), where y*new is an independent draw under θ₀. These pointwise intervals can extend below zero and are left unclipped.
- In a separate 99-draw sensitivity study, adjust observed y to y + v + f(θ₀,x) − f(θ₀,x + u) before refitting. This frozen-curve correction preserves the original residual structure in the absence of reading perturbations. The RMSE range was 0.08849–0.09286 for multistage and 0.01334–0.01724 for linear. All 99 multistage refits retained β at its lower boundary. Coarse grid spacing can conceal small parameter shifts.
- `reading_bounds.py` uses the original solver with fixed fitted parameters on 240 and 480 cells, deposit porosity 0.3, 0.5 or 0.7 and common horizontal shifts of −0.542741, 0 or +0.542741 pore volumes. For each scenario and absolute residual r, the smallest and largest possible absolute errors under independent vertical shifts of size at most d = 0.007421 are max(0, r − d) and r + d. Across these 18 scenarios per law, the resulting RMSE extremes in `Alem_reading_bounds.csv` were 0.08464–0.09841 for multistage and 0.00908–0.02141 for linear. The bounds apply only at the specified horizontal shifts and fixed coefficients.
