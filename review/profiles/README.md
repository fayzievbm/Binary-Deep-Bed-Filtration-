# Objective refinement, local sensitivities and the Alem comparison

These calculations use the archived **one-component, constant-flow** reductions. They leave the binary experiments and held-out observations untouched. The objective is the sum of squared residuals (SSE) in the dimensionless observation ratio. RMSE equals the square root of SSE divided by the number of observations, with the division inside the square root.

## Reproduce

Run from the research directory containing `validation/`, `strengthening/` and `review/`. Tested on Linux with Python 3.12, NumPy 2.3.5, SciPy 1.17.0 and g++ 14.2. Rebuilding writes the CSV and JSON files here. Compilation of both kernels uses temporary directories.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -B review/profiles/study.py
python3 -B review/profiles/refit.py
python3 -B review/profiles/alem_uncertainty.py
python3 -B review/profiles/reading_bounds.py
python3 -B review/profiles/summarize.py
```

Running only the last command recreates the summaries from the saved output. For a single closure, pass `linear` or `multistage` to `alem_uncertainty.py`.

## What is held fixed

- Gitis et al. [doi:10.1016/j.cej.2010.07.044](https://doi.org/10.1016/j.cej.2010.07.044). Use the nine archived shallow observations at 0.82 m in `validation/gitis/figure6_experimental_points.csv` under the proportional mapping, 0.1 h offset and assumed inlet volume fraction 10⁻⁶. The reference point comes from `validation/gitis/fit_gitis_results.json`.
- Alem et al. [doi:10.1007/s11242-014-0402-8](https://doi.org/10.1007/s11242-014-0402-8). Use the 26 constant-flow concentration ratios in `validation/alem/data_breakthrough.csv` and fitted pairs in `validation/alem/results/fit_results.json`. Prediction indices in the CSV files follow input row order after filtering. The calibration schedule uses concentration observation times only. A run that also steps to hydraulic observation times can differ slightly.
- Multistage derivative coordinates are (α, χ, B₁/c₀) for Gitis and (α, capacity) for Alem with β fixed at 10⁻⁷. The Alem **statistical** pairs below vary (α, β) with the multistage capacity fixed at 0.02. Here α and β denote the static attachment and detachment coefficients. All dynamic coefficients are zero.

## Mesh, finite step and parameter coordinates

`study.py` replays the archived scalar solver. With the original parameter vector held fixed, it perturbs each positive parameter by multiplying by exp(±h). Five successive halvings start at h = 0.02 and end at 0.000625, giving six tested values including both endpoints. The log-coordinate Jacobian contains centered prediction differences divided by 2h and the observed root-mean-square ratio. Dividing column j by parameter j gives a coordinate rescaling of the same stencil. The reported objective gradient uses centered differences of the unscaled SSE itself. It can change rapidly as switches and adaptive step schedules change.

| Series | Cells | CFL | RMSE at saved fit | Smallest singular value in log coordinates | SSE gradient norm |
|---|---:|---:|---:|---:|---:|
| Gitis | 160 | 0.8 | 0.006710 | 0.0001822 | 0.00000800 |
| Gitis | 320 | 0.8 | 0.007267 | 0.0000704 | 0.007180 |
| Gitis | 640 | 0.8 | 0.007398 | 0.0000320 | 0.010099 |
| Gitis | 320 | 0.4 | 0.007656 | 0.0000715 | 0.011572 |
| Alem | 120 | 0.8 | 0.090560 | 0.03276 | 0.013300 |
| Alem | 240 | 0.8 | 0.091086 | 0.03859 | 0.412001 |
| Alem | 480 | 0.8 | 0.091332 | 0.05133 | 0.357937 |
| Alem | 240 | 0.4 | 0.090963 | 0.03907 | 0.092614 |

The table uses h = 0.000625. Gitis's second singular value lies between 0.9500 and 0.9528 at CFL 0.8, whereas its smallest decreases across the meshes. At 480 cells the Alem log-α derivative of SSE changes from +0.0142 at h = 0.0025 to −0.2523 at h = 0.000625. Rescaling the finest-grid columns to original units changes the smallest-to-largest singular value ratio from 4.16 × 10⁻⁶ to 1.24 × 10⁻⁸ for Gitis and from 0.00646 to 0.00149 for Alem. These finite-step diagnostics are preliminary. The experiments do not establish derivative convergence or structural rank. Small changes to the prediction objective can coexist with large changes to the derivatives.

Files ending in `_stencils.csv` contain individual predictions and objectives. The `_SSE_gradients.csv` and `_singular_values.csv` files give step and mesh comparisons. Relative changes use the current norm as denominator. A low gradient norm near a fitted minimum can inflate relative changes. The time-step limit also depends on the source, so doubling cell count need not double the number of steps.

## Discrete objective profiles

For each archived profile point in `strengthening/identifiability/`, `study.py` keeps the nuisance parameters fixed when changing cell count and CFL. In `_frozen_profiles.csv`, `absolute_delta_RMSE` is a signed difference in RMSE units and `relative_drift` is the signed fractional change in SSE. `refit.py` then locally refits each point on the doubled mesh at CFL 0.8, keeping the best evaluated candidate including the archived seed. See `_refitted_profiles.csv` and `profile_summary.csv`.

- Seven Gitis threshold ratios were fixed in turn. Bounded least squares in ln(α, χ) allowed α from 0.1 to 100 and χ from 0.01 to 1. The sampled minimum stayed at B₁/c₀ = 80.5335, with refitted RMSE 0.006895 at 320 cells. Halving or doubling this ratio gave 0.034955 or 0.041853.
- Five Alem capacities (0.01 to 0.04) were each held fixed for a bounded Nelder–Mead search in log₁₀(α, β) on [−3, 0.5] × [−7, 0.3]. Refitted RMSE spanned 0.090607–0.092257 at 240 cells while α times capacity spanned 0.003307–0.003417. At each of six fixed detachment values a bounded scalar search used the same α range in natural logs and capacity 0.02. For β = 0 and 10⁻⁷ the refitted RMSE gap was about 6.23 × 10⁻⁷, much smaller than either change from 120 to 240 cells (about 4.93 × 10⁻⁴).
- Maximum absolute frozen RMSE shifts from the initial to the finest mesh were 0.002108 (Gitis threshold), 0.000921 (Alem capacity) and 0.002197 (Alem detachment). These are tested mesh shifts only. The optimization runs were local and the profile levels discrete.

`accelerated.py` and `static.cpp` evaluate only the special fixed unit-flux problem with static coefficients. They skip pressure work that has no feedback, reuse exponential factors and call the original source update near switches. Nine checks in `speedup_benchmarks.csv`, every selected doubled-mesh refit and the first three selected refits of each statistical phase per law agreed with the original scalar kernel at the reported points (maximum absolute discrepancy 0 in this run).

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
