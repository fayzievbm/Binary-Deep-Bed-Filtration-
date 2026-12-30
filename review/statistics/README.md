# Gitis calibration and conditional uncertainty, version 1.2.0

The multistage and linear laws are compared against nine normalized responses at 0.82 m digitized from Figure 6 of [Gitis et al. (2010)](https://doi.org/10.1016/j.cej.2010.07.044). The 18 observations at 1.02 and 1.62 m are spatial holdouts from the same run. Only the shallow series enters calibration. The comparison concerns the single-component limit and the stages active in this experiment.

## Reproduce or verify the results

Run from the research root containing `CITATION.cff`. Use the pinned Python packages and a C++17 compiler available as `g++`. To verify the distributed results without repeating the numerical searches, run

```sh
python review/statistics/verify_statistics.py
```

To recompute the revised multistage fits, uncertainty estimates and numerical checks, run the following in a fresh working copy. It replaces files in `review/statistics/results/` and finishes by calling the verifier.

```sh
python review/statistics/reproduce.py
```

The driver builds shared objects in temporary directories. `FIT_WORKERS` and `POLISH_WORKERS` set the worker counts for multistart fitting and draw refinement, with defaults of 6 and 4. The driver disables the development cache and clears the previous intermediate `unpolished_draws.csv` before refining the new draws. The same entry point runs when `gitis_uncertainty.py` is called without arguments in version 1.2.0. The earlier differential-evolution routines in that module are retained for reference. Use the driver for the full sequence.

| Stage | What it does |
| --- | --- |
| `multistart.py cv` | Fits the base case, eight alternatives and nine omissions. Generates the Figure 8 curves and compares implementations. |
| `fold_guard.py` | Adds three starts per omission, then invokes `finish_loo.py` for extra checks on omission 3 and the final fold summaries. |
| `mesh_audit.py` | Replays both versions’ multistage estimates with the original scalar solver on 80, 160, 320 and 640 cells. |
| `multistart.py boot` | Fits 199 synthetic and 99 reading-only multistage datasets and combines them with the archived linear controls. |
| `polish_draws.py` | Checks every multistage draw by a second optimizer and rebuilds the uncertainty tables and bands. |
| `verify_statistics.py` | Checks the stored errors, start counts, draw summaries, prediction quantiles and grid comparisons. |

Intermediate outputs can change during the sequence. Use the final files after the driver completes. See `results/precision_check.json` for software versions and input digests. Search results near branch switches can vary with compiler and optimizer versions.

## Provenance of the controls

The four inputs `assumptions.csv`, `loo.csv`, `refit_draws.csv` and `draw_predictions.npz` in `review/v110_statistics_input/` come from `review/statistics/results/` of [version 1.1.0 on Zenodo](https://doi.org/10.5281/zenodo.25741185). The current driver reuses the linear parameter estimates, omission results and draw-level controls. It reevaluates predictions at the archived linear estimates. Earlier multistage estimates supply comparison values and some starting points.

For the exact archived inputs, use the bundled files or restore those four files from the DOI record. To independently regenerate the controls, unpack version 1.1.0 into a separate writable directory. From **that version’s** research root run

```sh
python review/statistics/gitis_uncertainty.py
python review/statistics/verify_statistics.py
```

Compare the four regenerated files in the older `review/statistics/results/` with the bundled inputs. To test their effect, replace the four corresponding files under `review/v110_statistics_input/` in a separate scratch copy of version 1.2.0 and run `reproduce.py` from the current version as shown above. This also changes the old multistage estimates used as starts and benchmarks if the earlier optimizer finds different solutions. Preserve the original archive for checksum verification.

The archived linear fit used direct coordinates (α, β), bounds [0.01, 100] and [0, 10], and starts (5, 0) and (5, 0.01) on 160 cells. Least squares used `diff_step = 0.001`, `ftol = gtol = 10⁻⁹`, `xtol = 10⁻⁸` and `max_nfev = 180`. Linear draws began at the full linear fit. A failed least-squares stop triggered a bounded Nelder–Mead check with `maxiter = 450`, `xatol = 10⁻⁶` and `fatol = 10⁻¹¹`.

## Model and observation schedule

`fixed_flux.cpp` specializes `validation/validation_kernel.cpp` to unit dimensionless Darcy flux with zero dynamic coefficients. It retains displacement of mobile volume, explicit upwind advection, paired inventory transfers, local source integration, CFL 0.8 and time-step clipping at observations. Clean-bed porosity is 0.44. Time is scaled as 10(t + offset)/1.62 for t in hours. The base assumptions are inlet fraction 10⁻⁶, deposit porosity 0.5, offset 0.1 h and response R = c/c₀. The full time vector is retained in each omission so that removing a response does not change step clipping.

For multistage kinetics, β = 0, B₂/c₀ = 10⁴ and Bcap/c₀ = 2 × 10⁴. At frozen concentration, the part of the attachment dose subject to the multiplier χ is the smaller of the total dose and the remaining distance to B₁ divided by χ. The remainder attaches at the reversible-branch rate. The solver rejects trials reaching the aging threshold. This calculation cannot establish the aging or terminal-arrest mechanism. The shallow search updates the column through the cells needed to interpolate at 0.82 m. The selected least-squares solutions are checked against full-column predictions.

For the linear law, h = Δt*/m₀ and c is the concentration after advection. The update avoids loss of precision near zero detachment.

    Bnew = B exp(−βh) + α c [−expm1(−βh)]/β   for β > 0
    Bnew = B + α c h                           for β = 0

`implementation_check.csv` compares both implementations at matched parameters. `fixed_mesh.csv` evaluates the current estimates on all four grids. `independent_mesh_audit.csv` distinguishes changes in calibration from changes at the two deeper locations. For Figure 8 both curves in `figure8_curves.csv` are regenerated on the archived 300-time plotting schedule. Statistical scores use the nine observation times.

## Multistage fitting and influence checks

All revised Gitis estimates use 160 cells and minimize the unweighted sum of squared errors (SSE) on the selected shallow responses. The search uses natural logarithms of (α, χ, B₁/c₀) with physical bounds [0.1, 100], [0.01, 1] and [0.01, 1000]. Denote a starting triple by T(a) = (a, 3.42/a, 3a + 18).

- The base search uses 23 starts comprising (19.06, 0.179, 75.07), the earlier estimate and 21 triples T(a) listed in `anchors()` in `multistart.py`. Each has a budget of 60 least-squares evaluations.
- The first triple came from a check of the earlier calibration with Anthropic Claude. Starts 4, 5 and 6 were selected independently using T(a) and reached the same shallow-data SSE to the reported precision (0.000369380455). The solver outputs for each start are in `results/fit_search.csv`. Agreement among starts does not establish a global minimum.
- Each alternative and omission uses 17 initial starts with a budget of 48 evaluations each. They include the new full-data fit, the earlier estimate for that alternative or fold, 11 triples T(a) and four additional fixed triples. `fit_search.csv` records the exact starting values, costs and continuation rows.
- Each omission also uses T(19), T(20) and T(18), with a budget of 60 evaluations per start. See `extra_starts.csv`. Omission 3 receives five Nelder–Mead checks in log(α, αχ, B₁/c₀), starting from the two best initial search records and three fixed points in `finish_loo.py`. The checks use `maxiter = 500`, `xatol = 10⁻⁷` and `fatol = 10⁻¹⁴`. See `omission_3_simplex.csv`.

SciPy least squares uses its default two-point differences, `ftol = gtol = 10⁻¹⁰` and `xtol = 10⁻⁹`. If the best solution in a call has an unsuccessful stop, a continuation allows 160 additional evaluations with `ftol = gtol = 10⁻⁹` and `xtol = 10⁻⁸`. Initial calibration, scenario and omission starts are distributed separately. The three extra fold starts and each draw’s six starts are grouped within a call. Selection uses fitting SSE with small numerical tie tolerances. None of these searches certifies a global minimum.

Each fold scores candidates on eight responses. One candidate starts at the nine-response estimate, so the omitted response can affect initialization. The extra checks also differ for omission 3. Interpret the results as within-run influence diagnostics. They cannot establish independent-run predictive accuracy. `fold_check.csv` compares the selected training SSE with the SSE at the full-data estimate restricted to the same eight points. Signed errors in `loo.csv` equal prediction minus observation. `cv_summary.json` and `omission_influence.csv` give equal-weight RMSE, MAE and individual shares of squared error.

Eight alternatives vary one base assumption at a time. They use inlet fractions 10⁻⁷ or 10⁻⁵ with scaled inactive thresholds, offsets 0.08 or 0.15 h, deposit porosities 0.3 or 0.7, or power mappings R = (c/c₀)ʳ with r = 0.9 or 1.1. The deeper observations never select the inputs. `assumptions.csv` and `assumption_predictions.csv` give scores and predictions. `assumption_ranges.csv` includes the base case in each pointwise range. The scenarios have no assigned probabilities.

## Conditional uncertainty and prediction

For either law, set σ² = SSE/(9 − p) at its own fitted parameters θ̂, with p = 3 for multistage and p = 2 for linear. For each of 199 synthetic calibration vectors generate

    Y*i = f(ti + Ui, θ̂) + Vi + σ Zi.

The independent centered uniforms U and V have half-widths 0.03576 h and 0.001538 response units. Z is independent standard normal noise. Refits use nominal times. Separately, 99 reading-only trials perturb the observed time–response pairs by U and V and refit at the perturbed times. Predictions use nominal times. NumPy `default_rng` uses `SeedSequence([4765101, i, mode])` with zero-based draw i, mode 0 for the synthetic series and 1 for reading errors only. Both closures use paired random variates.

For each multistage draw, least squares starts at the revised estimate and T(a) for a = 16, 18, 20, 22 and 25, with 42 evaluations per start and the continuation rule above. `draw_search.csv` and `unpolished_draws.csv` preserve this stage. Nelder–Mead then checks each draw in log(α, αχ, B₁/c₀) with `maxiter = 600`, `xatol = 10⁻⁶` and `fatol = 10⁻¹³`. The lower SSE is retained. `simplex_audit.csv` records the comparison.

Let S denote calibration SSE and S* its synthetic counterpart. The conditional joint region consists of parameters in the search box satisfying

    S(θ) ≤ S(θ̂) + quantile₀.₉₅ [ S*(θ̂) − S*(θ̂*) ].

The quantile uses the synthetic gains from refitting. Marginal refit percentiles have a different interpretation from projections of this region. Fitted-mean bands take pointwise percentiles of the refitted predictions. For prediction bands, generate an independent synthetic response at each depth and subtract the refitted prediction. Add the 2.5th and 97.5th percentiles of that difference to the nominal fitted curve. A prediction draw shares a time shift across depths at a given time and uses separate ordinate and Gaussian errors. The simultaneous half-width is the 95th percentile of the largest absolute difference across all 27 predictions. Quantiles use linear interpolation.

The residual scale may already include reading error. Adding reading noise can therefore widen the bands. Serial dependence, between-run variability and the transfer of the shallow residual scale to the other depths remain uncertain. Local optima, branch switches, boundary estimates and the small number of draws per tail limit interpretation. Negative lower endpoints can occur under the additive error model. The analysis supplies conditional sensitivity estimates without demonstrated laboratory coverage.

`refit_draws.csv` and `draw_predictions.npz` share row order. The array axes are draw, depth and time. `prediction_pivot` stores the nominal curve plus the prediction difference for synthetic draws and NaN for reading-only draws. `parameter_intervals.csv`, `response_bands.csv`, `joint_uncertainty.csv`, `simultaneous_bands.csv` and `uncertainty_summary.json` record the final summaries. Run `python review/plot_uncertainty.py` from the research root after completing the statistics and Alem analyses to redraw the interval figures.
