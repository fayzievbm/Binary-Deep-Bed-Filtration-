# Conditional uncertainty for the Gitis single-species comparison

This module analyzes the nine shallow normalized responses digitized from Figure 6 of Gitis et al. (2010), DOI 10.1016/j.cej.2010.07.044. The eighteen deeper points are held out. All three depths describe a single experiment. No source image, calculated curve pixel, additional measurement or independent experimental replicate enters estimation.

## Reproduce the study

Run the following from the repository root with the pinned Python dependencies and a C++17 compiler available as g++.

```sh
python review/statistics/gitis_uncertainty.py
python review/statistics/verify_statistics.py
```

The first program builds its shared objects in a temporary directory, uses at most three single-thread numerical workers, and writes into this module's results directory. Running it replaces the generated tables. Run from a fresh copy if preserving the distributed record. The optional arguments `cv`, `boot` and `check` run the calibration and omitted-point study, the refits with bands, and the solver comparisons with revised figure curves, respectively. Both later stages read the base estimates from the first stage. Hardware, compiler and optimizer versions can affect numerical searches near a switch. The second command verifies the saved outputs against individual predictions, omitted responses and draw-level statistics without repeating the optimization. The included precision record lists the software used. In repeated runs, compare diagnostics as well as the last digits of parameters.

## Numerical specialization

The reference is validation/validation_kernel.cpp. Its fixed-flux, zero-dynamic-rate limit has unit dimensionless Darcy flux. The pressure does not influence these rates. The accelerated code retains volume displacement, explicit upwind transport, equal and opposite deposition and suspended-mass exchange, adaptive step clipping at observations and CFL 0.8. The time conversion is 10(t + offset)/1.62 with t in hours and the original porosity 0.44 explicit. The sample vector contains all nine times even in omitted-response folds. Solver steps are truncated at targets, so deleting an output time could otherwise alter the computed trajectory. Interpolation between cell centers at the three depths follows the reference.

For multistage fits, detachment is fixed at zero. At frozen concentration the charging portion of the local dose is the smaller of the total unmultiplied dose and the nonnegative distance to the charging threshold divided by χ. Only that portion is multiplied by χ. The remainder uses the reversible-branch attachment rate with zero detachment. The solver stops for a trial reaching the aging threshold. Invalid trials receive a residual penalty, and invalid final parameters are rejected. The active branches therefore provide no evidence for aging or capacity arrest.

For the linear law, with h = Δt*/m₀ and post-transport concentration c, update the deposit using

    Bnew = B exp(−βh) + α c [−expm1(−βh)]/β   for β > 0,
    Bnew = B + α c h                         for β = 0.

This is algebraically equivalent to the original exponential update. Forming αc/β and then subtracting a nearly equal quantity loses precision at extremely small positive β. The check stage builds the archived reference in isolation. See implementation_check.csv for differences at matched parameters and precision_check.json for the stable zero-detachment limit. Comparisons use 160 cells. The archived numbers remain in validation/gitis. The revised Figure 8 curve CSV retains the archived multistage plotting values and applies the stable linear fit to the same 300-point plotting schedule. Statistical scores always use the separate nine-time schedule.

## Calibration and omitted-point study

The base scenario uses inlet volume fraction 10⁻⁶, deposit porosity 0.5, clock offset 0.1 h and observation mapping R = c/c₀. The multistage inactive threshold and capacity are 10,000 and 20,000 times the inlet fraction. The fitted vector is (α, χ, B₁/c₀) in natural-log coordinates, with physical bounds (0.1, 0.01, 0.01) to (100, 1, 1000). The linear vector (α, β) uses direct coordinates bounded by (0.01, 0) and (100, 10). All rates are dimensionless static coefficients.

For each nine-point fit and each eight-point fold, restart the multistage calibration on 80 cells at (8, 0.45, 15), (8, 0.45, 40), (12, 0.3, 60) and (6, 0.6, 10). Pass the best local solution into differential evolution as x0 with seed 20261125, popsize 8, maxiter 45, tolerance 10⁻⁷, one worker and no polishing. Refine the better local or global candidate at 80 and 160 cells. The linear model uses the better 160-cell local result from (5, 0) and (5, 0.01). Local least squares uses diff_step 0.001, ftol 10⁻⁹, xtol 10⁻⁸, gtol 10⁻⁹ and max_nfev 180. This follows the original initialization protocol, with each fold scored only on its eight training responses during the search. No full-data fitted pair or held-out response supplies a fold start. The conditional numerical comparisons do not certify a global optimum.

The fold error is prediction minus the omitted response. RMSE and MAE give each point equal weight. Omitting a time point is an influence diagnostic for interpolation in one experiment. It does not provide independent-run validation or a test of model superiority. See loo.csv, cv_summary.json and omission_influence.csv.

## Conditional uncertainty model

For each closure, set σ² = SSE/(9 − p) at its own nine-point fit, with p = 3 for staged kinetics and p = 2 for linear. This is an illustrative residual scale. It can include model discrepancy and numerical error, and may already include image uncertainty. Independent reading perturbations added below may therefore duplicate part of that variation. The analysis cannot determine experimental variance or within-run correlation.

Generate 199 synthetic calibration vectors per closure from

    Y*i = f(ti + Ui, θhat) + Vi + σ Zi.

Ui and Vi are independent centered uniforms with half-widths 0.03576 h and 0.001538 in normalized response. These half-widths come from the digitized symbols. Uniformity, independence and the additive standard normal Zi are explicit working assumptions. The positive offset keeps all perturbed model times after injection. Refits use the nominal nine times, initialized at the corresponding full-data solution on 160 cells. An optimizer that exhausts its evaluation budget is followed by bounded Nelder–Mead from its last iterate, with maxiter 450, xatol 10⁻⁶ and fatol 10⁻¹¹. Retain the better cost and never increase SSE over the starting fit. A successful numerical stopping flag is no guarantee of a global minimum. Each draw uses NumPy default_rng with SeedSequence [4765101, zero-based draw, mode], mode 0 for the parametric bootstrap and 1 for digitization alone. Pair random draws across the two closures.

Let S(θ) denote the unweighted nine-point SSE at nominal times in the specified search box. For each model define an approximate joint 95% confidence region by the inequality

    S(θ) ≤ S(θhat) + q0.95 [ S*(θhat) − S*(θhat*) ].

S* uses synthetic responses and the same nominal time grid. This plug-in bootstrap uses the empirical 95th percentile of the gain from refitting. The region is specified as a level set, so no convexity or invertible Hessian is assumed. The tabulated marginal percentiles of refits are separate from projections of this joint region. Finite sample size, local search, inactive or boundary parameters and threshold nonsmoothness can distort coverage. In particular a tiny positive β is interpreted as a boundary effect. Equal-error, equal-variance assumptions between the two closures are not made.

The fitted-response bands are pointwise percentiles of f(t, θhat*). To calculate a prediction pivot, independently generate a new synthetic response using the generating fit and subtract f(t, θhat*). Its 2.5th and 97.5th percentiles are added to the nominal fitted response. Also give a symmetric simultaneous band across all 27 fixed points using the 95th percentile of the maximum absolute pivot error. Each synthetic prediction draw shares one time perturbation across depths at a given nominal time and uses separate vertical and Gaussian errors. The same illustrative shallow residual scale is extrapolated to the other depths without fitting their observations. The intervals use NumPy's linear quantile interpolation. Negative endpoints are possible on the additive measurement scale and do not denote negative simulated concentrations. These are approximate conditional bands with coarse tail resolution. A poor model may produce especially wide intervals, so coverage is descriptive only.

In a separate 99-draw sensitivity analysis, independently perturb the actual shallow times and responses uniformly within the same reading envelopes. Refit the perturbed pairs and predict at nominal times. These ranges describe digitization sensitivity alone. They have no experimental coverage interpretation.

## Assumption dependence and files

Eight independent searches each vary one input from the base value. The alternatives are inlet fractions 10⁻⁷ and 10⁻⁵ with inactive thresholds scaled together, offsets 0.08 and 0.15 h, internal deposit porosities 0.3 and 0.7, and illustrative power mappings R = (c/c₀)^κ for κ = 0.9 and 1.1. These are stress scenarios, not calibrated physical bounds. They repeat the complete initialization and therefore include variability in the basin reached by the numerical search. Earlier local warm starts in validation/gitis use a different protocol. Scenarios are kept separate from conditional bootstrap intervals and never selected on holdout performance.

- assumptions.csv, assumption_predictions.csv and assumption_ranges.csv contain the full-data settings studies and all three depths. A zero omission index denotes a full-data fit.
- refit_draws.csv records ordered draws, fit status, costs and bootstrap gains. draw_predictions.npz follows the same row order and has axes draw, depth and time. Its prediction_pivot array stores the nominal prediction plus the pivot. This array is undefined for the digitization-only draws and is stored there as NaN.
- parameter_intervals.csv and response_bands.csv report the marginal percentiles and pointwise intervals. joint_uncertainty.csv and simultaneous_bands.csv give the joint SSE thresholds and simultaneous prediction bands. uncertainty_summary.json contains the actual working scales, counts, and frequencies of β at or below 10⁻⁸ for linear fits.
- fixed_mesh.csv compares 80, 160 and 320 cells with fixed parameters. implementation_check.csv, precision_check.json and figure8_curves.csv record reference checks and plotting inputs.
