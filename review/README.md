# Revised calculations and reproducibility guide

**Binary Deep-Bed Filtration with Multistage Deposition Kinetics under Constant Pressure Drop or Constant Darcy Flux**

The 1.2.0 supplement replaces the multistage Gitis calibration, omission tests, scenario fits, uncertainty analysis and sensitivity profiles of version 1.1.0. Its earlier [Zenodo record](https://doi.org/10.5281/zenodo.25741185) is retained as a historical comparison. The unchanged linear controls and previous search starts are in `v110_statistics_input/`.

This version extends the [original research snapshot](https://github.com/fayzievbm/Binary-Deep-Bed-Filtration-/tree/33e47de667523cee54aeb9eb846834fb8dec4a12). The original figure set, fitting scripts and numeric estimates remain available for comparison. For the revised Table 9 and Figures 2–5, 7, 8, 10 and A4, use the outputs here. The original Gitis documentation mentions fit_run.log, which is absent from the pinned snapshot. The fitting scripts and JSON results are present.

## Record map

| Manuscript location | Files in this directory | Computation |
| --- | --- | --- |
| Sections 3.9, 5.1, 5.4, 5.5 and 5.7. Supplement S2 | convergence/ | 216 full runs and two local interface tests. Solver-step counts and sampled-interpolant exceedance are distinct. |
| Appendix A.2 | charging/ | Additional 320-cell fixed-pressure-drop run at χ₁ = 0.179363. |
| Table 9 and Section 6.1. Supplement S3 | statistics/ | Stable linear update, Gitis calibration, spatial predictions, omission and scenario fits, 199 bootstrap and 99 reading-only refits per law. |
| Sections 6.2–6.3. Supplement S4 | profiles/ | Sensitivity stencils, mesh changes, repeated profiles and Alem joint regions, response intervals and reading-error scenarios. |
| Figures 2–5, 7, 8, 10 and A4 | figures/ | Updated artwork based on the recorded figure inputs and the corrected Gitis curves. |
| Figures S1 and S2 | plot_uncertainty.py, Gitis_bands.*, Alem_bands.* | Pointwise uncertainty at observed coordinates from recorded fitted responses. |

## Verification

Start in the research directory before re-running programs. Use a new copy for regeneration. Each subdirectory has commands and numerical assumptions in README.md. Supplement S5 gives the ordered command sequence. These checks require no remote repository.

```sh
python3 -B tools/verify_checksums.py
python3 -B review/verify_revision.py
python3 -B review/statistics/verify_statistics.py
```

Our revision environment was Linux, Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0, Matplotlib 3.10.8, mpmath 1.3.0 and g++ 14.2.0 with C++17. Numerical and graphics libraries can affect last digits and file hashes after regeneration. Check hashes against a fresh extraction. The plots can be rebuilt using python3 review/figures/render_figures.py, python3 review/figures/plot_controls.py and python3 review/plot_uncertainty.py once the corresponding inputs are present.

No new experiments were performed. The reading-error model is conditional on digitized observations and includes an illustrative discrepancy scale. The statistical calculations do not provide independent binary or four-stage validation. The [MIT License](../LICENSE) applies to the original project software and its documentation. See [citation and license scope](../README.md#citation-and-license).

## Regenerate the revised results

The commands below write files. Use a separate working copy. Run them from the repository root in the order shown. Package versions are recorded in [requirements.txt](../requirements.txt).

```sh
python3 -B review/convergence/run.py --workers 4
python3 -B review/convergence/analyze.py
python3 -B review/convergence/check_limits.py
python3 -B review/charging/run.py
python3 -B review/statistics/reproduce.py
python3 -B review/statistics/verify_statistics.py
python3 -B review/profiles/study.py
python3 -B review/profiles/refit.py
python3 -B review/profiles/alem_uncertainty.py
python3 -B review/profiles/reading_bounds.py
python3 -B review/profiles/summarize.py
python3 -B review/profiles/verify_profiles.py
python3 -B review/figures/render_figures.py
python3 -B review/figures/plot_controls.py
python3 -B review/plot_uncertainty.py
```

The first command integrates the 216 runs and records NPZ histories. The next command analyzes these saved outputs. The solver counts qualifying effluent at each accepted step. The original continuous exceedance in Section 5.4 and Figure A4 instead uses 18 stored CSV histories. See [Figure A4 inputs and regeneration](figures/README.md#figures-35-and-a4) for the replacement procedure. Figure 4 displays counts up to 0.995. All 101 raw thresholds are available, including the roundoff-sensitive endpoint at unity.
