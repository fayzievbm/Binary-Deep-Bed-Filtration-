# Reproducing Figures 2–5, 7, 8, 10 and A4

## Figures 2, 7, 8 and 10

Run the following command from the research directory containing `review/` and `numerics/`. Use Python 3 with NumPy and Matplotlib as listed in `requirements.txt`.

```sh
python review/figures/render_figures.py
```

The script reads saved results and writes the four PNG and PDF pairs plus `plot_inputs.json` in this directory. It does not run the solver or refit the models. The manifest lists each input path relative to the research directory with its SHA-256 digest. The manifest has 40 entries. The four revised inputs are the Figure 8 curves, the updated Gitis profile and the two singular-value tables. The remaining 36 inputs are the archived solver outputs and observations. Keep the research directory structure intact when rerunning the script.

| Figure | PNG dimensions at 300 dpi | Source |
| --- | --- | --- |
| 2 | 2700 × 1800 | `numerics/linear.csv` and `numerics/multistage.csv` |
| 7 | 2760 × 1950 | `strengthening/robustness/results/` |
| 8 | 2700 × 1080 | `validation/gitis/` and `review/statistics/results/` |
| 10 | 2700 × 2010 | `review/profiles/` and `strengthening/identifiability/` |

The corresponding single-page PDFs preserve vector lines, symbols and embedded fonts.

## Reading the panels

**Figure 2.** The 320-cell runs use a fixed dimensionless pressure drop of 10 through t* = 0.8. Panels (a) and (b) divide the outlet concentrations by 0.05 and 0.01, respectively. Panel (c) shows the dimensionless Darcy flux U*. Panel (d) sums the two integrated retained inventories.

**Figure 7.** The relative halfwidth is f = δᵢ/Tᵢ, where T₁ = 0.004 and T₂ = 0.001. Solid blue and dashed orange lines follow the stable and unstable local roots. At zero width, open diamonds mark the repelling interfaces. The selected sharp source is negative at each interface, so the smooth unstable branch contains only positive widths. Black points and dotted guides locate the separately computed mergers at 0.52186 and 0.52998. Open circles show the mean final deposits from the four 160-cell histories at each of seven widths. Coincident values overlap. Panels (c) and (d) shade the initial interval through t* = 2.

**Figure 8.** The 27 digitized Gitis observations include nine calibration symbols at 0.82 m and nine spatial holdouts at each deeper location in the same run. Symbol bars represent the digitization envelopes of ±0.03576 h and ±0.001538 in normalized response. These can be smaller than the symbol diameter. The dashed blue curve uses the revised linear calibration with a stable source update near zero detachment. The solid curve uses the lower-SSE multistage refit of the nine shallow symbols. The script verifies the archived times and depths for all 900 plotted records and checks that both series have been updated.

**Figure 10.** Panel (a) shows relative singular values for each central-difference step in log coordinates. Blue circles, orange squares and green triangles denote 0.02, 0.01 and 0.005, respectively. Horizontal offsets separate the marks. Each data set and step uses its own largest singular value as the denominator. Gitis uses three parameters and 160 cells. Alem uses attachment and capacity with 120 cells. The screen does not establish convergence of the sensitivities or a stable numerical rank. Panel (b) uses the Gitis profiles on 160 cells after six least-squares starts, a 144-point screen and two derivative-free refinements per threshold. The two highest levels include an additional grid screen and a third refinement. The dotted line marks the refitted Gitis threshold. Panels (c) and (d) show the original Alem profiles. The capacity axis in (c) is logarithmic. The detachment axis in (d) is linear from zero to 10⁻⁷ and logarithmic above that value. These profiles alone do not provide confidence limits.

## Figures 3–5 and A4

From the research directory run the following command in a working copy.

```sh
python3 review/figures/plot_controls.py
```

This second script produces four PNG and PDF pairs and records 24 SHA-256 input digests in controls_inputs.json. It reads stored trajectories, counters and summary files. It does not run the integrator. In a clean extraction the 24 digests match the original snapshot.

* Figure 3 uses pure dynamic trajectories through six pore volumes on 320 cells for panels (a) and (d). Panel (b) compares 80, 160 and 320 cells. Panel (c) uses the 160-cell static-rate sweep.
* Figure 4 uses 160-cell controls through 14 pore volumes. Panels (c) and (d) use the stepwise qualifying-volume counters after the first pore volume. Each NPZ file retains all 101 thresholds, including unity. The figure ends at 0.995 because roundoff can move a saturated ratio across the cutoff at unity.
* Figure 5 uses all four 160-cell histories at constant pressure drop through dimensionless time 10. Shading indicates the first two time units. Some curves coincide.
* Figure A4 shows differences of integrated exceedance. It uses the 320-cell value and the range over 80, 160 and 320 cells. This continuous metric retains the endpoint at unity.

For Figure A4, the original postprocessor reads the 18 bundled trajectories in strengthening/robustness/quality/inputs/. To replace those histories, first run analysis/run_mode_controls.py and analysis/run_control_refinement.py in a separate working copy. Copy the 18 corresponding CSV files from analysis/mode_controls/ to the inputs directory, retaining the filenames. Run strengthening/robustness/quality/analyze_quality.py and then plot_controls.py. Recalculated graphics and hashes may differ by platform. Use a fresh extraction when checking the distributed hashes.
