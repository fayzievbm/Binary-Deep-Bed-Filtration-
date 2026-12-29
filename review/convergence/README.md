# Full-duration binary simulations

Use a clean extraction, starting in the research directory. To inspect the distributed results without running the time integrator, skip the first command. Recalculation replaces the local output. The --resume option skips saved files, so use it only to resume an interrupted run of this same design.

```sh
python3 -B review/convergence/run.py --workers 4
python3 -B review/convergence/analyze.py
python3 -B review/convergence/check_limits.py
```

The first command compiles refinement.cpp with g++ -std=c++17 -O3 -ffp-contract=off -fPIC -shared on Linux and writes one NPZ file per case, cell count and step cap. No compiled binaries are required in the distribution. The independent local endpoint checks use the original Python source map. Their reference output is in limits.txt.

## Model and protocol

The kernel specializes analysis/numerics/solver.py to the static-rate cases of Sections 5.1, 5.2, 5.4 and 5.5. Clean-bed porosity is 0.35. Both static coefficients equal one, both dynamic coefficients vanish, and the two density-independent deposit porosities are 0.5 and 0.3. The two charging multipliers are 0.5. Thresholds are (0.001, 0.0002) then (0.004, 0.001), with capacities (0.02, 0.004). The original upwind transport, frozen-concentration event step, algebraic permeability and viscosity, equal and opposite transfer, and constant pressure drop or Darcy flux of 10 are retained. This specialization is unsuitable for other parameter sets without further implementation and tests.

- Four abrupt-start baselines run through t* = 0.8 with inlet (0.05, 0.01). Linear and multistage laws run under each control.
- Eight N = 14 quality runs also include capped linear and charging-then-linear laws. The dimensionless work integrates pressure drop times flux in original time. The qualifying-volume counter tests the pre-step outlet ratio against each threshold plus 1e-14. It credits only the part of an accepted interval after N = 1. The continuous exceedance calculation uses saved samples spaced by 0.02 PV and the original intersection algorithm.
- Four pressure-controlled histories have low inlet (0.002, 0.0005) or high (0.006, 0.0015) independently for each species before t* = 2, then share the low feed until t* = 10. Letters in file names identify the preconditioning feed in species order.

The controller respects CFL 0.8, an attachment bound, target output times or throughputs, and an optional dimensionless step cap. Files ending in dt0 have no additional restrictive cap. Other dt suffixes are in millionths. The step size can decrease to align to a target. These are cap sequences, not exactly constant time increments.

## Output conventions

- Each runs/*.npz has keys history, columns, final, good, theta, scenario, cells, dt_cap_micro. Columns gives the history order. The final array is [mobile or deposit, species, cell]. B1 and B2 in histories are mean deposits, I1 and I2 are the total normalized particle inventories. The final good vector contains all 101 thresholds from 0.5 to 1 at intervals of 0.005 for the quality cases. It is zero-filled in other protocols and should be ignored there.
- runs.csv records endpoint measures and entire-run extrema. The good80, good90 and good95 columns are the step counts. The interp columns instead count the qualifying part of the sampled interpolant. The X columns integrate the corresponding normalized exceedance. The suffix is the threshold in percent. The hydraulic response is flux for pressure control or pressure drop for flux control.
- trajectory_differences.csv uses the common saved coordinate t* or N, and averages pairs of fine cells before differencing final states. The full-curve count column includes the ill-conditioned threshold of unity. quality_curves.csv contains the raw counters.
- benchmarks.csv compares to 4 original 320-cell baselines, 8 original 160-cell controls, and 4 original 160-cell histories. Maximum discrepancies use time, outlets, hydraulics and inventories, the four final fields and the final threshold curves. Floating duplicates of two observation times in the stored history CSV are collapsed.
- observed_order.csv uses CFL (160, 320, 640, 1280), space (same grids at cap 16), time (320 cells at caps 64, 32, 16, 8), space_fine (320, 640, 1280, 2560 at cap 8) and time_fine (1280 cells at caps 16, 8, 4, 2). Only quality runs include the last two. Q1 to Q4 go from coarse to fine. For successive signed changes x, y, z, the two local orders are log2|x/y| and log2|y/z|. Where the four levels are monotone, all increments are at least 1e-10 in magnitude and shrinking, and the two orders differ by at most 0.25, add z/(2^p_last - 1) to Q4. Retain the absolute correction separately. The descriptive screen cannot guarantee asymptotic behavior. In particular low observed orders can magnify the final change several times.

At a saturated outlet the threshold of exactly one is especially vulnerable to floating-point deviations. Use it for diagnosis only. The two final fine-series estimates hold the other discretization fixed and can differ. The count ranking at 0.95 and the reversal at 0.90 under constant flux concern only the specified runs. Neither a quality standard nor an experimentally validated treatment capacity follows.
