# Additional charging case for Appendix A.2

Run `python3 -B review/charging/run.py` from the research root after extracting the archive. The script writes all outputs into this directory. It reads the three reference deposit values at t* = 0.03 from numerics/summary.json and runs the original numerics/solver.py with 320 cells, pressure drop 10 and the original time horizon t* = 0.8.

Only the type-1 charging multiplier changes from 0.5 to 0.179363, the rounded value from the revised single-component Gitis fit. The type-2 multiplier remains 0.5. All other inputs retain the original binary baseline values. This calculation tests sensitivity to a lower charging multiplier. It does not transfer the Gitis material parameters as a set or constitute a calibration to binary observations.

The file summary.json records the parameters, numerical diagnostics and comparison. The CSV contains the full recorded history. The NPZ contains the final state and the same snapshot times and variable order as the baseline in numerics/.
