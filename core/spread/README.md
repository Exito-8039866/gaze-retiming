# Angular spread at a fixed delay rate

This optional module measures the greatest angular difference needed between two settings of a delay slider at the same playback time. A common delay interval is treated on its own. The input S is each component's exact minimum rate from the companion analysis at zero extra error allowance. Both W and P have units of degrees. A playback or delay unit is 40 ms.

Use CPython 3.11 with the NumPy and SciPy versions specified by the companion reproduction directory. Keep assertions enabled. For the public command, obtain the same unmodified public input directory and first generate the companion analysis directory with the full public command. The SHA-256 of the companion archive is 4615cdd39196e06eb3091c3ff97cadd73ead9632f040f43dc971fc8f53a4c914. Extract it alongside this directory. From inside the spread directory, run the following commands with fresh output folders.

```sh
sha256sum -c CONTENTS.sha256
python -B measure.py ramp --out example
python -B measure.py public --package ../reproduction --data DATA --rates ../reproduction/analysis/components.csv --out result
```

DATA is the top directory of the source files, not a folder of solutions. The second input is the unmodified public components table written by the companion program. Its delta-zero rows supply ordered keys, interval checks and exact component rates; a window-level rate is inadmissible. Missing or inconsistent keys stop the command. Do not use incomplete output directories.

For the example, the constant error band is two degrees except for the endpoint locks. The reference is 4t plus a unit ramp at time 3. The delayed head is the sum of unit ramps starting at 1+d and 3+d. Delay runs from zero to one, its rate bound is one degree per unit and the local speed limit is four. The example output includes the analytic grid solution, per-row independent linear programs with the reference pinned, and a joint numerical check.

On the public inputs the wrapper calls the companion reader to reconstruct original segments. The solver works on their full common grid. If the range of head increments on an adjacent pair of rows exceeds twice the local speed bound times the step, the monotone scan is inapplicable and the solver stops. For fixed width the scan combines the two directional envelopes with an exact distance transform. Lower paths have slack c + k W. Each violated global minimum increases W to -c/k; a feasible final vector certifies attainment. The row lower bound P takes the maximum of individually attainable minimum row ranges. Window W and P are separate maxima over components, so their difference is distinguished from the maximum component difference.

Output paths.jsonl contains ordered lower-path indices, trial widths, charges and terminal slack. Each step stores a zero-based row and column followed by start, time, rate or width. The upper witness and the row profile are represented by SHA-256 in components.csv. To inspect vectors locally call solve(grid) and keep the second return value private. The public wrapper uses the rational solver only. The optional numerical function program(grid) is provided separately.

The underlying exact solver and ordinary linear programs have been checked. The public command-line workflow of this add-on has not undergone a full separate reader reconstruction. It does not include recorded trajectories or precomputed answers. No license is assigned to this code.

Source data for the public workflow: Colin Rubow, Chia-Hsuan Tsai, Haohan Zhang and Daniel S. Brown, EyeTrackingVRDataset v5, https://doi.org/10.6084/m9.figshare.25749378.v5, CC BY 4.0, https://creativecommons.org/licenses/by/4.0/. Horizontal projection, resampling, screening and delay manipulation follow the companion package.
