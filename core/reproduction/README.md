# Eye and head motion under changes to a playback delay

All commands are offline. Only the public workflow requires data. No engine, GPU, external service or precomputed motion is required. The scripts must run with Python assertions enabled.

## Setup and quick start

Use CPython 3.11 with the packages in requirements.txt. The tested versions are Python 3.11.13, NumPy 2.2.0 and SciPy 1.15.3 on x86-64 Linux. Install them independently in your own environment. Run these commands in the directory containing run.py. Use a new output directory on each run. The package does not assign a license to the code.

```sh
sha256sum -c CONTENTS.sha256
python -B run.py ramps --out toy
python -B check.py ramps toy
python -B run.py public --data DATA --jobs 6 --out analysis
python -B check.py public analysis
```

The first command checks the source files and reference digests. Skip it if your system does not have sha256sum, or check those SHA-256 values with another tool. The two run.py commands never import check.py and never read expected.json. The public run uses six processes in this example and one numerical thread per process. The default is one worker. The full check compares semantic digests of the reconstructed decisions and exact values. Floating projection and library versions can affect binary64 inputs and therefore the exact rational digests. A mismatch should be investigated and reported even if a count agrees.

## Public files

Colin Rubow, Chia-Hsuan Tsai, Haohan Zhang and Daniel S. Brown. EyeTrackingVRDataset, version 5. https://doi.org/10.6084/m9.figshare.25749378.v5. The data have a Creative Commons Attribution 4.0 license at https://creativecommons.org/licenses/by/4.0/. This work projects the direction vectors to horizontal angles, resamples them, selects windows and simulates changes in head timing. It does not imply endorsement by the data authors.

Obtain only the files in public_files.csv from the cited release. Place the 75 RapidVisualSearch CSV trials and Readme.txt directly inside DATA. Each file can use its published name, the decimal file ID alone, or the ID followed by the original extension. Supply one name per ID. The manifest gives the published MD5, the byte length, the file ID, the URL and the required SHA-256. The program validates length and SHA-256 and never downloads anything. The numeric User labels are public file identifiers.

For a quick exact check on a single selected window, run the next command. The screen and the fixed-delay comparison still cover all trials. The exact stage only processes the requested key. Do not compare this result to the full reference digest.

```sh
python -B run.py public --data DATA --key D01_0_04 --out one
```

## Procedure and interpretation

* projection.py retains the first valid sample at duplicated timestamps. It uses atan2(x,z), unwraps valid horizontal angles within each window, aligns the two eye branches, interpolates them and averages the eyes. Head yaw is relative to the start of the window. World yaw is their sum. Incomplete tails are excluded. Each complete second uses 26 knots spaced 40 ms apart, including both ends. A missing, invalid or yaw-singular source sample or a gap over 25 ms invalidates a window. The head angle and step limits are 30 and 2.88 degrees. The eye limits are 22 and 9.6 degrees. This screen and the 80 ms comparison use tolerance 1e-8.
* The development labels D01 through D05 correspond to the first five published subject numbers. H01 through H20 follow in ascending order. A key appends the zero-based trial and second. The two-step comparison keeps both endpoints. A_fail marks failure of the unmodified world reference after the head is delayed by 80 ms. B is the minimum maximum correction for the delayed track. C requires the same world path to fit both original and delayed tracks. An empty cost records a hard conflict. B2 and C2 indicate feasibility at 2 degrees. repair2 counts a failure repaired by B at this cap.
* reader.py chooses up to the first ten eligible windows per trial in chronological order. Each stored binary64 value is converted exactly to a fraction before evaluating continuous delays. pointwise.py and columns.py compute the feasible domains, all error segments and one complete shared event construction. reference_pairs.py independently checks each cell by all-pairs elimination. All segment boundaries are retained. No optional knot deletion is applied.
* For an integer cell k, u=d-k. Each playback unit and delay unit equals 40 ms. g is the reference world angle and h the original head angle. The delayed head is h(t-d) with constant extension at the ends. The two end values of world angle are locked. The local angle bound is 22 degrees and the speed limit is 48/5 degrees per unit. R(d) is minimum peak error. The allowable error is the smaller of 2 degrees and R(d)+delta. The allowances are 0 and 2 degrees.
* M minimizes drift at a fixed physical playback time using a common fractional mesh, difference constraints and a cycle certificate. E optimizes event values on the original delay partition. Ep denotes E+ with delay columns refined to the mesh. K evaluates the original full construction only at zero allowance. All three event paths use the signed endpoint derivatives, including collapsed intervals. The zero-cost identity branch verifies feasibility over the component. Separate components are never joined. Each method takes its own maximum over components before window-level subtraction.
* HiGHS dual simplex uses feasibility tolerances of 1e-9. Rational witnesses authorize strict comparisons. A numerical positive requires a certified lower difference above 1e-7 degree per delay unit. A tie at this threshold can still be a rational difference. Results with a remaining interval are retained. The optional quick check does not replace the full run.

## Files produced

The offline examples use only artificial.json. a_cases.csv gives R, M, E and the prescribed extra playback key results. The other files expose the linear programs, cycles, controls, triangles and partial derivatives. Use the separate checker to compare the five rows.

For public data, trials.csv describes trial coverage. screen.csv contains each complete second and its reasons for exclusion. fixed.csv and selection.csv contain the 80 ms comparison and the ordered selection. cells.csv describes hard and capped domains. segments.csv contains exact endpoints, error values, slopes and intercepts. columns.csv lists shared column hashes and bounds. components.csv and drift.csv contain the component and window results. Fields ending in _lo and _hi are lower and upper bounds. Fields ending in _exact and _test are rational and thresholded decisions. Drift is measured in degrees per 40 ms of delay. R_slope is the maximum absolute slope of R. bounds.jsonl contains lower bounds, cycles and sparse multipliers. status.json and failures.json record coverage and failures. The canonical reference hashes are in expected.json, with their construction in check.py. Keep generated study outputs local.

## Optional C++ illustration

baseline.hpp and build_table.hpp contain the direct and tabulated double-precision kernels. Build the example with a C++17 compiler on the same machine. The input flag below creates one local file containing human angles. Do not share that file. It is never created by default.

```sh
g++ -std=c++17 -O3 -fno-fast-math -ffp-contract=off example.cpp -o example
python -B run.py public --data DATA --key D01_0_04 --out demo --emit-example
./example < demo/example.txt
```

Rows give delay, direct minimum error and tabulated minimum error at each feasible piece midpoint. This optional example has no timer. The exact Python pipeline determines the study decisions. The package covers the specified horizontal problem and the two constructed turns. It omits character-specific playback, secondary coordinate comparisons, timing studies and any claim about perception.
