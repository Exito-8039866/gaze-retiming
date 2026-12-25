# Gaze Retiming

**How far must a character's gaze move when you retime a head turn?**

[中文说明](README.zh-CN.md) · [Try the editor](#try-the-editor) · [Run the checks](#run-the-checks) · [Explore the solvers](#explore-the-solvers)

An animator has approved a look. The director asks for the head to turn one frame later at 25 fps. Even if both timings track the target as closely as possible, the character can look in two different directions at the same pause.

![At 120 ms, retiming the head from 40 to 80 ms changes independently optimal world yaw from 8.4 to 10.8 degrees. One shared world curve holds both at 9.6 degrees for a larger peak error.](assets/gaze.svg)

In this constructed shot, **both optimal fits have 1.2° peak error, yet their world gaze directions must differ by 2.4° at 120 ms**. Choosing another optimum cannot close the gap. At a 2° cap, the smallest possible gap is still 0.8°. A single world curve can eliminate the difference across the entire delay interval if the artist accepts a 2.4° peak error elsewhere in the shot.

Each line joins two head delays at the same playback instant. [Regenerate the chart](tests/draw.js).

<details>
<summary><strong>Why can’t a different optimum close the gap?</strong></summary>

The target moves 9.6° in each of two consecutive 40 ms steps. The eye speed limit permits exactly 9.6° per step. The head turns 2.4° against the target during the first step at one delay and the second step at the other. The tracking error must therefore drop by at least 2.4° during the affected step.

With a ±1.2° error budget, that drop can only go from +1.2° to −1.2°. The 120 ms pause lands at the end of the first step and the start of the second. The two errors must have opposite signs. With a 2° budget, the two readings still lie at least 0.4° on opposite sides of the target. The [full-interval construction](core/full_delay/README.md) attains both bounds.

</details>

## Try the editor

Download the repository with **Code → Download ZIP**, extract it and open [docs/interval.html](docs/interval.html) locally in a modern browser. The editor works offline. A GitHub file preview displays the source.

1. Pick **A delayed turn**. Leave the cap at 2° and the pause at 120 ms. Drag the head delay from 40 to 80 ms. Watch the separate fit move from 8.4° to 10.8°.
2. Click **Set cap to 2.4°**. Repeat the drag. World yaw stays at 9.6° while local eye yaw changes from 12° to 9.6°. Inspect the full shot before accepting the larger error.
3. Try **A hidden pin conflict**. The endpoints work, but a delay in between violates an eye limit. Narrow the interval or revise the pin. Raising the tracking cap cannot fix a hard constraint.

For your own shot, use the [CSV guide](docs/interval-guide.html) or start with the [single-delay editor](docs/shot.html). Export the decision and pose keys together. Keep inserted knots, use linear interpolation and check the imported rig for rounding or interpolation errors.

## What the algorithm guarantees

| Editing question | Computation |
| --- | --- |
| Can every delay meet the target budget? | Check all changes in event order, including interior delays. |
| Can one world curve work throughout? | Intersect the admissible slope and angle ranges. A feasible curve has zero drift across delays. |
| If the gaze must move, how sensitive must it be? | Align the playback and delay knots, triangulate the resulting grid and certify the minimum rate with a cycle ratio in the difference constraints. |
| How much of an existing preview must change? | On the fixed grid, first enforce the requested stability bounds, then minimize the largest angular edit. |

The **browser** tests uniform error budgets and exports shared curves. The **Python modules** address sensitivity, spread and repair. The model assumes a prescribed gaze target, unwrapped piecewise linear yaw, fixed eye centers and a uniform time shift of the head track. Camera projection, moving eye centers, vergence and nonlinear rig interpolation require separate checks.

### When is a repair worth inspecting?

In a separate analysis of **982** visual search and navigation windows, **16** needed repair under the tested stability constraints. At the minimum edit radius, optimizing the worst 40 ms change reduced it in **11 of 16** compared with the unmodified input. Root mean square tracking error increased in **all 16** relative to the input. Inspect that trade-off before changing a shot. These are geometric measurements. They do not establish viewer preference or time saved.

## Run the checks

From the extracted project root, use Python 3.11 or 3.12 with assertions enabled and Node.js 24. The editor itself needs neither runtime.

```sh
python -B tests/check_interval.py
node tests/draw.js --check
```

The first command generates **118 settings on 115 synthetic tracks** and checks the JavaScript decisions against an independent rational solver. It also verifies 472 export requests. Of 268 allowed files, 92 cross a strict bound after decimal rounding. The test checks that the editor flags these cases. The second command verifies the figure above.

For the numerical examples, install the pinned packages in a fresh Python environment. Use a new output directory for each run.

```sh
python -m pip install -r requirements.txt
python -B tests/repairs.py
cd core/reproduction
python -B run.py ramps --out toy
python -B check.py ramps toy
```

Expect a verified repair on a small grid and `MATCH ramps` for the two constructed turns. [The repair test](tests/repairs.py) runs six adapted objectives on identical constraints. It checks feasibility and the lower bound on the edit. A single fixture cannot rank these methods on recorded motion.

## Explore the solvers

| Path | Start here for |
| --- | --- |
| [core/reproduction](core/reproduction/README.md) | Event ordering, aligned mesh, sensitivity certificates, Python reference and C++ example |
| [core/full_delay](core/full_delay/README.md) · [core/budgets](core/budgets/README.md) | Full-interval example and error budgets |
| [core/choices](core/choices/README.md) · [core/spread](core/spread/README.md) | Preview selection and minimum spread at a fixed rate |
| [core/preserve](core/preserve/README.md) · [core/step](core/step/README.md) | Minimum uniform edit and worst 40 ms displacement |
| [baselines](baselines/METHODS.md) · [objectives](objectives/README.md) | Priority, weighted least squares, lower envelope, Laplacian, lexicographic and network lasso repairs |

### Data and scope

The quick checks generate their own inputs. The optional visual search workflow uses [EyeTrackingVRDataset v5](https://doi.org/10.6084/m9.figshare.25749378.v5) by Rubow, Tsai, Zhang and Brown. See [file IDs and checksums](core/reproduction/public_files.csv) and [acquisition instructions](core/reproduction/README.md#public-files). Data licensing is separate from code licensing.

This source release excludes recordings, participant responses, private intermediate data and character assets. Some study scripts require intermediate files described in their module notes. The synthetic checks exercise the algorithms independently of those files and do not regenerate the 982-window analysis. No software license has been selected for this release.
