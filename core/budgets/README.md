# Two error budgets on the original delay interval

This add-on treats the entire original connected interval as the coverage requirement. Changing the error budgets never trims it. Results on the public source are within-sample checks of an analytical prediction. They do not set a perceptual threshold.

## Reproduction

Use Linux, CPython 3.11 with assertions enabled, NumPy 2.2.0 and SciPy 1.15.3. Verify the CONTENTS.sha256 files. Place reproduction, spread, budgets, DATA and an empty work directory side by side. Provide the original reproduction/analysis, spread/result and the component table of the companion common-curve analysis as common.csv. The last file enters only after the exact and independent numerical outputs are sealed.

* Reproduction archive SHA-256 is 4615cdd39196e06eb3091c3ff97cadd73ead9632f040f43dc971fc8f53a4c914.
* Spread archive SHA-256 is 44903f0e914979d6dad569e997c014eee2e7a6be487679d7259f174e02b04c71.
* The public source is EyeTrackingVRDataset v5, https://doi.org/10.6084/m9.figshare.25749378.v5, licensed under https://creativecommons.org/licenses/by/4.0/. Use the companion for attribution, file identifiers, digests, the original projection and sample definition. No data files are redistributed here.
* For the optional common-curve check, common.csv needs the original ordered columns named seq, split, person, key, component, start, end, Rmin, Rmax, hard and D. Values use the original fractions. The provider's full component table is accepted. The exact and numerical commands do not read it.

From budgets run the following. The first Python command is self-contained and needs no data directory. Use fresh output folders. Keep vault and witnesses private. The former holds input-derived grids for the LP, the latter the exact envelopes and constructed angles. Never include these folders in a public package.

```sh
sha256sum -c CONTENTS.sha256
python -B example.py --out ../work/toy
python -B investigate.py --package ../reproduction --spread ../spread --data ../DATA --analysis ../reproduction/analysis --widths ../spread/result --out ../work/measure --vault ../work/vault --witnesses ../work/witnesses
python -B linear.py --vault ../work/vault --out ../work/linear
python -B compare.py --measure ../work/measure --vault ../work/vault --linear ../work/linear --witnesses ../work/witnesses --common ../common.csv --out ../work/checked
python -B summaries.py --checked ../work/checked --out ../work/tables
```

For an interrupted investigation with no final seals, the --resume flag on investigate.py preserves and verifies intact component records against the same source manifests. An incomplete record requires inspection. Do not run another full study to repair just one failed step.

## Criterion

One playback or delay unit is 40 ms. B is the absolute angular error cap. The second budget, delta, permits that much excess over the pointwise best peak R(d). Both are nonnegative degrees. The rate S is in degrees per delay unit. The row range W is in degrees. The local eye angle is limited to 22 degrees, with speed 48/5 degrees per playback unit and both ends pinned.

The column-independent point bounds fall into three families. The hard family intersects local feasibility with endpoint locks. The other two are centered on the reference with initial radii zero and R. The radii are enlarged by p=(0,B,delta). With rate and range fixed, propagate each family of upper bounds through the graph without any point anchor. The resulting label U_k at a vertex is the tightest bound reachable from that family. The largest candidate vector is the pointwise minimum of U_k+p_k. It satisfies all edges. Every lower bound is respected precisely when p_k+p_l is at least D_kl for every ordered pair, where D_kl is the largest lower_l minus U_k.

A hard conflict is separate. Otherwise b=max(0,D_01,D_10,D_11/2), e=max(0,D_02,D_20,D_22/2), and c=max(0,D_12,D_21). The feasible set is B >= b, delta >= e and B+delta >= c. The additional mixed term is q=max(0,c-b-e). The least sum of budgets is max(c,b+e). At B=2 the least excess is max(e,c-2) if b <= 2.

For a playback step with head changes h_j and local speed allowance v, the scans require max(h_j)-min(h_j) <= 2v. The interval from max(h_j)-v to min(h_j)+v gives a potential increment making time edges nonnegative. Delay-only costs are identical on all rows. A path that reverses playback direction can replace its excursion by delay edges on one row. This yields the forward and backward scans. The independent check also requires every computed label to be attainable by tight links from an upper bound. Violations of the scan condition remain unresolved. On a zero-error component the supplied reference meets all bounds at zero budgets and the locked endpoint attains each lower bound of zero.

All vertices, playback steps and delay links are checked. Every row range is measured directly. On the positive-diagonal mesh, reference, shifted head and R are affine on each triangle. Both caps are separate affine inequalities. The row range at an intermediate playback time is bounded by the same convex combination of its two endpoint row ranges. Thus no intermediate time or delay is dropped.

## Tests and reporting

The synthetic case uses the complete interval [0,2]. The overlap of a linear head ramp and a reference ramp supplies a lower bound on R. A separate residual table attains the cap on every triangle. The proposed front is checked at both endpoints. Affinity of its entries and convexity of every constraint cover the intervening segment. A corner is tested for infeasibility separately. The exact calculation, construction, five LP checks and discrepancies are retained in toy.

For each original component use half the original rate and half the original width. Two checks use the original limits and two zero limits. The exact stage records the strongest paths for all nine ordered pairs, verifies upper envelopes and checks witnesses for both frontier endpoints and the fixed cap when feasible. Paths contain indices and edge kinds. Scores and digests can be shared separately from the angle vectors.

The independent sparse LP uses signed residuals as its variables, both directions of every playback and adjacent delay edge, every pair of columns on each row, and separate nonnegative variables B and delta. It never loads envelopes or the common-curve results. It minimises each budget freely, then their sum, then delta at fixed B. Only numerical failure triggers the alternative LP solver. All attempts remain in linear.json. Differences above 1e-7 degrees, infeasible cases and unresolved cases are retained. No samples are replaced.

Read checked/components.csv, checked/replay.csv, checked/independent.csv, checked/exceptions.json, tables/windows.csv and tables/groups.csv. Window budgets must work in all components, so take maxima of b, e and c separately before computing q or delta. A positive q in any component is also tabulated separately. Strict and tolerance classifications compare against zero and 1e-7 degrees respectively. They do not change the exact feasibility rule or the denominators. Summaries retain identity cases, the original splits, positive strata, failures and distinct-participant counts.
