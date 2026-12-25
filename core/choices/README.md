# Seven selection rules at the same pointwise error

These are within-problem rules and ablations. They use the same triangles, playback rows, delay columns and pointwise optimal peak error. They are not reconstructions of published systems. The comparison is secondary analysis of the same sample. It measures neither user behaviour nor perceptual benefit.

## Dependencies

Use CPython 3.11 with assertions enabled and the companion requirements (NumPy 2.2.0 and SciPy 1.15.3). The synthetic command needs only Python and the spread module. Verify each archive and its CONTENTS.sha256. Place the three unpacked folders reproduction, spread and choices beside DATA and an empty work directory. Use the existing companion analysis output under reproduction/analysis and the matching fixed-rate output under spread/result. No old numerical search is needed.

* Reproduction archive SHA-256 is 4615cdd39196e06eb3091c3ff97cadd73ead9632f040f43dc971fc8f53a4c914.
* Spread archive SHA-256 is 44903f0e914979d6dad569e997c014eee2e7a6be487679d7259f174e02b04c71.
* Public source is EyeTrackingVRDataset v5, https://doi.org/10.6084/m9.figshare.25749378.v5, licensed under https://creativecommons.org/licenses/by/4.0/. The reproduction companion gives attribution, projection, selection and the per-file manifest. Obtain the original files separately. This folder contains no trajectories or reference outputs.

Run these commands from choices. Use a fresh output location for each stage. Keep the vault private. It contains input-derived angles and optimisation vectors.

```sh
sha256sum -c CONTENTS.sha256
python -B selftest.py --spread ../spread
python -B select_rules.py --package ../reproduction --spread ../spread --data ../DATA --analysis ../reproduction/analysis --widths ../spread/result --vault ../work/vault
python -B review.py --vault ../work/vault --analysis ../reproduction/analysis --widths ../spread/result --out ../work/checked
python -B tables.py --checked ../work/checked --out ../work/tables
```

Append --resume only to the selection command after interruption. It verifies source hashes and skips intact signed-off components. It refuses to overwrite an incomplete component or a fully sealed vault. Preserve any failed output for diagnosis.

## Frozen problem

One time or delay unit is 40 ms. The local eye limit is 22 degrees and the playback speed limit is 48/5 degrees per time unit. Both endpoints are pinned. The absolute world error budget is 2 degrees, with zero excess over R(d). Each component uses the full original common-fraction axes. The positive diagonal splits each rectangle. Reference, shifted head and R are affine per triangle. Vertical and horizontal edges therefore suffice to certify the partial derivatives. The attained column peak is checked against R. The affine cap and the pointwise lower bound represented by R give equality at all intermediate delays as well.

S is the largest absolute horizontal world-angle slope in degrees per delay unit. W is the largest within-row range of world angles in degrees. At fixed playback time, extrema across the entire triangulated strip also obey the row bound. Each value is a convex combination from the two adjacent rows with the same total weight on either row for every delay. The range is thus bounded by the larger row range. Different connected components never share a difference constraint.

## Methods

Each column is a chain of local angles with boxes, adjacent step limits and target equal to reference minus head. F finds reachable suffix intervals and clips the target in chronological order. B reverses time. M averages the two pointwise extreme feasible chains. FB averages F and B. Q minimises one half the sum of squared local deviations weighted by elapsed time using trapezoidal endpoint weights.

For Q the strictly convex prefix loss is represented by its piecewise affine one-sided derivatives. The next transition minimises the previous loss on a moving interval. The optimum is the earlier minimiser clipped into that interval. Shift the two side derivatives, insert zero between them and add the new quadratic derivative. Keep any jump at a join and treat a singleton domain separately. Backtracking is exact. A rational working-set projection is the sole fallback. Each connected block of tight edges moves by one common shift, unless a box fixes it. Unverified columns remain unresolved.

For a second certificate, let a be signed upper-minus-lower box reactions and b signed forward-minus-backward step reactions. Flow intervals propagate all compatible reactions along the path. Stationarity is w_i(y_i-f_i)+a_i+b_(i-1)-b_i=0, with zero exterior links. An independent check verifies every sign, complementarity, primal inequality and equality of primal and dual objectives using fractions. Records with zero residuals passed exact checks. Missing fields are unverified. The digest columns identify the private witnesses without distributing them.

S-only averages the two extremal solutions at the sealed minimum S with no width cap. SW uses the greatest witness at the sealed minimum S and its sealed minimum W. Only fixed-limit propagation is called. The independent check traces tight links from point bounds, computes actual S and W, verifies both profile and solution digests and reports contradictions. S-only is a single deterministic selection at that rate.

## Tables

Read checked/components.csv, checked/q_certificates.csv, checked/short_steps.csv and checked/exceptions.json first. The short-step flag marks a gap below 1e-7 in either grid coordinate for review. All gaps use exact arithmetic regardless of this flag. Tables include every component and window, every method, both original splits and the positive subset. The full denominators and unknown counts stay visible. No averaging across a gap is permitted. For each method take separate maxima of S and W within each window.

In tables/primary.csv the main contrasts are Q versus SW on S and S-only versus SW on W. All signs are method minus SW. Smaller wins. Exact ties use rational equality. A tolerance tie includes either boundary of [-1e-7,1e-7] in the appropriate unit. The paired rows retain losses on S accompanied by gains on W. Summaries use medians, nearest-rank 95th percentiles and maxima of the signed paired differences. The paired and unpaired denominators can differ if a method is unresolved. Participant counts are distinct within each category and need not add across categories.
