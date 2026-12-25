# Independent replay of study 38 tables

## Scope and invocation

The replay takes three de-identified CSV files. It uses only scalar scores, study-local identifiers, status flags, digests and the supplied lexicographic comparisons. It requires no trajectory files, optimization code, network service or server account. Use the recorded Python 3.11 and NumPy environment for byte comparison. The quantile API requires NumPy 1.22 or newer.

With `INPUT` and `REPORT` denoting existing directories, the first command writes the tables. The second command checks an existing delivery without changing it. A reviewer can run just the second command.

```sh
python3.11 -B report38.py INPUT REPORT
python3.11 -B report38.py INPUT REPORT --verify
```

The check regenerates all 26 files in temporary storage, compares every SHA-256 digest with the corresponding file in REPORT, and exits with an error for a missing or different file. The input digests appear in `summary.json`. Compare the supplied manifest separately to identify changes to the replay program or inputs. The replay assumes trusted, bounded-size study files. Python's decimal integer digit limit is disabled and the CSV field limit is raised to accommodate large rational numerators and denominators.

## Input and checks

- `components.csv` contains one row per source, window key, component and method. `windows.csv` has one row per source, key and method. Method identifiers in display order are Q, P, R, Gleicher, K, L, Lex, N. R denotes the forward Ruttkay adaptation. Q is the original input. Q provides a diagnostic comparison even on windows where it violates the common constraints.
- `lex_compare.csv` contains one row for each unit, source, key, component and comparator other than P. The component field is empty for windows. The table carries strict and tolerance classifications and the first differing rank and values when applicable. The server compares all sorted absolute corrections, merging all components in a window. The strict order uses the first difference. The tolerance pass skips entries differing by at most 10⁻⁷ degrees. A later rank can decide the tolerance result. This replay checks supplied strict directions against the first differing values and the available profile digests. The complete profiles, solver witnesses and trajectories stay on the server. Independent verification of hidden rank order, feasibility and solver optimality requires the separate server checks.
- The replay requires a complete method grid including explicit records for failed solutions. It checks group flags, participant linkage, partition counts, shared grid metadata and component-to-window aggregation. The search source has 700 windows, 701 components, 132 development and 568 holdout windows, 83 positives and 12 requiring repair. The navigation source has 282 windows and components, 28 positives and four requiring repair. Only the first part of the two-component window requires repair. For G, 700 search and 281 navigation windows contain a full 40 ms step. Every missing span is marked `not_applicable`.
- A verified record has passed the server checks appropriate to its role. For Q this covers score evaluation, including the measurement of constraint violations. An exact record carries an exact certificate. Failures are retained in the denominator under `unresolved`. Coverage reports hard feasibility among records evaluated under the given rule. Infeasible Q comparisons do not establish the performance of a feasible repair.

## Definitions and arithmetic

The maximum absolute edit is `eta`. The largest same-pause change for a 40 ms delay step is `G`. Actual slope S uses degrees per 40 ms, and range W uses degrees. The window score for each of these four quantities is the maximum across eligible components. The replay checks maximum eye magnitude and speed against 22 degrees and 9.6 degrees per 40 ms, respectively. The positive parts of excess appear as `eye_excess` and `speed_excess`. The hard residual uses the maximum of independently checked component residuals. A disconnected window never contributes a cross-gap comparison.

The replay reconstructs `change_RMS` as the square root of the area-lumped squared edit objective divided by area. It reconstructs `target_RMSE` from the integrated squared tracking error divided by area. Both are in degrees. The stored `weighted_mse` and `target_mse` must match these ratios exactly. Area, integrals and objectives add across components. L_loss and N_loss use squared degrees. The network penalty is fusion = TV / 100 in the chosen degree units. The replay checks N_loss = node_loss + fusion. The ordinal lexicographic criterion has no scalar delta.

Every paired row compares P on the left with the stated comparator on the right. A negative delta means a smaller P score. The strict rule uses exact rational ordering on pairs with two verified exact records. The tolerance rule compares verified pairs, including certified pairs, with an absolute band of 10⁻⁷ in the units of the reported column. This band is descriptive for squared and integrated objectives. It has no perceptual interpretation. The two counts have separate denominators whenever numerical-only results occur. `numerical_only` counts the included pairs or records that have numerical verification alone. Tolerance ties retain their observed deltas.

For squared values a and b, the RMS tolerance test checks whether r = |a − b| − ε² is nonpositive or r² ≤ 4ε² min(a,b). It uses rational operations. The displayed RMS difference uses (a − b)/(√a + √b) for unequal inputs, avoiding cancellation at near ties. Other scalar differences are subtracted as rationals before conversion. Tables use 70 significant decimal digits for scalar conversion, square roots and descriptive arithmetic. An unverified candidate may retain provisional scores for diagnosis. No provisional score enters a verified distribution. The reported decimal precision describes arithmetic only.

## Reading the files

The following suffixes apply to both `window_` and `component_` tables.

| CSV suffix | Contents |
| --- | --- |
| paired | All P-versus-comparator scalar differences and ordinal comparisons |
| nonzero_differences | All nonzero observed scalar differences plus strict ordinal differences |
| tolerance_changes | Any classification change between the two rules |
| need_repair | All input score records in the repair subset |
| need_repair_paired | Every paired comparison in that subset |
| same_surface | Equality of supplied solution and ranked-edit digests when present |
| groups | All paired counts and signed difference distributions by source, split and subset |
| primary | All-source-split rows for each source and its six repair comparators |
| examples | Largest absolute difference in each observed direction, or first ordinal example |
| coverage | Verification, feasibility, edits, shortcuts and excess counts |
| distributions | Verified scalar scores for every method |
| sizes | Grid sizes and peak reference error by group |

The `pooled` split includes all search windows. The `dev` and `holdout` splits partition that source. Navigation uses `external`. Every populated subset is reported separately. Positive and repair flags refer to the unit currently tabulated. The subsets can overlap. Participant counts are distinct within each cell and may overlap across cells. Scalar summaries include ties and use signed P-minus-comparator differences. Medians average the middle pair for even sizes. Q1, Q3 and P95 use one-based nearest ranks ceil(p n). Maximum absolute difference is reported separately from the signed maximum. Equal extrema use the first row in input order.

## Paired bootstrap

`window_bootstrap.csv` covers each full source, both rules and four metrics (eta, G, tracking RMSE and edit RMS). The point estimate is the mean observed signed difference among comparable windows. Under each rule the tolerance band affects classification only. Differences are never set to zero for resampling. The resampling population contains every participant of that source sorted by the supplied local identifier. At the start of each source a NumPy PCG64 generator is initialized with 122238. For n participants the replay generates a 10000 by n array of independent uniform int64 indices in [0,n). Its SHA-256 digest uses little-endian row-major bytes. The same draws are shared across methods, rules and metrics within that source.

Each selected participant contributes every comparable window once per draw occurrence. The sampled sum divided by the sampled count gives a window-weighted mean. An unavailable G contributes neither numerator nor denominator. Replicates with no comparable observations are omitted and their count can be recovered from draws minus usable_draws. Resampling uses binary64 cluster sums and NumPy linear quantiles at 0.025 and 0.975. The reported intervals describe the selected data under participant resampling. The small repair subsets are reported case by case. The procedure makes no claims about viewers, task success or artist time.
