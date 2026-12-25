# Minimum changes to an existing stable-preview input

This add-on reads the private intermediate of the companion selection-rule comparison. The baseline Q minimises the time-weighted squared error independently at each delay. SW is the stored greatest feasible solution at the optimal rate and range. S-only averages the two extremal solutions constrained by the rate alone. Mid averages the two extrema with both limits imposed. P is a nearest feasible preview to Q in the uniform norm. Multiple optima can exist.

## Reproduction

Use Linux, CPython 3.11 with assertions enabled, NumPy 2.2.0 and SciPy 1.15.3. Use one thread for numerical libraries. Verify both CONTENTS.sha256 manifests before running. Extract this archive and the companion choices archive side by side. Its expected SHA-256 is 726322719b55f9973a91b193f904f243e227d157dd5ca7caac56a3ff1fe78ffb.

The small graph tests require neither tracking data nor private vectors. The study requires the vault produced by the companion select_rules.py and the companion checked/components.csv and tables/windows.csv. To reconstruct those prerequisites independently, follow the companion instructions using the original public EyeTrackingVRDataset version 5, https://doi.org/10.6084/m9.figshare.25749378.v5 (CC BY 4.0, https://creativecommons.org/licenses/by/4.0/). See the upstream package for attribution and exact input hashes. Keep the original file order, fractions, columns, projection and selection. The study reported with this add-on used the sealed intermediate directly. No upstream measurement was rerun.

Place choices, preserve, vault and a new work directory side by side. Provide the two comparison tables at that level as components.csv and windows.csv only for the audit stage. From preserve run the following commands in order. Each stage requires a fresh destination. Stop if a construction or input check fails.

```sh
python -B artificial.py --choices ../choices --out ../work/toy
python -B study.py --choices ../choices --vault ../vault --out ../work/exact --private ../work/private
python -B plain.py --choices ../choices --vault ../vault --out ../work/linear
python -B audit.py --choices ../choices --vault ../vault --exact ../work/exact --private ../work/private --linear ../work/linear --components ../components.csv --windows ../windows.csv --out ../work/checked
python -B tables.py --choices ../choices --checked ../work/checked --out ../work/tables
```

Do not redistribute vault or work/private. The code-only archive contains no trajectories. Method and proof digests link the tabular records to the retained vectors. The exact and numerical commands cannot use the comparison tables as targets. The separate audit reconciles them only after both outputs are sealed.

## Derivation and checks

A delay unit is 40 ms. The two axes use the original rational grid and its positive diagonal. For each connected component, fix the rate S and range W at the stored optima. Use the original pointwise minimum peak errors, endpoint locks, 22 degree local angle bound and 48/5 degree playback step limit. All constraints on vertices have box form or differences x_v - x_u <= c. Each row has a minimum node with zero-cost incoming edges and outgoing edges of cost W. This gives the same width inequalities as every ordered pair of columns.

For each source vector f, let A(f) be the smallest source plus path cost to each vertex. C(f) is minus the same construction on reversed edges with sources -f. Reweighting by the stored feasible SW values allows nonnegative reduced costs even for signed physical edge costs. A width node uses the minimum value of its row. Reweighting does not affect minimisers because path potentials telescope. No source is placed on a width node. Every output label has a tight path to a genuine original source. The independent audit checks all four envelopes by forward and backward row scans under the head-increment condition.

The extrema are U=A(upper) and L=C(lower). Form the midpoint of A(Q) and C(Q) first, then clip it pointwise into [L,U]. All four envelopes obey the directed differences. These inequalities are closed under convex combination, componentwise minimum and componentwise maximum. The result P is feasible. Its distance is the maximum of zero, max(L-Q), max(Q-U) and half max(Q-A(Q)). The last term also equals half max(C(Q)-Q) by exchanging the endpoints of the maximising path. Each term supplies a lower bound. A(Q) <= Q <= C(Q) makes the midpoint error at most this maximum, and clipping preserves that bound. Each pair of fixed-grid triangles has the same affine interpolation weights, so the vertex maximum controls the continuous error. For fixed constraints, shifts in input of at most epsilon perturb each envelope by at most epsilon. Averaging and clipping into fixed bounds preserve that inequality. Every already feasible input is fixed.

The radius check uses a separate sparse linear program with signed differences from Q as variables. It includes all pairs of columns per row, both directions of adjacent rate and playback constraints and the pointwise limits. The numerical comparison uses a 1e-7 degree tolerance and retains every solver attempt. A conflicting radius cannot support an optimality claim. The four artificial graphs cover a pair conflict, an active lock, a feasible input and a negative directed edge. These graphs test the projection only.

## Report

The main comparisons use the maximum absolute change from Q. Take each method's maximum over components before subtraction. The one-step excursion G uses the largest absolute change on any row between two columns exactly one delay unit apart in the same component. The common fractional grid aligns all translated cells and diagonals on the overlap. A single-column overlap still admits a comparison. Shorter components are inapplicable. No values are taken across gaps.

For a triangle of area T with signed errors a, b and c, integrate squared error as T times (a^2+b^2+c^2+ab+bc+ca)/6. A separate check uses the mean of the three squared edge-midpoint values. Add the integrals and the areas before taking the square root of their ratio. For a fixed comparison, the signed difference is method minus reference. Exact RMSE ordering uses the squared quantities. An exact rational squaring test resolves both tolerance boundaries, supplemented by 100-digit decimal root differences.

Read checked/audit.json, checked/issues.json, checked/independent.csv and exact/proofs.jsonl before using the tables. The main tables are tables/primary.csv, tables/groups.csv and tables/method_groups.csv. The paired file contains all comparisons including ties, unresolved entries and inapplicable cases. The median averages the two central observations for an even count. The 95th percentile uses nearest rank. The original split, positive subset and previously identified high-rate subset are descriptive. None establishes a perceptual effect, editing productivity or external validation.
