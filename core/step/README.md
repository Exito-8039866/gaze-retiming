# One-step attribution on immutable preview domains

This is a retrospective check of twelve previously changed previews. It uses only the original feasible connected components and the same interpolation, endpoint locks, peak error limits, playback speed, delay sensitivity and minimum spread. No data selection depends on the new objective.

## Independent argument checked before using the measurements

For a fixed playback time and a delay inside a component let G be the largest absolute difference after increasing that delay by exactly one unit (40 ms). A segment shorter than one unit has no such pair and still constrains the distance to the reference Q. The shared fraction grid repeats delay phases after a unit translation. Consecutive legal columns and their translations therefore span matching cells. Both grids use the same diagonal. The difference of the two affine pieces uses the same three barycentric coefficients as the vertex differences. Its absolute value is bounded by the largest of those three vertex values. The same reasoning bounds distance to Q. At length exactly one only the two parallel column edges need comparison. The mesh is unchanged.

Every feasible function restricts to vertex values obeying the original difference constraints, both directions of each unit-column pair and both reference bounds. Conversely the triangle argument gives a feasible interpolation with the same limits. This proves sufficiency for this defined mesh and the unchanged piecewise linear input. Each row uses an auxiliary lower value with all entries between it and it plus the allowed spread. This is equivalent to all pairwise bounds in that row.

At fixed cap e on the change, a cycle weight has form a + b g + c e, where b counts directed one-step edges, c counts reference edges and a sums the other contributions. Both counts are nonnegative. A simple cycle visits the reference anchor at most once, so c is at most two. A negative cycle rules out a potential. If all cycles are nonnegative, shortest distances from a super-source satisfy every edge. For e at least e0 the cycles with b=0 are already feasible. The smallest g is the maximum of zero and (-a-c e)/b over b positive. Each supporting line has slope between -2 and 0. The result is convex, continuous, piecewise affine and nonincreasing.

Omitting the reference edges gives the unconstrained minimum Ginf. The original finite boxes make the feasible vertex set compact, so this value is attained at finite change. For every window the same e0 (the greatest component minimum) must be applied to every part. G0 and Ginf are the largest applicable component optima. Lock every part to the same window Ginf when solving for e1. This gives e1 >= e0, with equality exactly when G0 = Ginf. The slope bound implies e1-e0 >= (G0-Ginf)/2. One can also take a nearest point with G bounded by G0. The radius is then exactly e0 by feasibility and the original minimum. None of these claims implies a reduction for every window.

## Four independent algebra checks

1. If the middle of (0,x,2) differs from zero by at most e, the maximum of x and 2-x is minimized at x=min(e,1). The optimum is max(2-e,1), with initial radius 0 and plateau radius 1.
2. A second fixed zero row with a unit reference forces e0=1. The first row then admits both x=0 and x=1. Their respective step maxima are 2 and 1 at that same radius.
3. For a pair originally 0 and 2 the gap can decrease by at most 2e. Closing the two entries equally attains max(2-2e,0). The radius needed for zero is 1.
4. An additional disjoint component fixed to (0,2,2) forces the shared maximum to 2. The first row needs no change to meet it. Solving each part for its own plateau radius and taking a maximum would incorrectly give 1 instead of 0.

## Reproduction and withholding of inputs

Use CPython 3.11, NumPy 2.2.0, SciPy 1.15.3 and enabled assertions on Linux. Use one BLAS thread. The exact stage employs at most six independent workers. Verify CONTENTS.sha256. From the extracted step folder, create a new sibling work directory. The synthetic check is standalone. The measured checks require authorized access to the sealed parent files, which are excluded from this package.

1. Run the synthetic script before mounting any recorded input. Check the four outcomes.
2. Mount the original components.csv and windows.csv as read-only files in the sibling reference directory and the frozen component records in sibling frozen. Run pick.py once. Only strictly changed windows and their constituent records are copied. Seal that list and subset.
3. The two solvers need only work/list and work/subset. Keep previous angle comparisons unmounted. For the numerical solver also withhold every exact result. It uses direct world-angle variables with explicit all-column width inequalities. It first solves the minimum-change and free-change cases, then takes its own maximum free-change step value for the radius problem. It never backfills a failed LP with an exact value.
4. Mount both sets of results for audit.py. It reads the exact solutions and rechecks all inequalities, translated triangles, locks, cycles, independent residuals and numerical gaps. Only tables.py reopens the original G values for comparisons.
5. Check each stage manifest before advancing. Keep the frozen subset and witnesses private. The hashes in the certificate and check tables link to these vectors. No source poses, trajectories or personal identifiers are in the code archive.

```
python -B toy.py
python -B pick.py
python -B solve.py
python -B linear.py
python -B audit.py
python -B tables.py
```

Window identifiers are inherited anonymous keys. Angles and radii are in degrees. Strict comparisons use fractions. The second reporting layer uses 1e-7 degrees. A means the fixed stability constraints already impose the original step value. B means reaching a smaller angle requires additional change. C means an equally near solution can reduce the original step value. The three labels only apply to the original ties. No inference is made about unselected windows, perception or author productivity.
