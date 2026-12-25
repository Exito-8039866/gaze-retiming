# A spread certificate over a full delay interval

This synthetic case asks whether an error budget that suffices separately at every delay also suffices for a single shared world curve. It has no recordings or external inputs. Use Python 3.11 with NumPy 2.2.0 and SciPy 1.15.3. Keep assertions enabled. Run offline in this directory with a new output folder.

```sh
sha256sum -c CONTENTS.sha256
python -B example.py --help
python -B example.py --out result
```

Time and delay use 40 ms units. Angles are in degrees. Let r(x) clip x to [0,1]. The reference is g(t)=V(r(t-2)+r(t-3)), and the head at delay d is H(t,d)=-2m r(t-1-d). The playback interval is [0,25], d ranges from 0 to 4, V=48/5, m=6/5. The local angle X-H lies between -22 and 22 with absolute playback speed at most V. Both playback endpoints are locked to g. The optional error allowance is q, and the point error cap is min(2,R(d)+q).

## How to check the continuum

The upper local speed bound from t=2 to 4 forces the residual X-g to drop by at least 2m times the overlap length of [1+d,2+d] and [2,4]. That length is d, 1, 3-d or zero on successive unit cells. Half of the drop is a lower bound for R(d). At zero allowance the constructed grid attains this bound. On each unit delay cell R is affine. For each unit rectangle split on the increasing diagonal, t-d spans only one unit interval, so the head is affine in the triangle. The reference is affine there too. Check the absolute budget and the R plus q band separately, even when their minimum has a corner. All vertex inequalities then extend by affine interpolation. The two derivative bounds follow from the two axis edges of each triangle. The range across columns at any playback time is bounded by interpolation of the two neighboring row ranges. Thus no dense temporal sampling is used.

Let a=min(2,m+q) and let z denote either a bound on differences across one delay unit from the rate, or an overall range bound. Write x1=e(2,1), x2=-e(4,2) for e=X-g. The two successive local speed constraints force drops of at least 2m on [2,3] at d=1 and [3,4] at d=2. Comparing delays 1 and 2 at t=3 gives z>=4m-x1-x2. Each x is bounded by a and by q+z, the latter by comparing delays 0,1 at t=2 and 2,3 at t=4. This proves the two lower lines in rational.json independently of the grid construction. The three unit comparisons in the witness attain the lower bound.

The allowance knots include the cap transition as well as both crossings of active lower lines. For every adjacent pair, a single common affine lower line is maximal at both ends. Interpolating its two upper witnesses in allowance preserves all affine inequalities, including the two separate error caps. A common world curve would have to meet both forced drops consecutively. Their sum gives twice the minimum static peak error, attained by the included stationary witness without the absolute cap. With the cap restored the stationary problem is infeasible.

## Reading the output

* rational.json contains exact fractions, all world and local nodes, and each triangle as [playback cell, delay cell, triangle index, local playback derivative, world delay derivative]. A zero allowance provides the pointwise upper witness. The stationary test removes the absolute cap only when minimizing its cost.
* programs.json contains independent ordinary LP results on the full integer mesh. The program uses the original world variables, estimates pointwise errors at all five delay knots, then feeds those numerical errors to rate and width minimizations. Each fixed-rate width run uses the separately optimized numerical rate. Two final problems minimize the shared-curve peak error and impose a hard cap of two. These numeric checks do not prove the continuous statements.
* verification.csv reports objective differences, primal violations and dual checks. A numerical comparison uses a tolerance of 1e-7. The static feasibility problem is expected to report infeasibility. Exact claims are established by the rational bounds and construction.

The example is an existence result. It makes no claim about production frequency, perception or biological typicality.
