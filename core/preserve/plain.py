"""Independent numerical comparison. No call to the projection or path code."""
import argparse
from fractions import Fraction as F
from itertools import combinations, pairwise
from pathlib import Path
import traceback
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
from inputs import companion, stream, TOL


class Ordinary:
    # Variables are signed differences from the original preview and one radius.
    def __init__(self, low, high):
        n = len(low)
        assert n == len(high) and n > 0
        self.n = n
        self.ij, self.cols, self.data, self.rhs = [], [], [], []
        self.bounds = list(zip(low, high)) + [(F(0), None)]
        self.counts = {}
        for v in range(n):
            self.add(v, n, 0, "radius")
            self.add(v, n, 0, "radius", -1)

    def add(self, v, u, rhs, label, sign=1):
        # sign * x_v - x_u <= rhs
        k = len(self.rhs)
        self.ij.extend([k, k])
        self.cols.extend([v, u])
        self.data.extend([float(sign), -1.0])
        self.rhs.append(float(rhs))
        self.counts[label] = self.counts.get(label, 0) + 1

    def limit(self, j, i, cap, center_shift, label):
        self.add(j, i, cap-center_shift, label)
        self.add(i, j, cap+center_shift, label)

    def run(self, solver):
        n = self.n
        c = np.zeros(n+1)
        c[-1] = 1
        M = coo_matrix((self.data, (self.ij, self.cols)), shape=(len(self.rhs), n+1)).tocsr()
        b = np.array(self.rhs)
        lb = np.array([float(v) for v, w in self.bounds])
        ub = np.array([float(w) if w is not None else np.inf for v, w in self.bounds])
        assert np.all(lb <= ub)
        res = linprog(c, A_ub=M, b_ub=b, bounds=np.stack((lb,ub), axis=1), method=solver,
                      options=dict(primal_feasibility_tolerance=1e-9, dual_feasibility_tolerance=1e-9,
                                   ipm_optimality_tolerance=1e-10))
        info = dict(method=solver, solver_status=int(res.status), state="unresolved", iterations=int(res.nit))
        if not res.success:
            return info
        x = res.x
        y = res.ineqlin.marginals
        a, d = res.lower.marginals, res.upper.marginals
        primal = max(0., float(np.max(M@x-b)), float(np.max(lb-x)), float(np.max(x-ub)))
        dual = float(np.max(np.abs(c-M.T@y-a-d)))
        signs = max(0., float(np.max(y)), float(np.max(-a)), float(np.max(d)))
        lower = float(y@b + a@lb + d[:-1]@ub[:-1])
        gap = abs(float(c@x)-lower)
        peak = float(np.max(np.abs(x[:-1])))
        finite = np.isfinite([primal, dual, signs, gap, peak, res.fun, lower]).all()
        assert finite
        objective = float(res.fun)
        info.update(objective=objective, dual_objective=lower, peak=peak, gap=gap, primal=primal,
                    stationarity=dual, sign=signs)
        if max(gap, primal, dual, signs, abs(peak-objective)) <= float(TOL):
            info["state"] = "ok"
        return info

    def optimize(self):
        attempts = []
        for alg in ("highs-ds","highs-ipm"):
            try:
                item = self.run(alg)
            except Exception as exc:
                item = dict(state="unresolved", method=alg, error=type(exc).__name__,
                            trace=[(Path(t.filename).name,t.lineno) for t in traceback.extract_tb(exc.__traceback__)])
            attempts.append(item)
            if item["state"] == "ok":
                break
        return dict(variables=self.n+1, rows=len(self.rhs), counts=self.counts,
                    attempts=attempts, final=attempts[-1])


def model(z):
    q = z.X["Q"]
    low, high = [], []
    for i in range(z.m):
        for j in range(z.n):
            local = q[i][j]-z.h[i][j]
            error = q[i][j]-z.g[i]
            limit = min(F(2), z.r[j]) if i not in (0, z.m-1) else F(0)
            low.append(max(-22-local, -limit-error))
            high.append(min(22-local, limit-error))
    lp = Ordinary(low, high)
    for i in range(z.m):
        for j, k in combinations(range(z.n), 2):
            lp.limit(i*z.n+k, i*z.n+j, z.w, q[i][k]-q[i][j], "all_width")
        for j, k in pairwise(range(z.n)):
            lp.limit(i*z.n+k, i*z.n+j, z.s*(z.d[k]-z.d[j]), q[i][k]-q[i][j], "rate")
    for j in range(z.n):
        for i, k in pairwise(range(z.m)):
            shift = (q[k][j]-z.h[k][j])-(q[i][j]-z.h[i][j])
            lp.limit(k*z.n+j, i*z.n+j, F(48,5)*(z.t[k]-z.t[i]), shift, "playback")
    assert lp.counts["all_width"] == z.m*z.n*(z.n-1)
    assert lp.counts["rate"] == 2*z.m*(z.n-1)
    assert lp.counts["playback"] == 2*(z.m-1)*z.n
    return lp


def main(args):
    rec, _ = companion(args.choices)
    args.out.mkdir(parents=True, exist_ok=False)
    result = []
    for ix, z in stream(args.vault, rec):
        if not max(z.r):
            continue
        obj = model(z).optimize()
        result.append(dict(index=ix, key=z.key, component=z.part, **obj))
        if len(result)%10 == 0:
            print("Independent direct LPs", len(result), flush=True)
    assert len(result) == 84
    rec.dump(args.out/"ordinary.json", result)
    rec.seal(args.out)
    print("Independent LP outputs sealed", len(result))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("choices", "vault", "out"):
        parser.add_argument("--"+name, required=True, type=Path)
    main(parser.parse_args())
