"""Synthetic only. No public data or numerical optimiser."""
import argparse
from fractions import Fraction as Q
from itertools import pairwise
from pathlib import Path
import sys

from chains import direct, project_active, project_prefix, weights
from certificates import dual, kkt, measure, extrema, extremal_chain, sequential
from records import METHODS, TOL, fingerprint
from select_rules import select
from tables import make_windows, quantiles, result


def chain_test(t, f, lo, hi, expected=None):
    t, f, lo, hi = (list(map(Q, a)) for a in (t, f, lo, hi))
    steps = [b-a for a, b in pairwise(t)]
    w = weights(t)
    vec, low, high = direct(f, lo, hi, steps)
    extremal_chain(low, lo, hi, steps, -1)
    extremal_chain(high, lo, hi, steps, 1)
    sequential(vec["F"], f, lo, hi, steps)
    sequential(vec["B"][::-1], f[::-1], lo[::-1], hi[::-1], steps[::-1])
    y, _ = project_prefix(f, lo, hi, steps, w)
    v, _ = project_active(f, lo, hi, steps, w, vec["F"])
    assert y == v
    if expected is not None:
        assert y == expected
    a, b = dual(y, f, lo, hi, steps, w)
    objective = kkt(t, f, lo, hi, steps, y, (a, b))
    damaged = a[:]
    damaged[0] += 1
    try:
        kkt(t, f, lo, hi, steps, y, (damaged, b))
    except AssertionError:
        pass
    else:
        raise RuntimeError("corrupt multiplier passed")
    return y, vec, objective


def run(path):
    sys.path.insert(0, str(path.resolve()))
    import spread
    assert Path(spread.__file__).resolve().parent == path.resolve()
    y, direct_rules, obj = chain_test([0,1,2,5], [0,-1,1,0], [0,-5,-5,0], [0,5,5,0],
                                      [0, Q(-1,3), Q(2,3), 0])
    assert direct_rules["F"] == [0,-1,0,0] and direct_rules["B"] == [0,0,1,0]
    assert direct_rules["M"] == [0]*4 and direct_rules["FB"] != y and obj == Q(1,3)
    eps = Q(1, 10**12)
    chain_test([0,1,1+eps,2+eps], [0,-1,1,0], [0,-1,-1,0], [0,1,1,0],
               [0, -eps/2, eps/2, 0])
    chain_test(range(5), [0,6,-4,5,0], [0,0,-2,0,0], [0,Q(1,2),1,1,0])
    chain_test(range(5), [0,0,0,0,0], [0]*5, [0]*5, [0]*5)
    chain_test(range(6), [0,2,-3,1,-4,0], [0,-2,0,-3,-1,0], [0,2,0,1,2,0])
    for k in range(1, 13):
        f = [Q(((i+1)*k) % 11 - 5, 3) for i in range(8)]
        chain_test(range(8), f, [0]+[-1]*6+[0], [0]+[1]*6+[0])
    clip = lambda u: min(Q(1), max(Q(0), u))
    grid = spread.Grid([Q(i,2) for i in range(11)], [Q(0), Q(1,2), Q(1)],
                       lambda t: Q(48,5)*clip(t-2), lambda t,d: -2*clip(t-1-d),
                       lambda d: d, Q(1))
    X, proofs, extras, errors = select(grid, Q(1), spread.upper)
    assert not errors and set(X) == set(METHODS) and all(not p["failures"] for p in proofs)
    args = (grid.t, grid.d, grid.G, grid.H, grid.R)
    for name in METHODS:
        info = measure(*args, X[name])
        if name in ("SW","S-only"):
            assert info["S"] == info["W"] == 1
    for sign, side in ((1, "upper"), (-1, "lower")):
        extrema(*args, extras[side], sign, Q(1))
    extrema(*args, X["SW"], 1, Q(1), Q(1))
    assert result(TOL, TOL) == "tie" and result(-TOL, Q(0)) == "win"
    assert quantiles([Q(k) for k in range(1,21)]) == (Q(21,2),19,20)
    rows = [dict(seq=0, split="dev", person="toy", key="example", component=j, start=2*j,
                 end=2*j+1, positive=1, positive_window=1, method=m, S_star=3-j, W_star=1+j,
                 S=3-j, W=1+j, status="ok") for j in range(2) for m in METHODS]
    wins = make_windows(rows)
    assert all(r["S"] == 3 and r["W"] == 2 and r["S_components"] == "0"
               and r["W_components"] == "1" for r in wins)
    print("Synthetic chain, dual, grid and separated-interval tests passed", fingerprint(X))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--spread", type=Path, required=True)
    run(parser.parse_args().spread)
