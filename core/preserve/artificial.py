"""Four predefined exact graph tests with independent direct LPs."""
import argparse
from fractions import Fraction as F
from pathlib import Path
from inputs import companion, TOL
from closest import closest, verify_paths
from plain import Ordinary


def solve(ident, l, h, q, forward, backward, expected, radius):
    lo, hi, q, expected = [list(map(F, a)) for a in (l, h, q, expected)]
    a, b = F(forward), F(backward)
    edges = [(0, 1, a, "f"), (1, 0, b, "r")]
    # Super-source edges of cost zero give these two-vertex potentials.
    potential = [min(F(0), b), min(F(0), a)]
    result = closest(lo, hi, q, edges, potential)
    verify_paths(result, lo, hi, q, edges)
    def bounds(v):
        return [min(v[0], v[1]+b), min(v[1], v[0]+a)]
    def reverse(v):
        return [max(v[0], v[1]-a), max(v[1], v[0]-b)]
    assert result["A"] == bounds(q) and result["C"] == reverse(q)
    assert result["U"] == bounds(hi) and result["L"] == reverse(lo)
    assert result["P"] == expected and result["eta"] == F(radius)
    for name in ("Mid","P","L","U"):
        x, y = result[name]
        assert lo[0] <= x <= hi[0] and lo[1] <= y <= hi[1] and -b <= y-x <= a
    if ident == "negative":
        assert result["A"] == [0,-1] and result["C"] == [1,0]
    if ident in ("locked","kept"):
        assert result["L"] == [0,-1] and result["U"] == [0,1]
    lp = Ordinary([v-u for v,u in zip(lo,q)], [v-u for v,u in zip(hi,q)])
    lp.add(1, 0, a-q[1]+q[0], "forward")
    lp.add(0, 1, b-q[0]+q[1], "backward")
    numeric = lp.optimize()
    assert numeric["final"]["state"] == "ok"
    assert abs(F.from_float(numeric["final"]["objective"])-F(radius)) <= TOL
    return dict(name=ident, low=lo, high=hi, q=q, edges=edges, result=result, numerical=numeric)


def run(args):
    rec, _ = companion(args.choices)
    args.out.mkdir(parents=True, exist_ok=False)
    cases = [("pair", [-5,-5], [5,5], [0,3], 1, 1, [1,2], 1),
             ("locked", [0,-5], [0,5], [0,3], 1, 1, [0,1], 2),
             ("kept", [0,-5], [0,5], [0,1], 1, 1, [0,1], 0),
             ("negative", [-5,-5], [5,5], [0,0], -1, 3, ["1/2","-1/2"], "1/2")]
    for row in cases:
        proof = solve(*row)
        rec.dump(args.out/(row[0]+".json"), proof)
        print(row[0], "radius", proof["result"]["eta"], "LP", proof["numerical"]["final"]["state"], flush=True)
    rec.seal(args.out)
    print("Four exact constructions and their direct LPs passed")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--choices", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    run(p.parse_args())
