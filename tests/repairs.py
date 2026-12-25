"""A constructed two-delay grid. Exercise all six repair objectives offline."""
from fractions import Fraction as F
from pathlib import Path
from types import SimpleNamespace
import json
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "baselines"), str(ROOT / "objectives"), str(ROOT / "core/preserve")]
from closest import closest, verify_paths
from methods import Model, constraints, areas, priority, quadratic, tropical
from common import serial
import lex38
import qp38


def main():
    if not __debug__:
        raise RuntimeError("Keep assertions enabled.")
    # Rows denote playback instants, columns denote delays, both in 40 ms units.
    # Both endpoints are fixed. The middle row of the input is (+1, -1).
    # A zero delay rate requires equal entries there, so some edit is >= 1 degree.
    z = SimpleNamespace(m=3, n=2, t=list(map(F, [0, 1, 2])), d=[F(0), F(1)],
                        g=[F(0)] * 3, h=[[F(0), F(0)] for _ in range(3)],
                        r=[F(1), F(1)], s=F(0), w=F(0))
    q = list(map(F, [0, 0, 1, -1, 0, 0]))
    lo, hi, arcs = constraints(z)
    model = Model(lo, hi, arcs, q, areas(z.t, z.d))
    edges = [(*arc, tag) for tag, arc in enumerate(arcs)]
    repair = closest(lo, hi, q, edges, [F(0)] * len(q))
    assert verify_paths(repair, lo, hi, q, edges)
    assert repair["eta"] == 1 and repair["P"] == [0] * 6

    solutions = {"P": repair["P"], "Priority": priority(model, range(6))[0],
                 "Weighted": quadratic(model)[0], "Lower": tropical(model)[0]}
    for label in ("L", "Lex", "N"):
        solver = lex38 if label == "Lex" else qp38
        args = (model,) if label == "Lex" else (model, z.n, label)
        x, proof = solver.solve(*args)
        assert solver.audit(*args, x, json.loads(serial(proof)))["verified"]
        solutions[label] = x
    for name, x in solutions.items():
        assert len(x) == len(q) and all(a <= b <= c for a, b, c in zip(lo, x, hi))
        assert all(x[j] - x[i] <= c for i, j, c in arcs)
        radius = max(abs(v - u) for v, u in zip(x, q))
        assert radius >= repair["eta"]
        print(f"{name:>8}   middle ({x[2]}, {x[3]})   max edit {radius} deg")
    print("PASS  one synthetic constraint graph, six comparator implementations")


if __name__ == "__main__":
    main()
