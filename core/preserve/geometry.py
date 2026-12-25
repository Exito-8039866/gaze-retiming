"""Continuous one-step changes and area-weighted squared errors."""
from fractions import Fraction as F
from itertools import pairwise
from decimal import Decimal, localcontext
from inputs import flatten, V


def root(x, precision=70):
    with localcontext() as ctx:
        ctx.prec = precision
        return (Decimal(x.numerator) / Decimal(x.denominator)).sqrt()


def one_step(z, x, S, W):
    index = {d: j for j, d in enumerate(z.d)}
    starts = [a for a in z.d if a + 1 <= z.d[-1]]
    ends = [a for a in z.d if a - 1 >= z.d[0]]
    assert [a + 1 for a in starts] == ends
    pairs = [(index[a], index[a+1]) for a in starts]
    assert pairs == [(i, j) for i in range(z.n) for j in range(i+1, z.n) if z.d[j] - z.d[i] == 1]
    if not pairs:
        assert z.d[-1] - z.d[0] < 1
        return dict(G_state="not_applicable", G=None, G_row=None, G_left=None, G_right=None, G_pairs=0)
    assert starts[0] == z.d[0] and ends[-1] == z.d[-1]
    assert all(j2 == j+1 and k2 == k+1 for (j,k),(j2,k2) in pairwise(pairs))
    g, i, left, right = max(((abs(row[k] - row[j]), i, j, k)
                             for i, row in enumerate(x) for j, k in pairs), key=lambda a: a[0])
    assert g <= min(S, W)
    return dict(G_state="ok", G=g, G_row=i, G_left=left, G_right=right, G_pairs=len(pairs))


def integrate(z, x):
    y = [[v - ref for v in row] for row, ref in zip(x, z.g, strict=True)]
    density = F(0)
    mid_total = F(0)
    area = F(0)
    count = 0
    for i, (a, b) in enumerate(pairwise(z.t)):
        for j, (l, r) in enumerate(pairwise(z.d)):
            T = (b - a) * (r - l) / 2
            assert T > 0
            p, q = y[i][j], y[i+1][j+1]
            for v in (y[i+1][j], y[i][j+1]):
                moment = (p*p + q*q + v*v + p*q + q*v + v*p) / 6
                mid = sum(((u+w)/2)**2 for u, w in ((p, q), (q, v), (v, p))) / 3
                assert moment == mid >= 0
                density += T * moment
                mid_total += T * mid
                area += T
                count += 1
    assert density == mid_total and area == 25*(z.d[-1]-z.d[0]) > 0
    assert count == 2*(z.m-1)*(z.n-1)
    return dict(integral=density, midpoint_integral=mid_total, area=area, mse=density/area,
                rmse=root(density/area), quadrature_checks=count)


def check(z, name, x, reference, rec, certificates):
    detail = certificates.measure(z.t, z.d, z.g, z.h, z.r, x)
    S, W = detail["S"], detail["W"]
    # A separate pass uses direct world differences and all row extrema.
    assert len(x) == z.m and all(len(row) == z.n for row in x)
    assert all(abs(a-h) <= 22 for i, row in enumerate(x) for a, h in zip(row, z.h[i]))
    assert all(all(v == z.g[i] for v in x[i]) for i in (0, z.m-1))
    for j, col in enumerate(zip(*x, strict=True)):
        assert max(abs(a-b) for a, b in zip(col, z.g)) == z.r[j]
        for i in range(1, z.m):
            rise = col[i] - col[i-1] - z.h[i][j] + z.h[i-1][j]
            assert abs(rise) <= V*(z.t[i]-z.t[i-1])
    assert W == max(max(row) - min(row) for row in x)
    assert S == max(abs(row[j] - row[j-1])/(z.d[j]-z.d[j-1]) for row in x for j in range(1, z.n))
    stable = S <= z.s and W <= z.w
    if name in ("SW", "Mid", "P"):
        assert stable
    if stable:
        assert (S, W) == (z.s, z.w)
    if name == "S-only":
        assert S == z.s
    assert S >= z.s
    if S == z.s:
        assert W >= z.w
    diff, vertex = max(((abs(a-b), k) for k,(a,b) in enumerate(zip(flatten(x), reference, strict=True))),
                       key=lambda t: t[0])
    return dict(method=name, stable=int(stable), S_excess=S-z.s, W_excess=W-z.w,
                change=diff, change_vertex=vertex, solution_sha256=rec.fingerprint(x), **detail,
                **one_step(z, x, S, W), **integrate(z, x))
