"""Verification from primal values, with no calls to a selection algorithm."""
from collections import deque
from fractions import Fraction as Q
from itertools import pairwise

ZERO = Q(0)


def intersect(a, b):
    left, right = max(a[0], b[0]), min(a[1], b[1])
    if left > right:
        raise ArithmeticError("no compatible multiplier interval")
    return left, right


def dual(y, f, lo, hi, steps, w):
    """Find signed node and link reactions using interval flow on a path."""
    n = len(y)
    g = [w[i] * (y[i] - f[i]) for i in range(n)]
    bound = sum(map(abs, g)) + 1
    intervals = [(ZERO, ZERO)]
    nodes = []
    for i, v in enumerate(y):
        assert lo[i] <= v <= hi[i]
        node = (-bound if v == lo[i] else ZERO, bound if v == hi[i] else ZERO)
        nodes.append(node)
        a, b = intervals[-1]
        if i + 1 < n:
            delta = y[i + 1] - v
            assert abs(delta) <= steps[i]
            link = (-bound if delta == -steps[i] else ZERO, bound if delta == steps[i] else ZERO)
        else:
            link = (ZERO, ZERO)
        intervals.append(intersect((a + g[i] + node[0], b + g[i] + node[1]), link))
    flow = [ZERO] * (n + 1)
    node = [ZERO] * n
    for i in range(n - 1, -1, -1):
        residual = flow[i + 1] - g[i]
        a, b = nodes[i]
        left, right = intersect(intervals[i], (residual - b, residual - a))
        flow[i] = max(left, min(right, ZERO))
        node[i] = residual - flow[i]
    assert flow[0] == flow[-1] == 0
    return node, flow[1:-1]


def kkt(t, f, lo, hi, steps, y, multipliers):
    """Check primal, dual, complementarity, stationarity and the objective gap."""
    a, b = multipliers
    n = len(t)
    assert n == len(y) == len(f) == len(lo) == len(hi) == len(a)
    assert n - 1 == len(b) == len(steps) and min(steps) > 0
    assert all(isinstance(v, Q) for row in (y, a, b) for v in row)
    primal = dual_value = ZERO
    for i in range(n):
        w = (t[min(i + 1, n - 1)] - t[max(0, i - 1)]) / 2
        assert w > 0 and lo[i] <= y[i] <= hi[i]
        assert a[i] * (y[i] - (hi[i] if a[i] >= 0 else lo[i])) == 0
        if i:
            step = y[i] - y[i - 1]
            assert abs(step) <= steps[i - 1]
            assert b[i - 1] * step == abs(b[i - 1]) * steps[i - 1]
            dual_value -= abs(b[i - 1]) * steps[i - 1]
        v = a[i] + (b[i - 1] if i else 0) - (b[i] if i + 1 < n else 0)
        assert w * (y[i] - f[i]) + v == 0
        primal += w * (y[i] - f[i]) ** 2 / 2
        dual_value += v * f[i] - v ** 2 / (2 * w)
        dual_value -= a[i] * (hi[i] if a[i] >= 0 else lo[i])
    assert primal == dual_value
    return primal


def extremal_chain(y, lo, hi, steps, sign):
    """Every extremal coordinate must be forced by a bound via tight links."""
    n = len(y)
    assert all(l <= u <= h for l, u, h in zip(lo, y, hi, strict=True))
    assert all(abs(a - b) <= c for (a, b), c in zip(pairwise(y), steps, strict=True))
    hits = {i for i, v in enumerate(y) if v == (hi[i] if sign > 0 else lo[i])}
    q = deque(hits)
    while q:
        i = q.popleft()
        for k in (i - 1, i + 1):
            if 0 <= k < n and k not in hits and sign * (y[k] - y[i]) == steps[min(k, i)]:
                hits.add(k)
                q.append(k)
    assert len(hits) == n


def sequential(y, f, lo, hi, steps):
    """A truncated choice must be blocked by the past or a tight future box."""
    for i, x in enumerate(y):
        assert lo[i] <= x <= hi[i]
        if i:
            assert abs(x - y[i - 1]) <= steps[i - 1]
        if x == f[i]:
            continue
        sign = 1 if x < f[i] else -1
        if i and sign * (x - y[i - 1]) == steps[i - 1]:
            continue
        limit = hi if sign > 0 else lo
        k = i
        while y[k] != limit[k]:
            assert k < len(steps) and sign * (y[k] - y[k + 1]) == steps[k]
            k += 1


def extrema(t, d, g, h, r, x, sign, rate, width=None):
    """Prove maximal signed labels by paths from point bounds at fixed limits."""
    m, n = len(t), len(d)
    hits = set()
    for i in range(m):
        for j in range(n):
            cap = r[j] if 0 < i < m - 1 else ZERO
            if sign * x[i][j] == min(sign * g[i] + cap, sign * h[i][j] + 22):
                hits.add((i, j))
    queue = deque(hits)
    expanded = set()

    def visit(i, j):
        if (i, j) not in hits:
            hits.add((i, j))
            queue.append((i, j))

    while queue:
        i, j = queue.popleft()
        anchor = x[i][j]
        for k in (i - 1, i + 1):
            if 0 <= k < m and sign * ((x[k][j] - h[k][j]) - (anchor - h[i][j])) == Q(48, 5) * abs(t[k] - t[i]):
                visit(k, j)
        for k in (j - 1, j + 1):
            if 0 <= k < n and sign * (x[i][k] - anchor) == rate * abs(d[k] - d[j]):
                visit(i, k)
        if width is not None and i not in expanded and sign * anchor == min(sign * v for v in x[i]):
            expanded.add(i)
            for k, v in enumerate(x[i]):
                if sign * (v - anchor) == width:
                    visit(i, k)
    assert len(hits) == m * n
    return len(hits)


def measure(t, d, g, h, r, x):
    """Independently scan vertices, playback links, delay links and row ranges."""
    m, n = len(t), len(d)
    assert m >= 2 and n >= 2 and len(x) == len(h) == len(g) == m and len(r) == n
    assert all(b > a for axis in (t, d) for a, b in pairwise(axis))
    assert min(r) >= 0 and max(r) <= 2
    rows = []
    slopes = []
    speeds = []
    peaks = [ZERO] * n
    for i, row in enumerate(x):
        assert len(row) == len(h[i]) == n
        lo, hi = min(row), max(row)
        rows.append((hi - lo, i, row.index(lo), row.index(hi)))
        for j, angle in enumerate(row):
            assert isinstance(angle, Q)
            error = abs(angle - g[i])
            assert error <= r[j] and (0 < i < m - 1 or error == 0)
            peaks[j] = max(peaks[j], error)
            assert abs(angle - h[i][j]) <= 22
            if i:
                step = (angle - h[i][j]) - (x[i - 1][j] - h[i - 1][j])
                speeds.append((abs(step) / (t[i] - t[i - 1]), i - 1, j))
            if j:
                slopes.append((abs(angle - row[j - 1]) / (d[j] - d[j - 1]), i, j - 1))
    assert peaks == r
    speed, si, sj = max(speeds, key=lambda a: a[0])
    assert speed <= Q(48, 5)
    rate, i, j = max(slopes, key=lambda a: a[0])
    width, k, a, b = max(rows, key=lambda a: a[0])
    assert width <= rate * (d[-1] - d[0])
    return dict(S=rate, W=width, S_row=i, S_left=j, S_dd=d[j+1]-d[j],
                W_row=k, W_low=a, W_high=b, max_eye_speed=speed, speed_row=si,
                speed_col=sj, peak_columns=n, vertices=m*n, time_links=len(speeds),
                delay_links=len(slopes), triangles=2*(m-1)*(n-1))
