"""Task 38. Exact lexicographic minimax in the study 34 difference model.

The solver works with extremal feasible labels. The independent verifier
uses only equality reachability at the proposed solution. No optimization
routines from an earlier method or reference solution are called.
"""
from collections import deque
from fractions import Fraction as F

VERSION = "lex38-envelope-1"


def _check(ok, message):
    if not ok:
        raise ArithmeticError(message)


def _closure(labels, adjacency):
    """Propagate lower bounds. None denotes minus infinity."""
    n = len(labels)
    a = labels.copy()
    queue = deque(i for i, v in enumerate(a) if v is not None)
    pending = [v is not None for v in a]
    depth = [0] * n
    while queue:
        i = queue.popleft()
        pending[i] = False
        for j, c in adjacency[i]:
            candidate = a[i] - c
            if a[j] is None or a[j] < candidate:
                depth[j] = depth[i] + 1
                # A strictly improving path revisiting one of its vertices
                # would contain a negative-cost circuit.
                _check(depth[j] < n, "negative circuit in Lex constraints")
                a[j] = candidate
                if not pending[j]:
                    queue.append(j)
                    pending[j] = True
    return a


def _feasible(m, vector):
    return (len(vector) == m.n
            and all(2*l <= x <= 2*u for x, l, u in zip(vector, m.l, m.u))
            and all(vector[j] - vector[i] <= 2*c for i, j, c in m.edges))


def solve(m):
    """Return a flat list of Fractions and JSON-serializable private evidence."""
    n = m.n
    _check(n > 0 and m.scale > 0, "invalid Lex model")
    units = 2 * m.scale
    q = [2*v for v in m.q]
    shortcut = _feasible(m, q)
    _check(shortcut == bool(m.zero), "Q eligibility mismatch")
    stages = []
    cert = dict(version=VERSION, shortcut=shortcut, stages=stages)
    if shortcut:
        stages.append(dict(radius="0", fixed=list(range(n))))
        return [F(y, units) for y in q], cert

    lower = [2*x for x in m.l]
    upper = [2*x for x in m.u]
    reverse = [[] for _ in range(n)]
    forward = [[] for _ in range(n)]
    for i, j, c in m.edges:
        reverse[j].append((i, 2*c))
        forward[i].append((j, 2*c))

    free = list(range(n))
    previous = None
    while free:
        # B is the least feasible label without the new radius. It includes
        # the fixed values from earlier stages. Y uses only current Q seeds.
        B = _closure(lower, reverse)
        _check(all(b <= h for b, h in zip(B, upper)), "empty Lex face")
        seeds = [None] * n
        for i in free:
            seeds[i] = q[i]
        Y = _closure(seeds, reverse)
        radius = 0
        for i in free:
            pair_cost = Y[i] - q[i]
            _check(pair_cost % 2 == 0, "nonintegral Lex pair term")
            radius = max(radius, B[i] - q[i], pair_cost // 2)
        for i, v in enumerate(Y):
            if v is not None:
                radius = max(radius, v - upper[i])
        _check(previous is None or radius < previous, "Lex radius did not shrink")
        previous = radius
        # Close both sides over the entire optimal face. Including Y through
        # all vertices preserves paths that pass through previously fixed rows.
        lo = [b if y is None else max(b, y-radius) for b, y in zip(B, Y)]
        caps = upper.copy()
        for i in free:
            caps[i] = min(caps[i], q[i]+radius)
        hi = [-a for a in _closure([-v for v in caps], forward)]
        _check(all(l <= a <= b <= u for l, a, b, u in zip(lower, lo, hi, upper)),
               "inconsistent Lex envelopes")
        _check(all(q[i]-radius <= lo[i] <= hi[i] <= q[i]+radius for i in free),
               "Lex envelopes outside current radius")
        _check(_feasible(m, lo) and _feasible(m, hi), "invalid Lex extremal labels")
        freeze = [i for i in free if lo[i] == hi[i] and abs(lo[i]-q[i]) == radius]
        _check(bool(freeze), "Lex optimum lacks a mandatory coordinate")
        stages.append(dict(radius=str(F(radius, units)), fixed=freeze))
        for i in freeze:
            lower[i] = upper[i] = lo[i]
            seeds[i] = None
        free = [i for i in free if seeds[i] is not None]
    _check(lower == upper and _feasible(m, lower), "Lex terminal inconsistency")
    return [F(x, units) for x in lower], cert


def _reachable(graph, roots):
    """All labels proved tight by paths from an active endpoint."""
    seen = set(roots)
    stack = list(seen)
    while stack:
        i = stack.pop()
        for j in graph[i]:
            if j not in seen:
                seen.add(j)
                stack.append(j)
    return seen


def audit(m, x_flat, proof):
    """Check joint feasibility and every minimax level with rational arithmetic.

    The final vector is strictly interior on the coordinates left to future
    levels. A saturated vertex is accepted only with coincident lower and
    upper bounds proved using tight original arcs and current box endpoints.
    """
    _check(proof.get("version") == VERSION, "unexpected Lex certificate version")
    n = m.n
    unit = 2 * m.scale
    x = [F(v)*unit for v in x_flat]
    _check(n > 0 and len(x) == n and all(t.denominator == 1 for t in x),
           "incorrect Lex vector dimensions or units")
    x = [t.numerator for t in x]
    q = [2*t for t in m.q]
    physical_low, physical_high = set(), set()
    tight_forward = [[] for _ in range(n)]
    tight_reverse = [[] for _ in range(n)]
    q_ok = True
    for i in range(n):
        l, u = 2*m.l[i], 2*m.u[i]
        _check(l <= x[i] <= u, "Lex point bound violation")
        if x[i] == l:
            physical_low.add(i)
        if x[i] == u:
            physical_high.add(i)
        if q[i] < l or q[i] > u:
            q_ok = False
    for i, j, c in m.edges:
        slack = 2*c - x[j] + x[i]
        _check(slack >= 0, "Lex difference violation")
        if not slack:
            tight_forward[i].append(j)
            tight_reverse[j].append(i)
        if q[j] - q[i] > 2*c:
            q_ok = False
    _check(proof["shortcut"] is q_ok and (x == q) == q_ok, "Lex shortcut mismatch")
    stages = proof["stages"]
    _check(1 <= len(stages) <= n, "missing or excess Lex stages")
    remaining = set(range(n))
    delta = [v-a for v, a in zip(x, q)]
    locked = set()
    previous = None
    levels = []
    for level, claim in enumerate(stages, 1):
        _check(bool(remaining), "Lex stage after termination")
        r = max(abs(delta[i]) for i in remaining)
        radius = F(r, unit)
        _check(radius == F(claim["radius"]), "radius differs from achieved upper bound")
        _check(previous is None or r < previous, "non-decreasing Lex certificate")
        previous = r
        low = {i for i in remaining if delta[i] == -r}
        high = {i for i in remaining if delta[i] == r}
        active = sorted(low | high)
        _check(bool(active) and active == claim["fixed"], "Lex boundary mismatch")
        # Every old fixed coordinate is a pin at this stage. Lower bounds
        # propagate against arc direction. Upper bounds propagate along it.
        reached_lo = _reachable(tight_reverse, physical_low | locked | low)
        reached_hi = _reachable(tight_forward, physical_high | locked | high)
        for i in active:
            _check(i in reached_lo and i in reached_hi, "unproved forced coordinate")
        # For r>0, each verified coordinate has a one-sided path that
        # precludes any smaller r. For r=0 non-negativity supplies the bound.
        # The proposed vector itself excludes any other mandatory coordinate.
        count_before = len(remaining)
        remaining.difference_update(active)
        locked.update(active)
        _check(all(abs(delta[i]) < r for i in remaining), "Lex nonforced witness failed")
        levels.append(dict(level=level, free_before=count_before,
                           fixed_count=len(active), free_after=len(remaining),
                           radius_exact=str(radius), radius_deg=float(radius),
                           lower_exact=str(radius), upper_exact=str(radius),
                           fixed_ids=" ".join(map(str,active)),
                           positive=len(high) if r else 0, negative=len(low) if r else 0,
                           zero=len(active) if not r else 0,
                           path_verified=len(active) if r else 0,
                           strict_interior=len(remaining), verified=True))
    _check(not remaining and len(locked) == n, "incomplete Lex certificate")
    return dict(verified=True, shortcut=q_ok, first_radius=levels[0]["radius_exact"],
                n_levels=len(levels), positive_levels=sum(t["zero"] == 0 for t in levels),
                fixed=n, levels=levels)

