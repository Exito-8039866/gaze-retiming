"""Exact nearest stable preview in the uniform norm on a fixed triangulation."""
from fractions import Fraction as F
from heapq import heapify, heappush, heappop

ZERO = F(0)


def propagate(edges, potential, source):
    # Reweight by a feasible potential, including auxiliary width nodes.
    # The starting labels can be signed. Every traversed edge is nonnegative.
    graph = [[] for _ in potential]
    for u, v, weight, kind in edges:
        cost = weight + potential[u] - potential[v]
        assert cost >= 0
        graph[u].append((v, cost, kind))
    n = len(source)
    labels = [x - p for x, p in zip(source, potential)]
    assert len(labels) == n
    pool = [(x, i) for i, x in enumerate(labels)]
    heapify(pool)
    labels.extend([None] * (len(graph) - n))
    parent = [None] * len(graph)
    while pool:
        d, u = heappop(pool)
        if d != labels[u]:
            continue
        for v, cost, kind in graph[u]:
            new = d + cost
            if labels[v] is None or new < labels[v]:
                labels[v], parent[v] = new, (u, kind)
                heappush(pool, (new, v))
    assert None not in labels
    out = [x + p for x, p in zip(labels, potential, strict=True)]
    # Each label is both an upper bound and the cost of an actual path.
    assert all(out[i] <= s for i, s in enumerate(source))
    assert all(out[v] <= out[u] + w for u, v, w, k in edges)
    roots = {i for i, a in enumerate(parent) if a is None}
    assert all(i < n and out[i] == source[i] for i in roots)
    reached = set(roots)
    for i in range(len(out)):
        trail = []
        while i not in reached:
            u, kind = parent[i]
            assert any(v == i and tag == kind and labels[u] + c == labels[i] for v, c, tag in graph[u])
            trail.append(i)
            i = u
            assert len(trail) <= len(out)
        reached.update(trail)
    return out[:n], parent


def path(parent, end, reverse=False):
    steps = []
    current = end
    while parent[current] is not None:
        u, tag = parent[current]
        steps.append((current, u, tag) if reverse else (u, current, tag))
        current = u
    return dict(origin=current, vertex=end, reverse=reverse, edges=steps if reverse else steps[::-1])


def closest(lo, hi, q, edges, potential):
    n = len(q)
    assert n == len(lo) == len(hi) <= len(potential)
    assert all(l <= u for l, u in zip(lo, hi))
    rev = [(v, u, c, tag) for u, v, c, tag in edges]
    neg = [-v for v in potential]
    U, pu = propagate(edges, potential, hi)
    Lneg, pl = propagate(rev, neg, [-v for v in lo])
    L = [-v for v in Lneg]
    A, pa = propagate(edges, potential, q)
    Cneg, pc = propagate(rev, neg, [-v for v in q])
    C = [-v for v in Cneg]
    assert all(l <= u for l, u in zip(L, U))
    assert all(a <= x <= c for a, x, c in zip(A, q, C))
    Mid = [(l + u) / 2 for l, u in zip(L, U)]
    P = [max(l, min(u, (a + c) / 2)) for l, u, a, c in zip(L, U, A, C)]
    terms = [[l - x for l, x in zip(L, q)], [x - u for x, u in zip(q, U)],
             [(x - a) / 2 for x, a in zip(q, A)], [(c - x) / 2 for x, c in zip(q, C)]]
    magnitudes = list(map(max, terms))
    assert magnitudes[2] == magnitudes[3]
    eta = max(ZERO, *magnitudes)
    assert max(abs(v - x) for v, x in zip(P, q)) == eta
    assert (P == q) == (eta == 0)
    paths = {}
    for name, parent, backwards, values, peak in zip(
            ("low", "high", "pair", "reverse_pair"), (pl, pu, pa, pc), (True, False, False, True),
            terms, magnitudes, strict=True):
        paths[name] = path(parent, values.index(peak), backwards)
    return dict(P=P, Mid=Mid, A=A, C=C, L=L, U=U, eta=eta,
                magnitudes=magnitudes, paths=paths)


def verify_paths(result, lo, hi, q, edges):
    costs = {(u, v, kind): c for u, v, c, kind in edges}
    assert len(costs) == len(edges)
    vals = []
    for name in ("low", "high", "pair", "reverse_pair"):
        proof = result["paths"][name]
        assert proof["reverse"] == (name in ("low", "reverse_pair"))
        s, t = proof["origin"], proof["vertex"]
        assert 0 <= s < len(q) and 0 <= t < len(q)
        i, end = (t, s) if proof["reverse"] else (s, t)
        cost = ZERO
        for u, v, kind in proof["edges"]:
            assert u == i
            cost += costs[u, v, kind]
            i = v
        assert i == end
        if name == "low":
            v = lo[s] - cost - q[t]
        elif name == "high":
            v = q[t] - hi[s] - cost
        elif name == "pair":
            v = (q[t] - q[s] - cost) / 2
        else:
            v = (q[s] - q[t] - cost) / 2
        vals.append(v)
    assert result["magnitudes"] == vals and max(ZERO, *vals) == result["eta"]
    return True
