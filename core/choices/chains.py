"""Exact column rules. No delay neighbours or reference scores enter this file."""
from fractions import Fraction as Q
from itertools import pairwise

ZERO = Q(0)
ONE = Q(1)


def clamp(x, lo, hi):
    if lo > hi:
        raise ValueError("empty reachable set")
    return min(max(x, lo), hi)


def midpoint(a, b):
    return [(x + y) / 2 for x, y in zip(a, b, strict=True)]


def weights(t):
    gaps = [b - a for a, b in pairwise(t)]
    assert gaps and min(gaps) > 0
    w = [(x + y) / 2 for x, y in zip([ZERO] + gaps, gaps + [ZERO])]
    assert min(w) > 0 and sum(w) == t[-1] - t[0]
    return w


def suffix(lo, hi, steps):
    """Project each suffix onto its first coordinate, including its own box."""
    left, right = list(lo), list(hi)
    for i in range(len(steps) - 1, -1, -1):
        left[i] = max(left[i], left[i + 1] - steps[i])
        right[i] = min(right[i], right[i + 1] + steps[i])
    assert all(a <= b for a, b in zip(left, right, strict=True))
    return left, right


def follow(f, left, right, steps):
    y = [clamp(f[0], left[0], right[0])]
    for i, c in enumerate(steps, 1):
        y.append(clamp(f[i], max(left[i], y[-1] - c), min(right[i], y[-1] + c)))
    return y


def direct(f, lo, hi, steps):
    assert len(f) == len(lo) == len(hi) == len(steps) + 1 >= 2
    left, right = suffix(lo, hi, steps)
    back_lo, back_hi = suffix(lo[::-1], hi[::-1], steps[::-1])
    forward = follow(f, left, right, steps)
    backward = follow(f[::-1], back_lo, back_hi, steps[::-1])[::-1]
    least = list(map(max, left, back_lo[::-1]))
    greatest = list(map(min, right, back_hi[::-1]))
    assert all(a <= b for a, b in zip(least, greatest))
    return {"F": forward, "B": backward, "M": midpoint(least, greatest),
            "FB": midpoint(forward, backward)}, least, greatest


def project_prefix(f, lo, hi, steps, w):
    """Minimise the sum of w_i*(y_i-f_i)^2/2 by convex prefix recursion.

    Each piece (a,b,p,q) gives derivative p*x+q on (a,b).
    A kink can have different one-sided derivatives. Singleton boxes have
    a known minimiser and need no pieces. All breakpoints are rational.
    """
    left, right = lo[0], hi[0]
    minima = [clamp(f[0], left, right)]
    pieces = [] if left == right else [(left, right, w[0], -w[0] * f[0])]
    largest = len(pieces)
    for i, c in enumerate(steps, 1):
        left, right = max(lo[i], left - c), min(hi[i], right + c)
        if left > right:
            raise ValueError("prefix infeasible")
        r = minima[-1]
        if left == right:
            pieces = []
            minima.append(left)
            continue
        new = []

        def add(a, b, p=ZERO, q=ZERO):
            a, b = max(a, left), min(b, right)
            if a < b:
                assert a == (new[-1][1] if new else left)
                new.append((a, b, p + w[i], q - w[i] * f[i]))

        # Minimise over [x-c,x+c] in the previous prefix domain.
        # The optimum is at x+c, at r, or at x-c, in that order.
        for a, b, p, q in pieces:
            if a >= r:
                break
            add(a - c, min(b, r) - c, p, q + p * c)
        add(r - c, r + c)
        for a, b, p, q in pieces:
            if b > r:
                add(max(a, r) + c, b + c, p, q - p * c)
        assert new and new[-1][1] == right
        pieces = new
        largest = max(largest, len(pieces))
        opt = right
        for a, b, p, q in pieces:
            if p * b + q >= 0:
                opt = max(a, -q / p)
                break
        minima.append(opt)
    y = minima.copy()
    for i in range(len(steps) - 1, -1, -1):
        y[i] = clamp(minima[i], y[i + 1] - steps[i], y[i + 1] + steps[i])
    return y, largest


def project_active(f, lo, hi, steps, w, seed):
    """Independent backup. A working forest has at most one pin per block."""
    n = len(f)
    y = list(seed)
    pins = {i: 0 for i in range(n) if lo[i] == hi[i]}
    links = {}
    limit = 32 * n * n + 1
    for iteration in range(limit):
        start = 0
        groups = []
        for i in range(n):
            if i not in links:
                block = range(start, i + 1)
                held = [k for k in block if k in pins]
                assert len(held) <= 1
                groups.append((block, held[0] if held else None))
                start = i + 1
        grad = [w[i] * (y[i] - f[i]) for i in range(n)]
        shift = [ZERO] * n
        for block, pin in groups:
            if pin is None:
                step = -sum(grad[k] for k in block) / sum(w[k] for k in block)
                for k in block:
                    shift[k] = step
        if any(shift):
            candidates = [(ONE, 2, n, 0)]
            for k, dy in enumerate(shift):
                if dy:
                    sign = 1 if dy > 0 else -1
                    edge = hi[k] if dy > 0 else lo[k]
                    candidates.append(((edge - y[k]) / dy, 0, k, sign))
            for k, c in enumerate(steps):
                slope = shift[k + 1] - shift[k]
                if slope:
                    sign = 1 if slope > 0 else -1
                    candidates.append(((sign * c - y[k + 1] + y[k]) / slope, 1, k, sign))
            alpha, kind, k, sign = min(candidates)
            assert ZERO <= alpha <= ONE
            y = [a + alpha * b for a, b in zip(y, shift)]
            if alpha < ONE:
                active = links if kind else pins
                assert k not in active
                active[k] = sign
            continue
        release = []
        for block, pin in groups:
            reaction = -sum(grad[k] for k in block)
            if pin is not None and pins[pin] * reaction < 0:
                release.append((0, pin))
            flow = ZERO
            for k in block:
                flow += grad[k] + (reaction if k == pin else ZERO)
                if k in links and flow * links[k] < 0:
                    release.append((1, k))
            assert flow == 0
        if not release:
            return y, iteration + 1
        kind, k = min(release)
        del (links if kind else pins)[k]
    raise ArithmeticError("active-set pivot limit")
