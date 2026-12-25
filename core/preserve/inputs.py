"""Read an immutable choices intermediate. No upstream estimation here."""
from fractions import Fraction as F
from itertools import pairwise
from pathlib import Path
import sys

V = F(48, 5)
LABELS = ("Q", "SW", "S-only", "Mid", "P")
ORIGINAL = LABELS[:3]
TOL = F(1, 10**7)


def companion(folder):
    sys.path.insert(0, str(folder.resolve()))
    import records
    import certificates
    for obj in (records, certificates):
        assert Path(obj.__file__).resolve().parent == folder.resolve()
    records.verify(folder, "CONTENTS.sha256")
    return records, certificates


def matrix(values):
    return [list(map(F, row)) for row in values]


def flatten(x):
    return [a for row in x for a in row]


class Grid:
    def __init__(self, source):
        assert not source["errors"]
        self.key, self.seq, self.part = (source[k] for k in ("key", "seq", "component"))
        self.t, self.d, self.events, self.g, self.r = [list(map(F, source[k])) for k in ("t", "d", "E", "G", "R")]
        self.h = matrix(source["H"])
        self.s, self.w = F(source["S"]), F(source["W"])
        self.X = {k: matrix(source["X"][k]) for k in ORIGINAL}
        t, d, e = self.t, self.d, self.events
        self.m = m = len(t)
        self.n = n = len(d)
        assert m >= 2 and n >= 2 and len(self.g) == m and len(self.r) == n
        assert len(self.h) == m and all(len(row) == n for row in self.h)
        assert all(len(x) == m and all(len(r) == n for r in x) for x in self.X.values())
        assert 0 <= min(self.r) <= max(self.r) <= 2 and min(self.s, self.w) >= 0
        assert t[0] == 0 and t[-1] == 25 and 0 <= d[0] < d[-1] <= 4
        assert e[0] == d[0] and e[-1] == d[-1] and set(e) <= set(d)
        phase = {x - int(x) for x in e} | {F(0), F(1)}
        assert t == sorted({k + a for k in range(25) for a in phase})
        assert d == sorted({k + a for k in range(5) for a in phase if d[0] <= k + a <= d[-1]})
        assert all(a < b for a, b in pairwise(e))
        self.nv = m * n

    def surface(self, flat):
        assert len(flat) == self.nv
        return [flat[i*self.n:(i+1)*self.n] for i in range(self.m)]

    def constraints(self):
        # One auxiliary minimum per row encodes every pairwise width bound.
        # A forward playback edge has true cost V dt + H_new - H_old.
        lo, hi, links = [], [], []
        sw = self.X["SW"]
        pot = flatten(sw) + list(map(min, sw))
        for i in range(self.m):
            hub = self.nv + i
            for j in range(self.n):
                k = i * self.n + j
                radius = self.r[j] if 0 < i < self.m-1 else F(0)
                lo.append(max(self.g[i] - radius, self.h[i][j] - 22))
                hi.append(min(self.g[i] + radius, self.h[i][j] + 22))
                assert lo[k] <= pot[k] <= hi[k]
                if i:
                    v = V * (self.t[i] - self.t[i-1])
                    u = self.h[i][j] - self.h[i-1][j]
                    links.extend([(k-self.n, k, v+u, "t+"), (k, k-self.n, v-u, "t-")])
                if j:
                    v = self.s * (self.d[j] - self.d[j-1])
                    links.extend([(k-1, k, v, "d+"), (k, k-1, v, "d-")])
                links.extend([(k, hub, F(0), "row"), (hub, k, self.w, "width")])
        assert all(pot[v] - pot[u] <= c for u, v, c, _ in links)
        return lo, hi, links, pot


def stream(vault, rec):
    rec.verify(vault)
    assert len(list(vault.glob("*.json.gz"))) == 701
    prior = None
    for index in range(701):
        f = vault / ("%04d.json.gz" % index)
        assert rec.sha(f) == (vault / (f.name + ".sha256")).read_text().strip()
        z = Grid(rec.private_read(f))
        if prior is None or prior.seq != z.seq:
            assert z.seq == (0 if prior is None else prior.seq+1) and z.part == 0
        else:
            assert z.key == prior.key and z.part == prior.part+1 and prior.d[-1] < z.d[0]
        yield index, z
        prior = z
    assert prior.seq == 699
