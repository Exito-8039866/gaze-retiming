"""Select seven surfaces at fixed peak error, with a separate private output area."""
from fractions import Fraction as Q
from pathlib import Path
from itertools import pairwise
import argparse
import json
import os
import sys
import traceback

from chains import direct, midpoint, weights, project_prefix, project_active
from certificates import dual, kkt
from records import METHODS, load_references, dump, private_read, private_write, sha, seal


def issue(phase, exc, **fields):
    # Only source locations are public. Never emit vector data via error text.
    trail = [[Path(x.filename).name, x.name, x.lineno] for x in traceback.extract_tb(exc.__traceback__)]
    return dict(phase=phase, error=type(exc).__name__, location=trail, **fields)


def fit_column(t, f, lo, hi, steps, w, seed, exact_target):
    failures = []
    for algorithm in ("prefix", "active"):
        try:
            if exact_target:
                y = list(f)
                ab = ([Q(0)] * len(t), [Q(0)] * len(steps))
                mode, effort = "identity", 0
            else:
                mode = algorithm
                if algorithm == "prefix":
                    y, effort = project_prefix(f, lo, hi, steps, w)
                else:
                    y, effort = project_active(f, lo, hi, steps, w, seed)
                ab = dual(y, f, lo, hi, steps, w)
            obj = kkt(t, f, lo, hi, steps, y, ab)
            return y, dict(mode=mode, effort=effort, failures=failures,
                           nodes=ab[0], links=ab[1], objective=obj)
        except Exception as exc:
            failures.append(issue(algorithm, exc))
            exact_target = False
    return None, dict(mode="unresolved", failures=failures, effort=0)


def select(grid, width, envelope):
    z = grid
    assert z.delta == 0 and z.A == 22 and z.V == Q(48, 5) and z.B == 2
    t, n, m = z.t, z.n, z.m
    cols = {method: [] for method in METHODS[:5]}
    extras = {"min": [], "max": []}
    proofs, errors = [], []
    w = weights(t)
    for j in range(n):
        h = [v[j] for v in z.H]
        f = [x - e for x, e in zip(z.G, h)]
        lo = [v[j] - e for v, e in zip(z.lower, h)]
        hi = [v[j] - e for v, e in zip(z.upper, h)]
        if z.R[j] == 0:
            assert f == lo == hi and all(abs(a - b) <= c for (a, b), c in zip(pairwise(f), z.dv))
            vec = dict.fromkeys(METHODS[:4], f)
            low = high = f
        else:
            vec, low, high = direct(f, lo, hi, z.dv)
        extras["min"].append(low)
        extras["max"].append(high)
        vec["Q"], cert = fit_column(t, f, lo, hi, z.dv, w, vec["F"], z.R[j] == 0)
        proofs.append(cert)
        for method, y in vec.items():
            cols[method].append(None if y is None else [a + e for a, e in zip(y, h, strict=True)])
    X = {method: [list(row) for row in zip(*values, strict=True)]
         for method, values in cols.items() if all(v is not None for v in values)}
    if "Q" not in X:
        extras["partial_Q"] = cols["Q"]
    if max(z.R) == 0:
        assert z.S == width == 0
        extras["lower"] = extras["upper"] = X["F"]
        X["S-only"] = X["SW"] = X["F"]
    else:
        assert z.scan_ok
        try:
            for sign, name in ((1, "upper"), (-1, "lower")):
                data, slack, _ = envelope(z, sign=sign)
                assert slack >= 0
                extras[name] = data
            X["S-only"] = [midpoint(a, b) for a, b in zip(extras["lower"], extras["upper"], strict=True)]
        except Exception as exc:
            errors.append(issue("S-only", exc))
        try:
            data, slack, _ = envelope(z, W=width, sign=1)
            assert slack >= 0
            X["SW"] = data
        except Exception as exc:
            errors.append(issue("SW", exc))
    return X, proofs, extras, errors


def produce(meta, seq, component, g, h, segments, ref, mesh, spread):
    p = mesh.Problem(g, h, segments)
    r, u = ref["rate"], ref["width"]
    s, width = Q(r["M"]), Q(u["W"])
    grid = spread.Grid.public(p, s)
    z = grid
    assert z.d[0] == Q(r["start"]) and z.d[-1] == Q(r["end"])
    assert z.m * z.n == int(r["vertices"]) and z.m - 1 == int(r["playback_steps"])
    assert z.n - 1 == int(r["delay_steps"]) and z.n >= 2
    assert max(z.R) == p.maxR == Q(r["peak_R"]) and max(z.R) <= 2
    assert mesh.digest([p.ts, p.ds, p.E]) == ref["axes"]
    assert p.verify_mesh() == int(r["triangles"]) == 2 * (z.m - 1) * (z.n - 1)
    assert (str(seq), meta["key"], meta["person"], meta["split"], str(component)) == tuple(
        r[k] for k in ("seq", "key", "person", "split", "component"))
    assert min(z.room) >= 0
    X, proofs, extras, errors = select(z, width, spread.upper)
    return dict(key=meta["key"], seq=seq, component=component, t=z.t, d=z.d, E=p.E,
                G=z.G, H=z.H, R=z.R, S=s, W=width, X=X, proofs=proofs, extras=extras, errors=errors)


def execute(args):
    sys.path[:0] = [str(args.package.resolve()), str(args.spread.resolve())]
    import reader
    import mesh
    import spread
    for mod in (reader, mesh, spread):
        folder = args.spread if mod is spread else args.package
        assert Path(mod.__file__).resolve().parent == folder.resolve()
    chosen, refs = load_references(args.analysis, args.widths)
    vault = args.vault
    if not args.resume:
        vault.mkdir(mode=0o700, parents=True, exist_ok=False)
    else:
        assert vault.is_dir() and not (vault / "FILES.sha256").exists()
    files = [Path(__file__).with_name("CONTENTS.sha256"), args.package / "CONTENTS.sha256",
             args.spread / "CONTENTS.sha256", args.analysis / "selection.csv",
             args.analysis / "bounds.jsonl", args.analysis / "components.csv",
             args.widths / "components.csv"]
    inputs = [sha(p) for p in files]
    if args.resume:
        assert json.loads((vault / "source.json").read_text()) == inputs
    else:
        dump(vault / "source.json", inputs)
    print("Verifying public inputs and original ordering", flush=True)
    _, _, _, selected, samples = reader.rebuild(args.data)
    assert [{k: str(v) for k, v in r.items()} for r in selected] == chosen
    assert len(samples) == len(selected) == 700
    order = list(refs)
    count = identity = 0
    for i, meta in enumerate(selected):
        key = meta["key"]
        g, h = samples[key]
        header, cc, _, _, _, _ = reader.reconstruct((i, meta, g, h))
        assert header["key"] == key and len(cc) == header["components"]
        assert all(l[-1][1] < r[0][0] for l, r in pairwise(cc))
        identity += int(header["max_R"] == 0)
        for j, segments in enumerate(cc):
            idx = key, j
            assert order[count] == idx
            ref = refs.pop(idx)
            assert int(ref["rate"]["components"]) == len(cc)
            assert int(ref["rate"]["positive"]) == header["positive"]
            name = "%04d.json.gz" % count
            out = vault / name
            stamp = vault / (name + ".sha256")
            if out.exists() or stamp.exists():
                assert args.resume and out.is_file() and stamp.read_text().strip() == sha(out)
                saved = private_read(out)
                assert (saved["seq"], saved["key"], saved["component"]) == (i, key, j)
            else:
                record = produce(meta, i, j, g, h, segments, ref, mesh, spread)
                code = private_write(out, record)
                with stamp.open("x") as fp:
                    fp.write(code + "\n")
            count += 1
        if (i + 1) % 25 == 0:
            print("windows", i + 1, "components", count, "identity", identity, flush=True)
    assert count == 701 and not refs and identity == 617
    assert [sha(p) for p in files] == inputs
    seal(vault)
    print("Private witnesses sealed", count, sha(vault / "FILES.sha256"), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("package", "spread", "data", "analysis", "widths", "vault"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--resume", action="store_true", help="Skip intact records in an unfinished private directory")
    os.umask(0o077)
    execute(parser.parse_args())


if __name__ == "__main__":
    main()
