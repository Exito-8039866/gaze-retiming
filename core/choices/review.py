"""Reopen sealed witnesses and verify every choice without any selection code."""
import argparse
from collections import Counter
from fractions import Fraction as Q
from itertools import pairwise
from pathlib import Path
import traceback

from certificates import kkt, measure, extremal_chain, sequential, extrema
from records import METHODS, TOL, dump, fingerprint, load_references, private_read, seal, sha, verify, write


def vector(values):
    return list(map(Q, values))


def matrix(values):
    return list(map(vector, values))


def location(exc):
    return dict(error=type(exc).__name__, trace=[
        [Path(s.filename).name, s.name, s.lineno] for s in traceback.extract_tb(exc.__traceback__)])


def inspect_component(obj, ref, qrows, issues):
    r, u = ref["rate"], ref["width"]
    key, j = obj["key"], obj["component"]
    assert (key, j, obj["seq"]) == (r["key"], int(r["component"]), int(r["seq"]))
    prefix = dict(seq=obj["seq"], split=r["split"], person=r["person"], key=key,
                  component=j, start=r["start"], end=r["end"], positive=int(r["component_Rpos"]),
                  positive_window=int(r["positive"]))
    s, width = Q(r["M"]), Q(u["W"])
    t, d, e = [vector(obj[k]) for k in ("t", "d", "E")]
    g, h, R = vector(obj["G"]), matrix(obj["H"]), vector(obj["R"])
    m, n = len(t), len(d)
    assert t[0] == 0 and t[-1] == 25 and d[0] == Q(r["start"]) and d[-1] == Q(r["end"])
    assert Q(obj["S"]) == s and Q(obj["W"]) == width
    assert max(R) == Q(r["peak_R"]) and prefix["positive"] == int(max(R) > 0)
    assert fingerprint([t, d, e]) == ref["axes"] and set(e) <= set(d)
    assert len(obj["proofs"]) == n and m*n == int(r["vertices"])
    steps = [Q(48, 5) * (b-a) for a, b in pairwise(t)]
    dt = min(b-a for a, b in pairwise(t))
    dd = min(b-a for a, b in pairwise(d))
    assert dt == Q(r["dt_min"]) and dd == Q(r["dd_min"])
    X = {name: matrix(rows) for name, rows in obj["X"].items()}
    extra = obj["extras"]
    invalid = set()
    for failure in obj["errors"]:
        issues.append(dict(key=key, component=j, **failure))
        invalid.add(failure["phase"])
    for k, cert in enumerate(obj["proofs"]):
        colid = dict(key=key, component=j, column=k)
        f = [g[i] - h[i][k] for i in range(m)]
        cap = [Q(0)] + [min(Q(2), R[k])] * (m-2) + [Q(0)]
        lo = [max(Q(-22), a-b) for a, b in zip(f, cap)]
        hi = [min(Q(22), a+b) for a, b in zip(f, cap)]

        def local(method):
            return [X[method][i][k] - h[i][k] for i in range(m)]

        for name in METHODS[:4]:
            try:
                y = local(name)
                if name == "F":
                    sequential(y, f, lo, hi, steps)
                elif name == "B":
                    sequential(y[::-1], f[::-1], lo[::-1], hi[::-1], steps[::-1])
                elif name == "M":
                    a, b = (vector(extra[tag][k]) for tag in ("min", "max"))
                    extremal_chain(a, lo, hi, steps, -1)
                    extremal_chain(b, lo, hi, steps, 1)
                    assert all(2*v == l+u for v, l, u in zip(y, a, b, strict=True))
                else:
                    assert all(2*v == l+u for v, l, u in zip(y, local("F"), local("B"), strict=True))
            except Exception as exc:
                issues.append(dict(**colid, phase=name, **location(exc)))
                invalid.add(name)
        for failure in cert["failures"]:
            issues.append(dict(**colid, recovery=cert["mode"], **failure))
        record = dict(**colid, solver=cert["mode"], effort=cert["effort"],
                      attempts_failed=len(cert["failures"]), rows=m, dt_min=dt, dd_min=dd,
                      short_dt=int(dt < TOL), short_dd=int(dd < TOL),
                      ok=0, primal_violation="", dual_violation="", stationarity="",
                      complementarity="", dual_gap="", bound_reactions="", speed_reactions="",
                      primal_sha256="", dual_sha256="", objective_sha256="")
        if cert["mode"] == "unresolved":
            invalid.add("Q")
        else:
            try:
                y = (local("Q") if "Q" in X else
                     [Q(val)-row[k] for val, row in zip(extra["partial_Q"][k], h, strict=True)])
                a, b = vector(cert["nodes"]), vector(cert["links"])
                objval = kkt(t, f, lo, hi, steps, y, (a, b))
                assert objval == Q(cert["objective"])
                record.update(ok=1, primal_violation=0, dual_violation=0, stationarity=0,
                              complementarity=0, dual_gap=0, bound_reactions=sum(map(bool, a)),
                              speed_reactions=sum(map(bool, b)), primal_sha256=fingerprint(y),
                              dual_sha256=fingerprint([a, b]), objective_sha256=fingerprint(objval))
            except Exception as exc:
                issues.append(dict(**colid, phase="Q", **location(exc)))
                invalid.add("Q")
        qrows.append(record)
    rows = []
    for method in METHODS:
        item = dict(**prefix, method=method, S_star=s, W_star=width, Rmax=max(R),
                    axes_sha256=ref["axes"], dt_min=dt, dd_min=dd, short_grid=int(min(dt, dd) < TOL),
                    status="unresolved", S="", W="", S_row="", S_left="", S_dd="",
                    W_row="", W_low="", W_high="", max_eye_speed="", speed_row="", speed_col="",
                    peak_columns="", vertices="", time_links="", delay_links="", triangles="",
                    solution_sha256="", reference_match="", extremal_vertices="", P_profile_match="")
        if method in X:
            try:
                x = X[method]
                digest = fingerprint(x)
                checks = measure(t, d, g, h, R, x)
                assert checks["triangles"] == int(r["triangles"])
                item["solution_sha256"] = digest
                if not max(R):
                    assert all(v == g[i] for i, row in enumerate(x) for v in row)
                    assert checks["S"] == checks["W"] == s == width == 0
                if method == "S-only":
                    bottom, top = matrix(extra["lower"]), matrix(extra["upper"])
                    hits = 0
                    for sign, y in ((-1, bottom), (1, top)):
                        assert measure(t, d, g, h, R, y)["S"] == s
                        hits += extrema(t, d, g, h, R, y, sign, s)
                    item["extremal_vertices"] = hits
                    assert all(l <= a <= h0 and l+h0 == 2*a for low, row, high in
                               zip(bottom, x, top, strict=True) for l, a, h0 in zip(low, row, high, strict=True))
                    profile = [max(Q(0), max(a)-min(b)) for a, b in zip(bottom, top)]
                    item["P_profile_match"] = int(fingerprint(profile) == u["P_profile"])
                    assert item["P_profile_match"] and max(profile) == Q(u["P"])
                    assert checks["S"] == s
                if method == "SW":
                    item["reference_match"] = int(digest == u["solution"])
                    item["extremal_vertices"] = extrema(t, d, g, h, R, x, 1, s, width)
                    if not item["reference_match"] or (checks["S"], checks["W"]) != (s, width):
                        issues.append(dict(key=key, component=j, phase="SW-reference",
                                           measured_S=checks["S"], measured_W=checks["W"],
                                           original_S=s, original_W=width, solution=digest,
                                           original_solution=u["solution"]))
                        invalid.add(method)
                if checks["S"] < s or (checks["S"] == s and checks["W"] < width):
                    issues.append(dict(key=key, component=j, phase="reference-contradiction",
                                       method=method, S=checks["S"], W=checks["W"], original_S=s, original_W=width))
                if method not in invalid:
                    item.update(status="ok", **checks)
            except Exception as exc:
                issues.append(dict(key=key, component=j, phase=method, **location(exc)))
        rows.append(item)
    return rows


def review(args):
    verify(args.vault)
    chosen, refs = load_references(args.analysis, args.widths)
    args.out.mkdir(parents=True, exist_ok=False)
    rows, qrows, issues = [], [], []
    for i, ref in enumerate(refs.values()):
        p = args.vault / ("%04d.json.gz" % i)
        assert sha(p) == (args.vault / (p.name + ".sha256")).read_text().strip()
        rows.extend(inspect_component(private_read(p), ref, qrows, issues))
        if (i + 1) % 50 == 0:
            print("Verified components", i+1, "issues", len(issues), flush=True)
    assert len(chosen) == 700 and len(rows) == 701*len(METHODS)
    assert len(qrows) == sum(int(ref["rate"]["delay_steps"])+1 for ref in refs.values())
    write(args.out / "components.csv", rows)
    write(args.out / "q_certificates.csv", qrows)
    write(args.out / "short_steps.csv", [r for r in rows if r["short_grid"]], list(rows[0]))
    dump(args.out / "exceptions.json", issues)
    stats = dict(components=len(refs), methods=list(METHODS), columns=len(qrows),
                 unresolved=dict(Counter(r["method"] for r in rows if r["status"] != "ok")),
                 q_solver=dict(Counter(r["solver"] for r in qrows)),
                 q_unresolved=sum(not r["ok"] for r in qrows),
                 q_short_dt=sum(r["short_dt"] for r in qrows), q_short_dd=sum(r["short_dd"] for r in qrows),
                 q_failed_attempts=sum(r["attempts_failed"] for r in qrows),
                 issues=len(issues), private_digest=sha(args.vault / "FILES.sha256"),
                 reference_matches=sum(r["reference_match"] == 1 for r in rows),
                 profile_matches=sum(r["P_profile_match"] == 1 for r in rows))
    dump(args.out / "verification.json", stats)
    seal(args.out)
    print(stats, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for field in ("vault", "analysis", "widths", "out"):
        p.add_argument("--"+field, type=Path, required=True)
    review(p.parse_args())
