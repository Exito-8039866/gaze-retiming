"""Compute exact solutions without opening the comparison tables."""
import argparse
from pathlib import Path
import traceback
from inputs import companion, stream, flatten, LABELS
from closest import closest, verify_paths
from geometry import check


def process(index, z, rec, cert, private):
    lo, hi, edges, pot = z.constraints()
    q = flatten(z.X["Q"])
    ans = closest(lo, hi, q, edges, pot)
    verify_paths(ans, lo, hi, q, edges)
    assert ans["U"] == flatten(z.X["SW"])
    x = dict(z.X, P=z.surface(ans["P"]), Mid=z.surface(ans["Mid"]))
    info = dict(index=index, key=z.key, seq=z.seq, component=z.part, start=z.d[0], end=z.d[-1],
                positive=int(max(z.r)>0), S_star=z.s, W_star=z.w, Rmax=max(z.r),
                axes_sha256=rec.fingerprint([z.t, z.d, z.events]))
    rows = [dict(**info, **check(z, k, x[k], q, rec, cert)) for k in LABELS]
    ref = rows[0]
    assert ref["method"] == "Q" and rows[-1]["method"] == "P"
    assert rows[-1]["change"] == ans["eta"]
    assert bool(ref["stable"]) == (q == ans["P"]) == (ans["eta"] == 0)
    assert all(r["change"] >= ans["eta"] for r in rows if r["stable"])
    if not max(z.r):
        assert all(r["change"] == r["mse"] == r["S"] == r["W"] == 0 for r in rows)
    a, b, c, d = ans["magnitudes"]
    digest = rec.private_write(private/("%04d.json.gz" % index), ans)
    proof = dict(**info, low=a, high=b, pair=c, reverse_pair=d, eta=ans["eta"], paths=ans["paths"],
                 q_stable=ref["stable"], preserved=int(q == ans["P"]), witnesses=digest,
                 negative_edges=sum(w<0 for u,v,w,k in edges), edges=len(edges),
                 hashes={k:rec.fingerprint(ans[k]) for k in ("A","C","L","U","Mid","P")})
    return rows, proof


def main(args):
    rec, cert = companion(args.choices)
    args.out.mkdir(parents=True, exist_ok=False)
    args.private.mkdir(parents=True, exist_ok=False, mode=0o700)
    rows, proofs, exceptions = [], [], []
    for index, z in stream(args.vault, rec):
        try:
            values, evidence = process(index, z, rec, cert, args.private)
        except Exception as exc:
            exceptions.append(dict(index=index, exception=type(exc).__name__,
                    lines=[(Path(t.filename).name, t.name, t.lineno) for t in traceback.extract_tb(exc.__traceback__)]))
            rec.dump(args.out/"failure.json", exceptions)
            raise
        rows.extend(values)
        proofs.append(evidence)
        if (index+1)%50 == 0:
            print("Exact components", index+1, flush=True)
    assert len(rows)==701*len(LABELS) and len(proofs)==701
    assert sum(r["positive"] for r in proofs)==84
    rec.seal(args.private)
    rec.write(args.out/"measures.csv", rows)
    with (args.out/"proofs.jsonl").open("x", encoding="ascii") as fp:
        for entry in proofs:
            fp.write(rec.serial(entry)+"\n")
    rec.dump(args.out/"failures.json",exceptions)
    rec.dump(args.out/"design.json",dict(components=len(proofs), labels=LABELS,
        input_manifest=rec.sha(args.vault/"FILES.sha256"), private_manifest=rec.sha(args.private/"FILES.sha256"),
        area="Sum both triangles in every positive-diagonal cell. Sum integrals and areas before taking a root.",
        units="One delay step is 40 ms. G and change are in degrees. Rate is degrees per delay step.",
        indices="Zero based. Vertex i*n+j indexes a grid point. Vertex m*n+i encodes the minimum on row i.",
        paths="Edges in original orientation. Low and reverse_pair run from vertex to origin. Pair terms include division by two.",
        sources="Q, S-only and SW are the actual witnesses from the sealed selection-rule comparison."))
    rec.seal(args.out)
    print("Sealed exact component outputs", len(rows), rec.sha(args.out/"FILES.sha256"))


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("choices","vault","out","private"):
        p.add_argument("--"+name,required=True,type=Path)
    main(p.parse_args())
