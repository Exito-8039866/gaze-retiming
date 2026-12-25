"""Replay exact envelopes by row scans. Reconcile the separate LP and frozen tables."""
from fractions import Fraction as F
from pathlib import Path
from itertools import groupby
from collections import Counter
import argparse
import json
from inputs import companion, flatten, LABELS, ORIGINAL, TOL, V, stream
from closest import verify_paths


def scans(z, data, sign):
    # Independent row closure followed by forward and backward time passes.
    # Reversing the time edges is equivalent to changing the sign of H.
    diff = [z.s * (b-a) for a,b in zip(z.d, z.d[1:])]
    def close(row):
        cap = min(row)+z.w
        for j in range(1, z.n):
            row[j] = min(row[j], row[j-1]+diff[j-1])
        for j in range(z.n-2, -1, -1):
            row[j] = min(row[j], row[j+1]+diff[j])
        return [min(r, cap) for r in row]
    x = z.surface([sign*v for v in data])
    x[0] = close(x[0])
    for i in range(1, z.m):
        v = V*(z.t[i]-z.t[i-1])
        dh = [sign*(b-a) for a,b in zip(z.h[i-1],z.h[i])]
        assert max(dh)-min(dh) <= 2*v
        x[i] = close([min(a,b+v+h) for a,b,h in zip(x[i],x[i-1],dh)])
    for i in range(z.m-2,-1,-1):
        v = V*(z.t[i+1]-z.t[i])
        x[i] = close([min(a,b+v+sign*(h-k)) for a,b,h,k in zip(x[i],x[i+1],z.h[i],z.h[i+1])])
    return [sign*a for a in flatten(x)]


def replay(z, rec, proof, saved, computed):
    q = flatten(z.X["Q"])
    low, high = [], []
    for i in range(z.m):
        for j in range(z.n):
            f = z.g[i]-z.h[i][j]
            r = z.r[j] if i and i+1<z.m else F(0)
            low.append(z.h[i][j]+max(F(-22), f-r))
            high.append(z.h[i][j]+min(F(22), f+r))
    lo, hi, links, _ = z.constraints()
    assert (low, high) == (lo, hi)
    val = {name:scans(z, x, sign) for name, x, sign in (
        ("L", low, -1), ("U", high, 1), ("A", q, 1), ("C", q, -1))}
    L, U, A, C = (val[k] for k in ("L","U","A","C"))
    val["Mid"] = [(l+u)/2 for l,u in zip(L,U)]
    val["P"] = [sorted([l,u,(a+c)/2])[1] for l,u,a,c in zip(L,U,A,C)]
    for k, values in val.items():
        assert values == list(map(F, saved[k])) and rec.fingerprint(values) == proof["hashes"][k]
    bounds = [max(l-x for l,x in zip(L,q)), max(x-u for x,u in zip(q,U)),
              max(x-a for x,a in zip(q,A))/2, max(c-x for x,c in zip(q,C))/2]
    assert bounds==[F(proof[k]) for k in ("low","high","pair","reverse_pair")]
    assert bounds[2]==bounds[3]
    eta=max(F(0),*bounds)
    assert eta==F(saved["eta"])==F(proof["eta"])
    assert proof["paths"] == saved["paths"]
    verify_paths(dict(paths=proof["paths"],magnitudes=bounds,eta=eta),low,high,q,links)
    for name in LABELS:
        y = z.X[name] if name in ORIGINAL else z.surface(val[name])
        item = computed[name]
        assert rec.fingerprint(y)==item["solution_sha256"]
        assert F(item["change"])==max(abs(a-b) for a,b in zip(flatten(y),q))
        assert F(item["integral"])==F(item["midpoint_integral"])==F(item["area"])*F(item["mse"])
        assert F(item["area"])==25*(z.d[-1]-z.d[0])
        assert int(item["triangles"])==int(item["quadrature_checks"])==2*(z.m-1)*(z.n-1)
        assert int(item["vertices"])==z.m*z.n
        if z.d[-1]-z.d[0]<1:
            assert item["G_state"]=="not_applicable" and item["G"]==""
        else:
            i,j,k=[int(item[key]) for key in ("G_row","G_left","G_right")]
            assert z.d[k]-z.d[j]==1 and abs(y[i][j]-y[i][k])==F(item["G"])
            assert F(item["G"]) <= min(F(item["S"]),F(item["W"]))
    assert F(computed["P"]["change"])==eta
    assert (computed["Q"]["stable"]=="1")== (eta==0) == (computed["Q"]["solution_sha256"]==computed["P"]["solution_sha256"])
    return eta


def compare_lp(ix, z, lp, eta, issues):
    assert lp["key"]==z.key and lp["component"]==z.part and lp["index"]==ix
    assert lp["counts"]["all_width"]==z.m*z.n*(z.n-1)
    final=lp["final"]
    good=final["state"]=="ok"
    diff=abs(F.from_float(final["objective"])-eta) if good else None
    matched=bool(good and diff<=TOL)
    if not matched or len(lp["attempts"])>1:
        issues.append(dict(index=ix,kind="ordinary",matched=matched,attempts=lp["attempts"]))
    return dict(index=ix,key=z.key,component=z.part,state=final["state"],ok=int(matched),eta=eta,
                objective=final.get("objective"),difference=diff,decimal_difference=float(diff) if good else None,
                attempts=len(lp["attempts"]),method=final["method"],variables=lp["variables"],rows=lp["rows"],
                width_rows=lp["counts"]["all_width"],primal=final.get("primal"),gap=final.get("gap"),
                sign=final.get("sign"),stationarity=final.get("stationarity"))


def main(args):
    rec, _ = companion(args.choices)
    for folder in (args.exact,args.private,args.linear):
        rec.verify(folder)
    args.out.mkdir(parents=True,exist_ok=False)
    design=json.loads((args.exact/"design.json").read_text())
    assert rec.sha(args.private/"FILES.sha256")==design["private_manifest"]
    assert rec.sha(args.vault/"FILES.sha256")==design["input_manifest"]
    original=rec.read(args.components)
    windows=rec.read(args.windows)
    assert len(original)==701*7 and len(windows)==700*7
    before={(r["key"],int(r["component"]),r["method"]):r for r in original if r["method"] in ORIGINAL}
    old={(r["key"],r["method"]):r for r in windows if r["method"] in ORIGINAL}
    assert len(before)==701*3 and len(old)==700*3
    data=rec.read(args.exact/"measures.csv")
    proofs=[json.loads(line) for line in (args.exact/"proofs.jsonl").read_text().splitlines()]
    numeric=json.loads((args.linear/"ordinary.json").read_text())
    lp={v["index"]:v for v in numeric}
    assert len(data)==701*5 and len(proofs)==701 and len(lp)==len(numeric)==84
    checked, ordinary, errors, rows = [], [], [], []
    for ix,z in stream(args.vault,rec):
        values=data[ix*5:ix*5+5]
        assert [v["method"] for v in values]==list(LABELS)
        result={r["method"]:r for r in values}
        for v in values:
            assert (int(v["index"]),v["key"],int(v["seq"]),int(v["component"]))==(ix,z.key,z.seq,z.part)
            assert (F(v["start"]),F(v["end"]),F(v["S_star"]),F(v["W_star"]))==(z.d[0],z.d[-1],z.s,z.w)
        proof=proofs[ix]
        assert (proof["index"],proof["key"],proof["component"])==(ix,z.key,z.part)
        priv=args.private/("%04d.json.gz"%ix)
        assert proof["witnesses"]==rec.sha(priv)
        eta=replay(z, rec, proof, rec.private_read(priv), result)
        for k in ORIGINAL:
            r=before.pop((z.key,z.part,k))
            v=result[k]
            assert r["status"]=="ok"
            for col in ("seq","key","component","positive","start","end","S_star","W_star","Rmax",
                        "S","W","axes_sha256","solution_sha256","vertices","triangles"):
                assert v[col]==r[col],(ix,k,col)
            assert (r["split"],r["person"])==(old[z.key,k]["split"],old[z.key,k]["person"])
        if max(z.r):
            num=compare_lp(ix,z,lp.pop(ix),eta,errors)
            ordinary.append(num)
            ok=num["ok"]
        else:
            assert ix not in lp and eta==0
            ok=1
        for r in values:
            row=dict(**r,person=old[z.key,"Q"]["person"],split=old[z.key,"Q"]["split"],
                     eta=eta,eta_ok=ok,prior_q_rate_high=int(F(result["Q"]["S"])>z.s))
            rows.append(row)
        checked.append(dict(index=ix,key=z.key,component=z.part,eta=eta,eta_ok=ok,
                            preserved=proof["preserved"],min_change=proof["eta"],negative_edges=proof["negative_edges"],
                            prior_digests=3,independent_envelopes=4,verified_bounds=4,methods=5,
                            q_stable=proof["q_stable"],s_only_stable=result["S-only"]["stable"]))
        if (ix+1)%100==0:
            print("Independently verified", ix+1, flush=True)
    assert not before and not lp and len(ordinary)==84
    for key, it in groupby(rows,lambda r:r["key"]):
        block=list(it)
        for k in ORIGINAL:
            r=old.pop((key,k))
            assert r["status"]=="ok" and len(block)==5*int(r["components"])
            for col in ("S","W","S_star","W_star"):
                assert F(r[col])==max(F(v[col]) for v in block if v["method"]==k)
            assert int(r["positive"])==max(int(v["positive"]) for v in block)
    assert not old
    rec.write(args.out/"components.csv",rows)
    rec.write(args.out/"replay.csv",checked)
    rec.write(args.out/"independent.csv",ordinary)
    rec.dump(args.out/"issues.json",errors)
    rec.dump(args.out/"audit.json",dict(components=len(checked),old_component_matches=2103,old_window_matches=2100,
        envelope_checks=sum(x["independent_envelopes"] for x in checked),
        ordinary=len(ordinary),matched=sum(r["ok"] for r in ordinary),
        largest_difference=max((r["difference"] for r in ordinary if r["difference"] is not None),default=None),
        stable_q=sum(r["q_stable"] for r in checked),preserved=sum(r["preserved"] for r in checked),
        unstable_s_only=sum(int(r["s_only_stable"])==0 for r in checked),issues=len(errors),
        quadrature_checks=sum(int(r["quadrature_checks"]) for r in rows),
        source_components=rec.sha(args.components),source_windows=rec.sha(args.windows),
        manifest_exact=rec.sha(args.exact/"FILES.sha256"),manifest_linear=rec.sha(args.linear/"FILES.sha256")))
    rec.seal(args.out)
    print("Check complete",len(ordinary),"independent LPs",len(errors),"events")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("choices","vault","exact","private","linear","components","windows","out"):
        p.add_argument("--"+name,type=Path,required=True)
    main(p.parse_args())
