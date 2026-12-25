"""Post-seal path replay, endpoint checks, and keyed comparison to the independent LP."""
import argparse
import csv
import json
from fractions import Fraction as Q
from pathlib import Path
import traceback
from envelopes import Grid, PAIRS, prove_envelope, prove_witness
from records import TOL, dump, fingerprint, private_read, read, seal, sha, verify, write

ZERO=Q(0)
FIELDS=("b","e","c","q","sum_min","B2_status","delta2")


def array(data):
    return [list(map(Q,row)) for row in data]


def direct_path(z,S,W,k,l,path):
    i,j,tag=path[0]
    assert tag=="point" and 0<=i<z.m and 0<=j<z.n
    x=z.g[i]
    if k==0 and i not in (0,z.m-1):
        x=z.h[i][j]+22
    if k==2:
        x+=z.r[j]
    for a,b,tag in path[1:]:
        assert 0<=a<z.m and 0<=b<z.n
        if tag=="time":
            assert abs(a-i)==1 and b==j
            x=(x-z.h[i][j])+Q(48,5)*abs(z.t[a]-z.t[i])+z.h[a][b]
        elif tag=="width":
            assert i==a and b!=j
            x+=W
        else:
            assert tag=="rate" and a==i and abs(b-j)==1
            x+=abs(z.d[j]-z.d[b])*S
        i,j=a,b
    y=z.g[i]
    if l==0 and i not in (0,z.m-1):
        y=z.h[i][j]-22
    if l==2:
        y-=z.r[j]
    return y-x


def replay(z,proof,priv,S,W):
    assert Q(proof["S"])==S and Q(proof["W"])==W
    assert Q(proof["room"])==z.room
    state=proof["status"]
    if state=="lock_conflict":
        i,j=proof["vertex"]
        assert i in (0,z.m-1) and abs(z.g[i]-z.h[i][j])>22
        return state
    if state not in ("ok","hard_infeasible"):
        return state
    D={pair:Q(v) for pair,v in proof["D"].items()}
    assert len(D)==9
    for k,l in PAIRS:
        name=str(k)+str(l)
        assert direct_path(z,S,W,k,l,proof["paths"][name])==D[name]
    lo,hi=z.boxes()
    if not max(z.r):
        assert proof["identity"] and all(v==0 for v in D.values())
        x=array(priv["identity"])
        assert all(v==z.g[i] for i,row in enumerate(x) for v in row)
        assert all(lo[k][i][j]<=x[i][j]<=hi[k][i][j] for i,j in z.at() for k in range(3))
    else:
        U=[array(a) for a in priv["U"]]
        assert len(U)==3 and fingerprint(U)==proof["upper_sha256"]
        for k,u in enumerate(U):
            prove_envelope(z,u,hi[k],S,W)
            for l in range(3):
                assert max(lo[l][i][j]-u[i][j] for i,j in z.at())==D[str(k)+str(l)]
    if state=="hard_infeasible":
        assert D["00"]>0
        return state
    assert D["00"]<=0
    b,e,c,q,s=[Q(proof[k]) for k in ("b","e","c","q","sum_min")]
    assert min(b,e,c,q)>=0
    assert b==max(ZERO,D["11"]/2,D["10"],D["01"])
    assert e==max(ZERO,D["22"]/2,D["20"],D["02"])
    assert c==max(ZERO,D["12"],D["21"]) and s==max(c,b+e) and q==s-b-e
    assert (proof["B2_status"]=="ok")==(b<=2)
    points={"min_B":(b,s-b),"min_delta":(s-e,e)}
    if b<=2:
        assert Q(proof["delta2"])==max(e,c-2)
        points["cap2"]=(Q(2),Q(proof["delta2"]))
    else:
        assert proof["delta2"] is None
    assert set(points)==set(proof["witnesses"])
    for tag,(B,E) in points.items():
        p=[ZERO,B,E]
        assert all(p[k]+p[l]>=D[str(k)+str(l)] for k,l in PAIRS)
        if max(z.r):
            x=array(priv["X"][tag])
            assert all(x[i][j]==min(U[k][i][j]+p[k] for k in range(3)) for i,j in z.at())
        checked=prove_witness(z,S,W,B,E,x)
        assert fingerprint(checked)==fingerprint(proof["witnesses"][tag])
    return state


def compare_lp(meta,p,lp,failed):
    out=[]
    targets={key:None for key in ("B","delta","sum","fixed2")}
    if p["status"]=="ok":
        targets=dict(B=Q(p["b"]),delta=Q(p["e"]),sum=max(Q(p["b"])+Q(p["e"]),Q(p["c"])),
                     fixed2=None if p["delta2"] is None else Q(p["delta2"]))
    found={v["case"]:v for v in lp["objectives"]}
    assert len(found)==len(lp["objectives"])
    for name,target in targets.items():
        entry=found.get(name,dict(attempts=[],final=dict(state="missing")))
        item=entry["final"]
        predicted="ok" if target is not None else "infeasible"
        if p["status"] not in ("ok","hard_infeasible","lock_conflict"):
            predicted="unresolved"
        ok=predicted==item["state"] and predicted!="unresolved"
        diff=None
        if ok and target is not None:
            diff=abs(target-Q.from_float(item["objective"]))
            ok=diff<=TOL
        row=dict(index=meta["index"],key=meta["key"],component=meta["component"],case=name,
                 expected=predicted,target=target,actual=item["state"],objective=item.get("objective"),
                 difference=diff,difference_decimal=float(diff) if diff is not None else None,
                 ok=int(ok),attempts=len(entry["attempts"]),solver=item.get("method"),rows=item.get("rows"),
                 width_rows=item.get("width_rows"),variables=item.get("variables"),gap=item.get("gap"),
                 stationarity=item.get("stationarity"),primal=item.get("primal"),sign=item.get("sign"))
        out.append(row)
        if not ok or len(entry["attempts"])>1:
            failed.append(dict(phase="linear",row=row,history=entry))
    return out


def main(args):
    for folder in (args.measure,args.vault,args.witnesses,args.linear):
        verify(folder)
    args.out.mkdir(parents=True,exist_ok=False)
    stats=json.loads((args.measure/"stats.json").read_text())
    assert sha(args.vault/"FILES.sha256")==stats["inputs"] and sha(args.witnesses/"FILES.sha256")==stats["witnesses"]
    old=read(args.common)
    lp=json.loads((args.linear/"linear.json").read_text())
    contrasts={v["index"]:v for v in lp}
    assert len(contrasts)==len(lp)==84
    rows,fail,linear,replayed=[],[],[],[]
    with (args.measure/"paths.jsonl").open() as fp:
        for index,(line,ref) in enumerate(zip(fp,old,strict=True)):
            data=json.loads(line)
            meta=data["meta"]
            filename="%04d.json.gz"%index
            saved=private_read(args.witnesses/filename)
            entry=private_read(args.vault/filename)
            assert data==dict(meta=saved["meta"],proofs=saved["proofs"])
            assert all(entry[k]==v for k,v in meta.items()) and meta["index"]==index
            assert all(str(meta[k])==ref[k] for k in ("key","person","split","component","seq"))
            assert all(Q(meta[k])==Q(ref[k]) for k in ("start","end","Rmin","Rmax"))
            z=Grid(**entry["input"])
            assert fingerprint([z.t,z.d,list(map(Q,entry["E"]))])==meta["axes"]
            assert min(z.r)==Q(meta["Rmin"]) and max(z.r)==Q(meta["Rmax"])
            S,W=Q(meta["S"]),Q(meta["W"])
            assert Q(meta["start"])==z.d[0] and Q(meta["end"])==z.d[-1]
            stages={}
            for tag,s,w in (("half",S/2,W/2),("common",ZERO,ZERO),("original",S,W)):
                p=data["proofs"][tag]
                try:
                    status=replay(z,p,saved["private"][tag],s,w)
                except Exception as exc:
                    status="replay_failed"
                    fail.append(dict(index=index,phase=tag,error=type(exc).__name__,
                                lines=[(Path(t.filename).name,t.lineno) for t in traceback.extract_tb(exc.__traceback__)]))
                stages[tag]=status
                if status!="ok":
                    fail.append(dict(index=index,phase=tag,status=status))
                replayed.append(dict(index=index,key=meta["key"],component=meta["component"],stage=tag,
                                     S=s,W=w,state=status,paths=len(p.get("paths",{})),
                                     witnesses=len(p.get("witnesses",{})),digest=fingerprint(p)))
            half,common,original=[data["proofs"][k] for k in ("half","common","original")]
            if ref["hard"]=="1":
                common_ok=stages["common"] in ("lock_conflict","hard_infeasible")
            else:
                common_ok=(stages["common"]=="ok" and Q(common["b"])==Q(ref["D"])
                           and Q(common["e"])==Q(ref["D"])-min(z.r) and Q(common["q"])==0)
            original_ok=(stages["original"]=="ok" and Q(original["b"])==max(z.r)
                         and Q(original["e"])==0 and Q(original["q"])==0)
            if not common_ok or not original_ok:
                fail.append(dict(index=index,phase="endpoint",common=common_ok,original=original_ok))
            row=dict(**meta,S_half=S/2,W_half=W/2,status=stages["half"],original_status=stages["original"],
                     common_status=stages["common"],D=ref["D"],common_b=common.get("b"),
                     common_e=common.get("e"),common_ok=int(common_ok),original_b=original.get("b"),
                     original_e=original.get("e"),original_ok=int(original_ok),lp_count=0,lp_matches=0)
            row.update({k:half.get(k) if stages["half"]=="ok" else None for k in FIELDS})
            if meta["positive"]:
                target=contrasts.pop(index)
                assert (target["key"],target["component"])==(meta["key"],meta["component"])
                v=compare_lp(meta,half,target,fail)
                linear.extend(v)
                row.update(lp_count=len(v),lp_matches=sum(o["ok"] for o in v))
            rows.append(row)
            if (index+1)%100==0:
                print("Replayed",index+1,"components",flush=True)
    assert not contrasts and len(linear)==336 and len(rows)==701 and len(replayed)==2103
    write(args.out/"components.csv",rows)
    write(args.out/"replay.csv",replayed)
    write(args.out/"independent.csv",linear)
    dump(args.out/"exceptions.json",fail)
    gaps=[r["difference"] for r in linear if r["difference"] is not None]
    dump(args.out/"audit.json",dict(components=len(rows),common_hash=sha(args.common),
         common_matches=sum(r["common_ok"] for r in rows),original_matches=sum(r["original_ok"] for r in rows),
         primary_ok=sum(r["status"]=="ok" for r in rows),LP_cases=len(linear),LP_matches=sum(r["ok"] for r in linear),
         comparable=len(gaps),largest_difference=max(gaps,default=None),events=len(fail)))
    seal(args.out)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("measure","vault","linear","witnesses","common","out"):
        p.add_argument("--"+name,type=Path,required=True)
    main(p.parse_args())
