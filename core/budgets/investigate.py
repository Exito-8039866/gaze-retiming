"""Freeze the original input order, then evaluate the three predeclared limits."""
import argparse
from collections import Counter
from fractions import Fraction as Q
from itertools import pairwise
from pathlib import Path
import os
import sys
import traceback
from envelopes import Grid, analyse
from records import dump, fingerprint, load_references, private_write, private_read, seal, serial, sha


def guarded(z,S,W):
    try:
        return analyse(z,S,W)
    except Exception as exc:
        return dict(status="unresolved",S=S,W=W,error=type(exc).__name__,
                    lines=[(Path(t.filename).name,t.lineno) for t in traceback.extract_tb(exc.__traceback__)]),{}


def build_grid(g,h,pieces,ref,mesh,spread):
    r,u=ref["rate"],ref["width"]
    src=mesh.Problem(g,h,pieces)
    old=spread.Grid.public(src,Q(r["M"]))
    assert old.V==Q(48,5) and old.A==22 and old.B==2 and old.delta==0
    assert old.d[0]==Q(r["start"]) and old.d[-1]==Q(r["end"]) and old.t[-1]==25
    assert int(r["vertices"])==old.m*old.n and old.n>=2 and max(old.R)==Q(r["peak_R"])
    assert mesh.digest([src.ts,src.ds,src.E])==ref["axes"]
    assert src.verify_mesh()==int(r["triangles"])==2*(old.m-1)*(old.n-1)
    assert Q(u["S"])==old.S
    return Grid(old.t,old.d,old.G,old.H,old.R),src.E


def store_or_check(path,record,resume):
    stamp=path.with_suffix(".sha256")
    if path.exists() or stamp.exists():
        assert resume and sha(path)==stamp.read_text().strip()
        assert fingerprint(private_read(path))==fingerprint(record)
    else:
        digest=private_write(path,record)
        with stamp.open("x") as fp:
            fp.write(digest+"\n")


def run(args):
    sys.path[:0]=[str(args.package.resolve()),str(args.spread.resolve())]
    import reader
    import mesh
    import spread
    for mod in (reader,mesh,spread):
        assert Path(mod.__file__).resolve().parent==(args.spread if mod is spread else args.package).resolve()
    chosen,refs=load_references(args.analysis,args.widths)
    order=list(refs)
    roots=(args.vault,args.witnesses,args.out)
    for root in roots:
        if not args.resume:
            root.mkdir(mode=0o700,parents=True,exist_ok=False)
        else:
            assert root.is_dir() and not (root/"FILES.sha256").exists()
    pins=[Path(__file__).with_name("CONTENTS.sha256"),args.package/"CONTENTS.sha256",
          args.spread/"CONTENTS.sha256",args.analysis/"selection.csv",args.analysis/"components.csv",
          args.analysis/"bounds.jsonl",args.widths/"components.csv"]
    mapping=[sha(p) for p in pins]
    if args.resume:
        assert (args.vault/"inputs.txt").read_text().strip()==fingerprint(mapping)
    else:
        with (args.vault/"inputs.txt").open("x") as fp:
            fp.write(fingerprint(mapping)+"\n")
    _,_,_,selected,samples=reader.rebuild(args.data)
    assert [{k:str(v) for k,v in z.items()} for z in selected]==chosen
    assert len(samples)==len(selected)==700
    index=identity=0
    meta_rows=[]
    for seq,meta in enumerate(selected):
        key=meta["key"]
        g,h=samples[key]
        info,cc,_,_,_,_=reader.reconstruct((seq,meta,g,h))
        assert info["key"]==key and cc and all(a[-1][1]<b[0][0] for a,b in pairwise(cc))
        for j,segments in enumerate(cc):
            assert order[index]==(key,j)
            ref=refs.pop((key,j))
            rate=ref["rate"]
            assert int(rate["seq"])==seq and int(rate["components"])==len(cc)
            assert info["positive"]==int(rate["positive"])
            assert all(meta[k]==rate[k] for k in ("key","person","split"))
            z,E=build_grid(g,h,segments,ref,mesh,spread)
            S,W=Q(rate["M"]),Q(ref["width"]["W"])
            assert min(S,W)>=0
            if not max(z.r):
                assert S==W==0
                identity+=1
            rec=dict(index=index,seq=seq,key=key,component=j,S=S,W=W,
                     split=meta["split"],person=meta["person"],start=z.d[0],end=z.d[-1],
                     positive=int(max(z.r)>0),positive_window=info["positive"],axes=ref["axes"],
                     Rmin=min(z.r),Rmax=max(z.r),rows=z.m,cols=z.n,triangles=int(rate["triangles"]))
            store_or_check(args.vault/("%04d.json.gz"%index),dict(**rec,E=E,input=z.raw()),args.resume)
            meta_rows.append(rec)
            index+=1
        if (seq+1)%50==0:
            print("Reconstructed windows",seq+1,"components",index,flush=True)
    assert index==701 and not refs and identity==617
    counts=Counter()
    failures=[]
    for rec in meta_rows:
        index=rec["index"]
        filename="%04d.json.gz"%index
        path=args.witnesses/filename
        stamp=path.with_suffix(".sha256")
        S,W=rec["S"],rec["W"]
        if path.exists() or stamp.exists():
            assert args.resume and sha(path)==stamp.read_text().strip()
            saved=private_read(path)
            assert fingerprint(saved["meta"])==fingerprint(rec)
            proofs=saved["proofs"]
        else:
            data=private_read(args.vault/filename)
            z=Grid(**data["input"])
            proofs,private={},{}
            for tag,s,w in (("half",S/2,W/2),("common",Q(0),Q(0)),("original",S,W)):
                proofs[tag],private[tag]=guarded(z,s,w)
            store_or_check(path,dict(meta=rec,proofs=proofs,private=private),False)
        for tag,proof in proofs.items():
            counts[tag+"/"+proof["status"]]+=1
            if proof["status"]!="ok":
                failures.append(dict(index=index,tag=tag,proof=proof))
        if (index+1)%50==0:
            print("Analytic components",index+1,"non-ok checks",len(failures),flush=True)
    assert [sha(p) for p in pins]==mapping
    seal(args.vault)
    seal(args.witnesses)
    with (args.out/"paths.jsonl").open("x") as fp:
        for rec in meta_rows:
            saved=private_read(args.witnesses/("%04d.json.gz"%rec["index"]))
            fp.write(serial(dict(meta=rec,proofs=saved["proofs"]))+"\n")
    dump(args.out/"failures.json",failures)
    dump(args.out/"stats.json",dict(counts=counts,identity=identity,
         source=fingerprint(mapping),inputs=sha(args.vault/"FILES.sha256"),
         witnesses=sha(args.witnesses/"FILES.sha256"),vertices=sum(m["rows"]*m["cols"] for m in meta_rows)))
    seal(args.out)
    print("Analytic claims sealed",counts,flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("package","spread","data","analysis","widths","out","vault","witnesses"):
        p.add_argument("--"+name,type=Path,required=True)
    p.add_argument("--resume",action="store_true")
    os.umask(0o077)
    run(p.parse_args())
