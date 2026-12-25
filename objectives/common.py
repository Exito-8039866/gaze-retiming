from fractions import Fraction as F
from decimal import Decimal as D, localcontext
from pathlib import Path
from types import SimpleNamespace as NS
from itertools import pairwise
import csv,json,hashlib,gzip,os,sys
if not __debug__: raise RuntimeError("Require assertions.")
def serial(x):
    return json.dumps(x,sort_keys=True,separators=(",",":"),default=str,allow_nan=False)
def fp(x):return hashlib.sha256(serial(x).encode("ascii")).hexdigest()
def sha(p):
    with Path(p).open("rb") as h:return hashlib.file_digest(h,"sha256").hexdigest()
def dump(p,v):
    with Path(p).open("x",encoding="utf8") as h:json.dump(v,h,sort_keys=True,indent=2,default=str,allow_nan=False);h.write("\n")
def load(p):return json.loads(Path(p).read_text())
def read(p):
    with Path(p).open(encoding="utf-8-sig",newline="") as h:return list(csv.DictReader(h))
def write(p,rows,names=None):
    with Path(p).open("x",encoding="utf8",newline="") as h:
        fields=names or list(rows[0])
        out=csv.DictWriter(h,fieldnames=fields,lineterminator="\n")
        out.writeheader()
        for r in rows:
            assert set(fields)==set(r),list(set(fields)^set(r))
            out.writerow(r)
def get(p):
    with gzip.open(p,"rt",encoding="ascii") as h:return json.load(h)
def put(p,v):
    with p.open("xb") as h:
        with gzip.GzipFile(filename="",mode="wb",fileobj=h,compresslevel=3,mtime=0) as f:
            f.write(serial(v).encode("ascii"))
    return sha(p)
def dec(x):
    if x is None or x=="":return ""
    if isinstance(x,D):return x
    with localcontext() as ctx:
        ctx.prec=65
        y=F(x)
        return D(y.numerator)/D(y.denominator)
def root(x):
    if x is None or x=="":return ""
    with localcontext() as ctx:
        ctx.prec=65
        return dec(x).sqrt()
def vector(q):return [F(x) for x in q]
def matrix(q):return [vector(row) for row in q]
def flatten(x):return [v for row in x for v in row]
def surface(n,x):
    assert len(x)%n==0
    return [x[k:k+n] for k in range(0,len(x),n)]
def seal(folder):
    f=folder/"FILES.sha256"
    assert not f.exists()
    files=sorted(folder.iterdir())
    assert files and all(x.is_file() and not x.is_symlink() for x in files)
    with f.open("x") as h:
        for x in files:h.write(sha(x)+"  "+x.name+"\n")
    return sha(f)
def verify(folder,expected=None):
    f=folder/"FILES.sha256"
    if expected:assert sha(f)==expected
    items=set()
    for row in f.read_text().splitlines():
        key,name=row.split("  ",1);p=folder/name
        assert name not in items and p.name==name and not p.is_symlink() and sha(p)==key
        items.add(name)
    assert items|{f.name}=={p.name for p in folder.iterdir()}
    return sha(f)
def grid(rec):
    z=NS(t=vector(rec["t"]),d=vector(rec["d"]),g=vector(rec["g"]),h=matrix(rec["h"]),
         r=vector(rec["r"]),s=F(rec["s"]),w=F(rec["w"]),q=matrix(rec["q"]))
    z.m=len(z.t);z.n=len(z.d)
    assert len(z.q)==len(z.h)==len(z.g)==z.m and all(len(v)==z.n for v in z.q+z.h)
    assert z.n==len(z.r)>=2 and min(z.r)>=0 and max(z.r)<=2
    assert 0<=z.d[0]<z.d[-1]<=4 and z.t[0]==0 and z.t[-1]==25
    assert all(a<b for axis in (z.d,z.t) for a,b in pairwise(axis))
    assert min(z.s,z.w)>=0
    assert fp(z.q)==rec["meta"]["Q_sha256"]
    return z
METH=["R","Rrev","Gleicher","K"]
ALL=["Q","P"]+METH
