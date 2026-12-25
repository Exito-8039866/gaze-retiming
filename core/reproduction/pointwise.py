"""Exact binary64 input, active lines, hard and budget intervals."""
from fractions import Fraction as F
from collections import Counter,defaultdict
from pathlib import Path
import json,csv,math,hashlib,time,itertools
def serial(z):return json.dumps(z,separators=(',',':'),default=str,allow_nan=False)
def digest(z):return hashlib.sha256(serial(z).encode()).hexdigest()
Z=F(0);O=F(1);V=F(48,5);A=22;B=2;N=26
def integer(f):
    assert f.denominator==1
    return f.numerator
def setup(g,h):
    assert len(g)==len(h)==N
    D=2*math.lcm(5,*(f.denominator for f in g+h))
    return (D,[integer(f*D) for f in g],[integer(f*D) for f in h],48*D//5)
def events(raw,k):
    D,g,h,v=raw;out=[]
    for i in range(N):
        def f(m,d):return g[i+m*d]-h[max(i-k-(1-m)*d,0)]
        for m in range(1+int(k<=i<N-1)):
            b=f(m,0);s=f(m,1)-b
            tag='H'+str(i-k) if m else 'G'+str(i)
            c=int(m!=0 or i not in (0,N-1))
            out.append((tag,c,i,m,b,s))
    return out
def region(constraints):
    lo=Z;hi=O;left='unit_left';right='unit_right'
    for b,m,tag in constraints:
        if m==0:
            if b>0:return None,dict(empty=tag,b=b,m=m)
        else:
            v=F(-b,m)
            if m<0 and v>lo:lo=v;left=tag
            if m>0 and v<hi:hi=v;right=tag
    why=dict(lo=lo,hi=hi,left=left,right=right)
    return ((lo,hi) if lo<=hi else None),why
def hard_limits(D,v,nodes):
    locks=[x for x in nodes if x[1]==0];assert len(locks)==2
    out=[]
    for index,(lab,c,i,h,b,m) in enumerate(locks):
        for sig in (-1,1):
            out.append((sig*b-A*D,sig*m,f'angle:{lab}:{sig}'))
            for old,_,j,r,p,q in locks[:index]:
                out.append((sig*(b-p)-v*(i-j),sig*(m-q)-v*(h-r),f'pair:{old}:{lab}:{sig}'))
    return out
def oracle(D,v,nodes,u):
    """Scan with two sign directions and two prior lock flags. Tie slopes kept on both sides."""
    x,y=u.numerator,u.denominator
    best=0;low=high=(0,0,'zero');prefix={};scanned=0
    def offer(b,m,c,tag):
        nonlocal best,low,high,scanned
        if not c:return
        if c==2:
            assert not(b%2 or m%2)
            b//=2;m//=2
        val=b*y+m*x;scanned+=1
        if val>best:low=high=(b,m,tag);best=val
        elif val==best:
            if m<low[1]:low=(b,m,tag)
            if m>high[1]:high=(b,m,tag)
    for lab,c,i,h,b,m in nodes:
        for sig in (-1,1):
            offer(sig*b-A*D,sig*m,c,f'angle:{lab}:{sig}')
            p=sig*b-v*i;q=sig*m-v*h
            for lock in (0,1):
                if c+lock==0:continue
                entry=prefix.get((sig,lock))
                if not entry:continue
                for left in (entry[1:2] if entry[1][1]==entry[2][1] else entry[1:]):
                    t,w,old=left
                    offer(p+t,q+w,c+lock,f'pair:{old}:{lab}:{sig}')
            key=sig,c;entry=prefix.get(key)
            choice=(-p,-q,lab);z=-p*y-q*x
            if entry is None or z>entry[0]:prefix[key]=[z,choice,choice]
            elif z==entry[0]:
                if -q<entry[1][1]:entry[1]=choice
                if -q>entry[2][1]:entry[2]=choice
    return low,high,F(best,y*D),scanned
def build(hard,D,ask):
    samples={};depth=0
    def query(u):
        if u not in samples:samples[u]=ask(u)
        return samples[u]
    def solve(l,r,L,R,level):
        nonlocal depth
        depth=max(depth,level)
        if L[:2]==R[:2]:return [(l,r,L)]
        assert L[1]<R[1],(L,R)
        z=F(L[0]-R[0],R[1]-L[1]);assert l<z<r,(l,r,z,L,R)
        left,right,val,num=query(z)
        base=(L[0]+z*L[1])/D
        assert val>=base and base==(R[0]+z*R[1])/D
        if base==val:return [(l,z,L),(z,r,R)]
        return solve(l,z,L,left,level+1)+solve(z,r,right,R,level+1)
    if not hard:return [],samples,0
    a,b=hard
    if a==b:return [(a,b,query(a)[1])],samples,0
    inn=solve(a,b,query(a)[1],query(b)[0],1)
    out=[]
    for l,r,t in inn:
        if out and out[-1][2][:2]==t[:2]:out[-1]=(out[-1][0],r,out[-1][2])
        else:out.append((l,r,t))
    return out,samples,depth
def clip(z,D):
    out=[];pts=[]
    for a,b,L in z:
        p,m,_=L;v=p-B*D
        if m>0:b=min(b,F(-v,m))
        elif m<0:a=max(a,F(-v,m))
        elif v>0:continue
        if b>a:out.append((a,b,L))
        if b==a:pts.append((a,b,L))
    if out:
        assert all(x[1]==y[0] for x,y in itertools.pairwise(out))
        assert all(out[0][0]<=a<=out[-1][1] for a,_,_ in pts)
    if pts and not out:assert len(set(p[0] for p in pts))==1
    return out or pts[:1]
def span(z):return (z[0][0],z[-1][1]) if z else None
def kind(z):return 'empty' if not z else 'point' if z[0]==z[1] else 'segment'
def knots(z):return sorted({l for a,b,_ in z for l in (a,b)})
def getR(z,u,D):
    v={(p+m*u)/D for a,b,(p,m,t) in z if a<=u<=b}
    assert len(v)==1
    return v.pop()
