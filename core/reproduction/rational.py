"""Exact evidence utilities. HiGHS supplies a numerical candidate. Certify it over rationals."""
from fractions import Fraction as F
import math,datetime,hashlib,json,csv,sys,pathlib,collections,os,itertools
from collections import defaultdict,Counter,namedtuple
from pathlib import Path
from scipy.sparse import coo_matrix
from scipy.optimize import linprog
import numpy as np
Z=F(0);O=F(1);V=F(48,5);A=F(22);B=F(2);EPS=F(1,10**7)
def now():return datetime.datetime.now().astimezone().isoformat()
def dump(fn,obj):
    with open(fn,'x',encoding='utf-8') as f:json.dump(obj,f,default=str,allow_nan=False,indent=1);f.write('\n')
def ser(z):return json.dumps(z,separators=(',',':'),default=str,allow_nan=False)
def digest(z):return hashlib.sha256(ser(z).encode()).hexdigest()
def read(f):
    with open(f,encoding='utf-8-sig',newline='') as src:return list(csv.DictReader(src))
def save(fn,rows,cols=None):
    with open(fn,'x',newline='') as f:
        w=csv.DictWriter(f,fieldnames=cols or list(rows[0]))
        w.writeheader();w.writerows(rows)
def dot(r,x):return sum((a*x[j] for j,a in r.items()),Z)
def lin(*v):
    r={}
    for j,c in v:
        if c:r[j]=r.get(j,Z)+F(c)
    return {j:c for j,c in r.items() if c}
def addmul(row,r,w):
    if not w:return
    for j,x in r.items():
        a=row.get(j,Z)+x*w
        if a:row[j]=a
        else:row.pop(j,None)
def system(rows,n):
    piv={};basis=[]
    for ix,s,b in rows:
        r=dict(s)
        while r:
            i=min(r);v=r.pop(i)
            if i not in piv:
                piv[i]=({k:x/v for k,x in r.items()},b/v);basis.append(ix)
                break
            a,u=piv[i];addmul(r,a,-v);b-=v*u
        else:
            if b and ix is None:return None,[]
        if len(piv)==n:break
    if len(piv)!=n:return None,basis
    x=[Z]*n
    for i in reversed(range(n)):
        a,b=piv[i];x[i]=b-dot(a,x)
    return x,basis
class LP:
    """Variables 0..n-2 = X, last = S or R. Each row is tagged. No hidden bounds."""
    def __init__(self,n):
        self.n=n;self.obj=n-1;self.rows=[];self.known={}
        self.push('nonnegative',{n-1:-O},Z)
    def push(self,name,row,b):
        self.rows.append((name,row,F(b)))
    def cap(self,name,j,lo,hi):
        assert lo<=hi
        a,b=self.known.get(j,(lo,hi));self.known[j]=(max(a,lo),min(b,hi))
        self.push(name+'+', {j:O},hi);self.push(name+'-', {j:-O},-lo)
    def absolute(self,name,r,center,limit,relax=Z):
        for s in (1,-1):
            a={i:s*x for i,x in r.items()}
            if relax:a[self.obj]=-F(relax)
            self.push(name+('+' if s==1 else '-'),a,limit+s*center)
    def raw(self):
        row=[];col=[];v=[];rhs=[]
        for k,(_,r,b) in enumerate(self.rows):
            rhs.append(float(b))
            for j,x in r.items():row.append(k);col.append(j);v.append(float(x))
        mat=coo_matrix((v,(row,col)),shape=(len(rhs),self.n)).tocsr()
        cost=np.zeros(self.n);cost[-1]=1.
        ans=linprog(cost,A_ub=mat,b_ub=rhs,bounds=(None,None),method='highs-ds',
            options=dict(dual_feasibility_tolerance=1e-9,primal_feasibility_tolerance=1e-9,presolve=True))
        if not ans.success:raise ArithmeticError((int(ans.status),ans.message))
        return ans,dict(value=float(ans.fun),status=int(ans.status),iterations=int(ans.nit),
             violation=max(0.,float((mat @ ans.x-rhs).max())),variables=self.n,rows=len(self.rows))
    def recover(self,ans):
        """Select candidate active equations, repair in deterministic order. Never modify constraints."""
        mu=ans.ineqlin.marginals
        order=sorted(range(len(self.rows)),key=lambda i:(mu[i]>=0,abs(ans.slack[i]),i))
        prefer=[];hist=[];seen=set()
        for iteration in range(14):
            equations=((i,self.rows[i][1],self.rows[i][2]) for i in prefer+order)
            x,basis=system(equations,self.n)
            if x is None or tuple(basis) in seen:break
            seen.add(tuple(basis))
            d,i=max((dot(row,x)-b,i) for i,(lab,row,b) in enumerate(self.rows))
            if d<=0:return x,basis,hist
            hist.append((i,d));prefer=list(dict.fromkeys([i]+prefer))
        return None,[],hist
    def dual(self,ans):
        support=[i for i,w in enumerate(ans.ineqlin.marginals) if w<0]
        rr=[{} for _ in range(self.n)]
        for k,i in enumerate(support):
            for j,x in self.rows[i][1].items():rr[j][k]=x
        eqs=[(None,r,F(j==self.obj)) for j,r in enumerate(rr)]
        dual,_=system(eqs,len(support)) if support else ([],[])
        exact=dual is not None and all(x<=0 for x in dual) and all(dot(row,dual)==rhs for _,row,rhs in eqs)
        if not exact:
            dual=[F(float(ans.ineqlin.marginals[i])) for i in support]
            # Normalize a sign-preserving numeric dual if it overuses the S coordinate.
            # Rows use -relax*S, so actual product is positive.
            weighted=sum((v*self.rows[i][1].get(self.obj,Z) for i,v in zip(support,dual)),Z)
            if weighted>1:dual=[v/weighted for v in dual]
        cert=self.certify_dual(list(zip(support,dual)));cert['stationary']=exact
        return cert
    def certify_dual(self,pairs):
        rr={self.obj:O};base=Z
        for i,v in pairs:
            assert v<=0
            _,row,b=self.rows[i];addmul(rr,row,-v);base+=v*b
        assert rr.get(self.obj,Z)>=0
        adj=Z
        for i,a in rr.items():
            if i==self.obj:continue
            lo,hi=self.known[i];assert lo<=hi
            adj+=min(lo*a,hi*a)
        return dict(base=base,correction=adj,lb=max(Z,base+adj),residual=rr,weights=pairs)
    def feasible(self,x):
        assert len(x)==self.n
        return max(dot(row,x)-b for _,row,b in self.rows)<=0
    def solve(self,project=None,store_raw=False):
        ans,meta=self.raw();dual=self.dual(ans);x,basis,hist=self.recover(ans)
        recomputed=False
        if x is None:
            if project is None:raise ArithmeticError('rational primal reconstruction failed')
            x=project([F(float(v)) for v in ans.x])
            recomputed=True
        assert self.feasible(x) and x[-1]>=dual['lb']
        out=dict(numeric=meta,dual=dual,lb=dual['lb'],ub=x[-1],primal=x,exact=x[-1]==dual['lb'],
           basis=basis,repair=hist,projection=recomputed,max_numeric_gap=float(abs(F(ans.fun)-x[-1])))
        if store_raw:out.update(raw_primal=ans.x.tolist(),raw_dual=ans.ineqlin.marginals.tolist())
        return out
Edge=namedtuple('Edge','u v b c origin')
def pack_cycle(edges,cycle):
    assert cycle and all(edges[i].v==edges[j].u for i,j in zip(cycle,cycle[1:]+cycle[:1]))
    b=sum((edges[i].b for i in cycle),Z);c=sum((edges[i].c for i in cycle),Z)
    return dict(b=b,c=c,lower=-b/c if c else None,rows=[dict(index=i,**edges[i]._asdict()) for i in cycle])
def optimize_graph(n,edges):
    """All-source Bellman-Ford. Integer relaxation at exact rational delta.
    A negative cycle with positive slope raises delta to its own exact zero.
    A cycle with no slope certifies infeasibility even with unbounded delta."""
    den=math.lcm(*(e.b.denominator for e in edges),*(e.c.denominator for e in edges))
    integer=[(i,e.u,e.v,e.b.numerator*(den//e.b.denominator),e.c.numerator*(den//e.c.denominator)) for i,e in enumerate(edges)]
    def potentials(delta,onlyhard=False):
        dn=delta.denominator;nu=delta.numerator
        table=[(i,u,v,b*dn+c*nu) for i,u,v,b,c in integer if not onlyhard or not c]
        dist=[0]*n;pred=[None]*n
        for _ in range(n):
            mark=None
            for idx,u,v,bound in table:
                cost=dist[u]+bound
                if cost<dist[v]:dist[v]=cost;pred[v]=idx;mark=v
            if mark is None:return [F(x-dist[0],den*dn) for x in dist],None
        for _ in range(n):mark=edges[pred[mark]].u
        index=mark;cycle=[]
        while True:
            pred_edge=pred[index];assert edges[pred_edge].v==index
            cycle.append(pred_edge);index=edges[pred_edge].u
            if index==mark:break
            assert len(cycle)<n
        witness=pack_cycle(edges,list(reversed(cycle)))
        assert witness['b']+delta*witness['c']<0
        return None,witness
    _,failure=potentials(Z,True)
    if failure:
        assert failure['c']==0 and failure['b']<0
        return dict(status='hard',cycle=failure,delta=None,steps=0)
    delta=Z;lower=None;trail=[]
    for iteration in range(4096):
        z,bad=potentials(delta)
        if z is not None:
            assert z[0]==0 and all(z[e.v]-z[e.u]<=e.b+e.c*delta for e in edges)
            if delta>0:assert lower and lower['c']>0 and lower['b']+lower['c']*delta==0
            return dict(status='ok',cycle=lower,delta=delta,steps=iteration,trail=trail,z=z)
        assert bad['c']>0 and bad['lower']>delta
        delta=bad['lower'];lower=bad;trail.append(delta)
    raise ArithmeticError('cycle update limit')
