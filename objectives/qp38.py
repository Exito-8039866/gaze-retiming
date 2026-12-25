"""Two scalar correction-field QPs. No other repair enters this module.

The interior-point answer proposes a face only. A feasible active-set method
over exact integers identifies a primal point and a dual circulation. The
certificate verifier uses Fraction arithmetic and imports no solver.
"""
from fractions import Fraction as F
from collections import deque
import math
import sys
import time

if not __debug__:
    raise RuntimeError("assertions required")


def _problem(m,cols,name):
    n=m.n
    assert name in ('L','N') and n%cols==0 and n//cols>=2 and cols>=2
    assert all(m.q[i]==m.l[i]==m.u[i] for i in [*range(cols),*range(n-cols,n)])
    # Corrections z_i are represented in units 1/U degrees. The anchor has z_n=0.
    U=math.lcm(m.scale,100)
    factor=U//m.scale
    hard=[(i,j,(b+m.q[i]-m.q[j])*factor) for i,j,b in m.edges]
    hard.extend((n,i,(m.u[i]-m.q[i])*factor) for i in range(n))
    hard.extend((i,n,(m.q[i]-m.l[i])*factor) for i in range(n))
    mesh=[]
    adj=[[] for _ in range(n)]
    for i in range(n):
        right=(i+1)%cols!=0
        later=i+cols<n
        if right: mesh.append((i,i+1))
        if later: mesh.append((i,i+cols))
        if right and later: mesh.append((i,i+cols+1))
    for i,j in mesh:
        adj[i].append(j)
        adj[j].append(i)
    # Degrees of this rectangular positive-diagonal mesh divide 12.
    assert all(len(a) and 12%len(a)==0 for a in adj)
    lap=[[(i,12)]+[(j,-(12//len(a))) for j in a] for i,a in enumerate(adj)]
    return U,hard,mesh,lap


def _suggest(n,U,hard,mesh,lap,name):
    """Build the unrelaxed inequality system on z, with an epigraph for N."""
    import numpy as np
    import scipy.sparse as sp
    import clarabel
    start=time.perf_counter()
    net=name=='N'
    E=len(mesh) if net else 0
    nvar=n+E
    rr=[];cc=[];vv=[];bb=[]
    def row(terms,b):
        for i,a in terms:
            rr.append(len(bb));cc.append(i);vv.append(float(a))
        bb.append(b)
    for i,j,c in hard:
        row([(k,s) for k,s in ((i,-1),(j,1)) if k!=n],c/U)
    if net:
        for e,(i,j) in enumerate(mesh):
            row([(i,-1),(j,1),(n+e,-1)],0.)
            row([(i,1),(j,-1),(n+e,-1)],0.)
        H=sp.diags(np.r_[np.ones(n),np.zeros(E)],format='csc')
    else:
        items=[(i,j,a/12) for i,r in enumerate(lap) for j,a in r]
        ii,jj,v=zip(*items)
        L=sp.csc_matrix((v,(ii,jj)),shape=(n,n))
        H=sp.triu(2*(L.T@L),format='csc')
    q=np.r_[np.zeros(n),np.full(E,0.01)]
    A=sp.csc_matrix((vv,(rr,cc)),shape=(len(bb),nvar))
    b=np.array(bb,dtype=np.float64)
    cfg=clarabel.DefaultSettings()
    cfg.verbose=False
    cfg.max_iter=300
    cfg.max_threads=1
    cfg.direct_solve_method="qdldl"
    cfg.tol_feas=cfg.tol_gap_abs=cfg.tol_gap_rel=1.e-11
    solver=clarabel.DefaultSolver(H,q,A,b,[clarabel.NonnegativeConeT(len(bb))],cfg)
    prepared=time.perf_counter()
    sol=solver.solve()
    done=time.perf_counter()
    def finite(v):
        return float(v) if math.isfinite(float(v)) else None
    out=dict(status=str(sol.status),iterations=int(sol.iterations),
             solver_primal=finite(sol.obj_val),solver_dual=finite(sol.obj_val_dual),
             build_seconds=prepared-start,solve_seconds=done-prepared)
    if all(math.isfinite(a) for a in sol.x) and all(math.isfinite(a) for a in sol.z):
        out.update(x=list(map(float,sol.x)),y=list(map(float,sol.z)))
    return out


def _start(n,U,hard,soft,raw):
    """Nearest-face hint. Enforce each proposed tie only for initialization.

    A feasible face has a tight lower envelope reachable from the fixed
    anchor. Tightening upper bounds from the seed clamped to this envelope
    yields a feasible starting point. No external candidate is accessed.
    """
    if 'x' in raw:
        seed=[round(F(a)*U) for a in raw['x'][:n]]+[0]
    else:
        seed=[0]*(n+1)
    def close(a,arcs,low):
        # At most n native-vertex arcs are needed on a simple anchor path.
        for _ in range(n+1):
            change=False
            if low:
                for i,j,c in arcs:
                    if a[i]<a[j]-c:
                        a[i]=a[j]-c;change=True
            else:
                for i,j,c in arcs:
                    if a[j]>a[i]+c:
                        a[j]=a[i]+c;change=True
            if a[n]!=0:return False
            if not change:return True
        return False
    for exponent in (6,8,10,12,14,None):
        extra=[]
        if exponent is not None:
            tol=U//(10**exponent)
            extra=[(j,i,-c) for i,j,c in hard if abs(seed[j]-seed[i]-c)<=tol]
            for i,j in soft:
                if abs(seed[j]-seed[i])<=tol:
                    extra.extend(((i,j,0),(j,i,0)))
        arcs=hard+extra
        lo=[-c for i,j,c in hard[-n:]]+[0]
        if not close(lo,arcs,True):continue
        v=[max(a,b) for a,b in zip(seed,lo)]
        if close(v,arcs,False):
            assert all(v[j]-v[i]<=c for i,j,c in arcs)
            return v,exponent
    raise ArithmeticError('no feasible hard point')


def _normal(v,d):
    g=math.gcd(d,*v)
    return ([a//g for a in v],d//g) if g!=1 else (v,d)


def _eliminate(A):
    """Sparse symmetric Bareiss elimination. Integer RHS is column k.

    Rows untouched by a front keep their former common pivot scale until
    used. Back substitution uses the final determinant as common denominator.
    """
    k=len(A)
    if not k:return [],1
    mark=[1]*k
    prev=1
    for t,row in enumerate(A):
        if mark[t]!=prev:
            for j in row: row[j]=row[j]*prev//mark[t]
        pivot=row[t]
        assert pivot>0
        active=sorted(j for j in row if j!=k and j>t and row[j])
        for i in active:
            r=A[i]
            if mark[i]!=prev:
                for j in r:r[j]=r[j]*prev//mark[i]
            for j in row:
                if j>=i and j not in r:r[j]=0
            h=row[i]
            for j in list(r):
                v=(pivot*r[j]-h*row.get(j,0))//prev
                if v:r[j]=v
                else:del r[j]
            mark[i]=pivot
        prev=pivot
    x=[0]*k
    for t in reversed(range(k)):
        a=A[t]
        y=a.get(k,0)*prev-sum(v*x[j] for j,v in a.items() if t<j<k)
        x[t],rem=divmod(y,a[t])
        assert rem==0
    return x,prev


def _face(n,U,hard,soft,lap,name,v,d,release):
    """Minimize on the current tight affine hull, optionally splitting one block."""
    root=list(range(n+1))
    def find(i):
        while root[i]!=i:
            root[i]=root[root[i]]
            i=root[i]
        return i
    def link(i,j):
        if (i in release)==(j in release):
            a,b=find(i),find(j)
            if a!=b:root[max(a,b)]=min(a,b)
    for i,j,c in hard:
        if v[j]-v[i]==c*d:link(i,j)
    for i,j in soft:
        if v[i]==v[j]:link(i,j)
    tags={find(n):-1}
    block=[];off=[]
    for i in range(n):
        key=find(i)
        if key not in tags:tags[key]=len(tags)-1
        block.append(tags[key])
        r=0 if tags[key]<0 else v[key]
        a,rem=divmod(v[i]-r,d)
        assert rem==0
        off.append(a)
    k=len(tags)-1
    if name=='N':
        count=[0]*k;rhs=[0]*k
        for t,a in zip(block,off):
            if t>=0:
                count[t]+=1;rhs[t]-=a
        for i,j in soft:
            a,b=block[i],block[j]
            if a==b:continue
            side=(v[j]>v[i])-(v[j]<v[i])
            if not side:side=int(j in release)-int(i in release)
            assert side
            if a>=0:rhs[a]+=side*(U//100)
            if b>=0:rhs[b]-=side*(U//100)
        D=math.lcm(*count)
        y=[a*(D//b) for a,b in zip(rhs,count)]
    else:
        A=[{} for _ in range(k)]
        for row in lap:
            ag={};shift=0
            for i,c in row:
                shift+=c*off[i]
                t=block[i]
                if t>=0:ag[t]=ag.get(t,0)+c
            for a,aa in ag.items():
                if not aa:continue
                r=A[a]
                for b,bb in ag.items():
                    if b>=a and bb:r[b]=r.get(b,0)+aa*bb
                r[k]=r.get(k,0)-aa*shift
        y,D=_eliminate(A)
    p=[a*D+(y[t] if t>=0 else 0) for t,a in zip(block,off)]+[0]
    return (*_normal(p,D),k)


def _move(hard,soft,v,d,p,D):
    """First hard boundary or change of sign along the segment to the face optimum."""
    best=None
    for i,j,c in hard:
        b=p[j]-p[i]-c*D
        if b>0:
            a=c*d-v[j]+v[i]
            assert a>0, 'released hard edge points out of C'
            if best is None or a*best[1]<b*best[0]:best=(a,b)
    for i,j in soft:
        a=v[j]-v[i];b=p[j]-p[i]
        if a and b and (a>0)!=(b>0):
            a,b=abs(a),abs(b)
            if best is None or a*best[1]<b*best[0]:best=(a,b)
    if best is None:return p,D,False
    a,b=best
    return (*_normal([b*i+a*j for i,j in zip(v,p)],d*b+D*a),True)


def _flow(n,U,hard,soft,lap,name,v,d):
    """KKT feasibility as a circulation. Return a dual or a strict descent cut."""
    tight=[e for e,(i,j,c) in enumerate(hard) if v[j]-v[i]==c*d]
    sigma=[0]*len(soft)
    if name=='L':
        grad=[0]*n
        for row in lap:
            a=sum(c*v[i] for i,c in row)
            for i,c in row:grad[i]+=c*a
        unit=72*d*U
    else:
        grad=v[:n]
        unit=d*U
        for e,(i,j) in enumerate(soft):
            s=((v[j]>v[i])-(v[j]<v[i]))*(unit//100)
            sigma[e]=s;grad[i]-=s;grad[j]+=s
    grad.append(-sum(grad))
    supply=sum(max(0,g) for g in grad)
    inf=supply+1
    src=n+1;dst=n+2
    adj=[[] for _ in range(n+3)];to=[];cap=[]
    def edge(i,j,u,back=0):
        h=len(cap)
        adj[i].append(h);adj[j].append(h+1)
        to.extend((j,i));cap.extend((u,back))
        return h
    for i,g in enumerate(grad):
        if g>0:edge(src,i,g)
        if g<0:edge(i,dst,-g)
    hard_map={e:edge(*hard[e][:2],inf) for e in tight}
    fused={e:edge(i,j,unit//100,unit//100) for e,(i,j) in enumerate(soft) if v[i]==v[j]}
    total=0
    while total<supply:
        level=[-1]*(n+3);level[src]=0;queue=deque([src])
        while queue:
            i=queue.popleft()
            for h in adj[i]:
                j=to[h]
                if cap[h]>0 and level[j]==-1:
                    level[j]=level[i]+1;queue.append(j)
        if level[dst]<0:break
        index=[0]*(n+3)
        def send(i,available):
            if i==dst:return available
            while index[i]<len(adj[i]):
                h=adj[i][index[i]];j=to[h]
                if cap[h] and level[j]==level[i]+1:
                    q=send(j,min(cap[h],available))
                    if q:
                        cap[h]-=q;cap[h^1]+=q
                        return q
                index[i]+=1
            return 0
        while total<supply:
            amount=send(src,supply-total)
            if not amount:break
            total+=amount
    if total==supply:
        for e,h in fused.items():sigma[e]=unit//100-cap[h]
        dual=[[e,str(F(inf-cap[h],unit))] for e,h in hard_map.items() if cap[h]!=inf]
        tv=[[e,str(F(s,unit))] for e,s in enumerate(sigma) if s]
        return None,dual,tv
    # A component of the zero-difference graph with positive supply excess
    # furnishes a violated cut. Split it into two connected sides. This adds
    # exactly one translation DOF and releases all crossing ties together.
    S={i for i in range(n+1) if level[i]>=0}
    def excess(cut):
        net=sum(grad[i] for i in cut)
        if net<=0:return net
        for e in tight:
            i,j,_=hard[e]
            if i in cut and j not in cut:return -1
        return net-(unit//100)*sum((soft[e][0] in cut)!=(soft[e][1] in cut) for e in fused)
    def components(nodes):
        left=set(nodes)
        while left:
            start=min(left);left.remove(start)
            group={start};todo=[start]
            for i in todo:
                for h in adj[i]:
                    j=to[h]
                    if j in left:
                        group.add(j);todo.append(j);left.remove(j)
            yield group
    assert excess(S)==supply-total
    for whole in components(range(n+1)):
        assert sum(grad[i] for i in whole)==0
        if excess(whole&S)<=0:continue
        for left in components(whole&S):
            if excess(left)<=0:continue
            for right in components(whole-left):
                if excess(whole-right)>0:return right,None,None
    raise ArithmeticError('violated cut could not be decomposed')


def solve(m,cols,name):
    """Return a flat Fraction solution and a JSON-compatible private record."""
    if not __debug__:raise RuntimeError("assertions required")
    started=time.perf_counter()
    n=m.n
    U,hard,mesh,lap=_problem(m,cols,name)
    soft=[] if name=='L' else mesh
    proof=dict(name=name,n=n,cols=cols,shortcut=bool(m.zero),zero_degree=0,
               mesh_edges=len(mesh),splits=0,blockages=0,faces=0,peak_free=0,
               seed_exponent=None,hard_dual=[],tv_dual=[],raw=dict(status='shortcut'),
               setup_seconds=time.perf_counter()-started,exact_seconds=0.)
    if m.zero:
        assert all(c>=0 for i,j,c in hard)
        return [F(a,m.scale) for a in m.q],proof
    assert any(c<0 for i,j,c in hard)
    if sys.getrecursionlimit()<n+200:sys.setrecursionlimit(n+200)
    try:
        raw=_suggest(n,U,hard,mesh,lap,name)
    except (ImportError,RuntimeError,ArithmeticError,ValueError) as exc:
        raw=dict(status='suggestion_failed',reason=type(exc).__name__)
    proof['raw']=raw
    start=time.perf_counter()
    v,proof['seed_exponent']=_start(n,U,hard,soft,raw)
    d=1;release=set()
    while True:
        p,D,k=_face(n,U,hard,soft,lap,name,v,d,release)
        proof['faces']+=1
        proof['peak_free']=max(proof['peak_free'],k)
        if proof['faces']>20*(n+len(hard)+len(soft)):raise ArithmeticError('active face limit')
        v,d,blocked=_move(hard,soft,v,d,p,D)
        if blocked:
            release=set();proof['blockages']+=1;continue
        release,dual,tv=_flow(n,U,hard,soft,lap,name,v,d)
        if release is None:
            proof.update(hard_dual=dual,tv_dual=tv,exact_seconds=time.perf_counter()-start)
            assert v[n]==0 and all(v[j]-v[i]<=c*d for i,j,c in hard)
            return [F(q,m.scale)+F(a,d*U) for q,a in zip(m.q,v[:n])],proof
        proof['splits']+=1


def _mesh_check(n,cols):
    """Independent edge set from triples of the two cell triangles."""
    from itertools import combinations
    mesh=set();adj=[set() for _ in range(n)]
    rows,rem=divmod(n,cols)
    assert rem==0 and rows>=2 and cols>=2
    for r in range(rows-1):
        for c in range(cols-1):
            i=r*cols+c
            for j in (i+1,i+cols):
                for a,b in combinations((i,j,i+cols+1),2):
                    assert a<b
                    mesh.add((a,b));adj[a].add(b);adj[b].add(a)
    assert len(mesh)==rows*(cols-1)+(rows-1)*cols+(rows-1)*(cols-1)
    assert all(adj)
    seen={0};todo=[0]
    for i in todo:
        for j in adj[i]:
            if j not in seen:seen.add(j);todo.append(j)
    assert len(seen)==n
    return sorted(mesh),adj


def _sparse(rows,length):
    out={}
    for i,a in rows:
        i=int(i)
        assert 0<=i<length and i not in out
        out[i]=F(a)
    return out


def _check_values(m,mesh,adj,name,z,y,tv,epi=None):
    """Exact evaluation in physical units, independent of the integer face solver.

    epi holds the raw epigraph primal and the positive/negative multipliers.
    In that case the reported primal-dual difference is a diagnostic only.
    """
    n=m.n
    assert len(z)==n
    station=[F(0)]*n
    tv_norm=F(0);fe=F(0);ep=F(0);sig=F(0)
    comp=F(0);dual_sign=F(0);epistat=F(0)
    if name=='L':
        r=[z[i]-sum(z[j] for j in adj[i])/len(adj[i]) for i in range(n)]
        quad=sum(t*t for t in r)
        for i,t in enumerate(r):
            station[i]+=2*t
            for j in adj[i]:station[j]-=2*t/len(adj[i])
        assert not tv and epi is None
    else:
        assert name=='N'
        quad=sum(t*t for t in z)/2
        station=list(z)
        for e,(i,j) in enumerate(mesh):
            delta=z[j]-z[i]
            tv_norm+=abs(delta)
            if epi is None:
                w=tv.get(e,F(0));a=abs(delta)
            else:
                a,p,b=epi[e]
                w=p-b
                ep=max(ep,abs(delta)-a)
                epistat=max(epistat,abs(F(1,100)-p-b))
                dual_sign=max(dual_sign,-p,-b)
                comp=max(comp,abs(p*(delta-a)),abs(b*(-delta-a)))
            sig=max(sig,abs(w)-F(1,100))
            comp=max(comp,abs(abs(delta)/100-w*delta))
            fe+=a/100
            station[i]-=w;station[j]+=w
    vals=[a+F(q,m.scale) for a,q in zip(z,m.q)]+[F(0)]
    primal=F(0);yb=F(0)
    arcs=m.edges+[(n,i,t) for i,t in enumerate(m.u)]+[(i,n,-t) for i,t in enumerate(m.l)]
    q=m.q+[0]
    for e,(i,j,c) in enumerate(arcs):
        diff=vals[j]-vals[i]-F(c,m.scale)
        primal=max(primal,diff)
        if e in y:
            p=y[e]
            dual_sign=max(dual_sign,-p)
            comp=max(comp,abs(p*diff))
            if i<n:station[i]-=p
            if j<n:station[j]+=p
            yb+=p*F(c+q[i]-q[j],m.scale)
    dual=-quad-yb
    obj=quad+tv_norm/100
    return dict(primal_violation=primal,dual_sign=dual_sign,stationarity=max(epistat,*map(abs,station)),
                complementarity=comp,dual_tv_excess=sig,epigraph=ep,duality_gap=abs(quad+fe-dual),
                fidelity_or_L=quad,fusion_tv_deg=tv_norm,fusion_weighted=tv_norm/100,objective=obj,
                epigraph_objective=quad+fe,dual_objective=dual)


def audit(m,cols,name,x,proof):
    """Check the FULL hard graph, all original vertices and all mesh edges.

    Rational KKT numbers are checked before float conversion. Only aggregate
    residuals are returned. Replaying the private proof uses no optimization.
    """
    assert proof['name']==name and name in ('N','L')
    n=m.n
    assert proof['n']==n and proof['cols']==cols and len(x)==n
    mesh,adj=_mesh_check(n,cols)
    assert proof['mesh_edges']==len(mesh)
    assert all(m.l[i]==m.u[i]==m.q[i] for i in range(n) if i<cols or i>=n-cols)
    hard_n=len(m.edges)+2*n
    y=_sparse(proof['hard_dual'],hard_n)
    tv=_sparse(proof['tv_dual'],len(mesh))
    zz=[F(a)-F(q,m.scale) for a,q in zip(x,m.q)]
    feasible=(all(a<=b<=c for a,b,c in zip(m.l,m.q,m.u))
              and all(m.q[j]-m.q[i]<=c for i,j,c in m.edges))
    assert feasible==m.zero==proof['shortcut']
    keys=('primal_violation','dual_sign','stationarity','complementarity','dual_tv_excess','epigraph','duality_gap')
    if feasible:
        assert all(v==0 for v in zz) and not y and not tv
        vals={k:F(0) for k in keys+('fidelity_or_L','fusion_tv_deg','fusion_weighted','objective','epigraph_objective','dual_objective')}
    else:
        vals=_check_values(m,mesh,adj,name,zz,y,tv)
    verified=all(vals[k]==0 for k in keys)
    raw=proof['raw']
    out=dict(verified=verified,exact=verified,connected=True,zero_degree=0,
             mesh_edges=len(mesh),min_degree=min(map(len,adj)),max_degree=max(map(len,adj)),
             pinned_endpoints=2*cols,hard_dual_support=len(y),tv_dual_support=len(tv),
             faces=proof['faces'],splits=proof['splits'],blockages=proof['blockages'],
             peak_free=proof['peak_free'],seed_exponent=proof['seed_exponent'],
             setup_seconds=proof['setup_seconds'],exact_seconds=proof['exact_seconds'],
             raw_status=raw['status'],raw_failure=raw.get('reason'),
             raw_iterations=raw.get('iterations'),raw_solver_primal=raw.get('solver_primal'),
             raw_solver_dual=raw.get('solver_dual'),raw_build_seconds=raw.get('build_seconds'),
             raw_solve_seconds=raw.get('solve_seconds'))
    out.update({k:float(a) for k,a in vals.items()})
    for k in list(vals)+['loss_delta','max_x_delta','within_1e_minus7']:
        out['raw_'+k]=None
    if 'x' in raw:
        E=len(mesh) if name=='N' else 0
        assert len(raw['x'])==n+E and len(raw['y'])==hard_n+2*E
        rz=list(map(F,raw['x'][:n]))
        ry={i:F(v) for i,v in enumerate(raw['y'][:hard_n])}
        epi=[(F(raw['x'][n+e]),F(raw['y'][hard_n+2*e]),F(raw['y'][hard_n+2*e+1])) for e in range(E)] if E else None
        a=_check_values(m,mesh,adj,name,rz,ry,{},epi)
        out.update({'raw_'+k:float(v) for k,v in a.items()})
        out['raw_loss_delta']=float(a['objective']-vals['objective'])
        out['raw_max_x_delta']=float(max(abs(v-w) for v,w in zip(rz,zz)))
        out['raw_within_1e_minus7']=bool(max(a[k] for k in keys)<=F(1,10**7))
    return out

