"""Independent priority, weighted least-squares and max-plus repairs.

Constraints use (u,v,c) for x[v]-x[u] <= c. No method uses a reference
repair, library optimizer, or an estimate of the optimal Chebyshev radius.
"""
from collections import deque
from fractions import Fraction as F
from itertools import pairwise
from math import lcm

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def areas(t,d):
    # The diagonal connects the earlier, smaller-delay corner to the later,
    # larger-delay corner. Distribute each triangle's area over its vertices.
    n=len(d)
    w=[F(0)]*(len(t)*n)
    for i,(s,u) in enumerate(pairwise(t)):
        for j,(a,b) in enumerate(pairwise(d)):
            k=i*n+j
            z=(u-s)*(b-a)/6
            for h,m in ((k,2),(k+1,1),(k+n,1),(k+n+1,2)):
                w[h]+=z*m
    assert min(w)>0 and sum(w)==(t[-1]-t[0])*(d[-1]-d[0])
    return w


def constraints(z):
    t,d,g,h,r=z.t,z.d,z.g,z.h,z.r
    lo=[]; hi=[]; arcs=[]
    for i in range(z.m):
        for j in range(z.n):
            k=i*z.n+j
            e=r[j] if 0<i<z.m-1 else 0
            lo.append(max(g[i]-e,h[i][j]-22))
            hi.append(min(g[i]+e,h[i][j]+22))
            if i:
                cap=F(48,5)*(t[i]-t[i-1])
                shift=h[i][j]-h[i-1][j]
                arcs += [(k-z.n,k,cap+shift),(k,k-z.n,cap-shift)]
            if j:
                cap=z.s*(d[j]-d[j-1])
                arcs += [(k-1,k,cap),(k,k-1,cap)]
            for a in range(i*z.n,k):
                arcs += [(k,a,z.w),(a,k,z.w)]
    return lo,hi,arcs


class Model:
    def __init__(self,lo,hi,arcs,q,w):
        self.n=n=len(q)
        assert len(lo)==len(hi)==len(w)==n and all(l<=h for l,h in zip(lo,hi))
        assert min(w)>0
        scale=lcm(*(a.denominator for a in lo+hi+q),*(a.denominator for _,_,a in arcs))
        self.scale=scale
        def it(a):
            return a.numerator*(scale//a.denominator)
        self.l=list(map(it,lo)); self.u=list(map(it,hi)); self.q=list(map(it,q))
        self.edges=[(i,j,it(c)) for i,j,c in arcs]
        self.w=w
        self.zero=self.feasible(self.q)

    def feasible(self,x):
        return len(x)==self.n and all(l<=a<=u for a,l,u in zip(x,self.l,self.u)) and all(
            x[j]-x[i]<=c for i,j,c in self.edges)

    def restore(self,x):
        assert self.feasible(x)
        return [F(y,self.scale) for y in x]


def priority(m,order):
    """Tighten both interval ends to closure before each priority choice."""
    n=m.n
    assert sorted(order)==list(range(n))
    hi=m.u[:]; lo=m.l[:]
    fwd=[[] for _ in range(n)]; rev=[[] for _ in range(n)]
    for i,j,c in m.edges:
        fwd[i].append((j,c)); rev[j].append((i,c))
    def tighten(seed):
        todo=deque(seed); queued=set(seed)
        depth=[0]*n
        while todo:
            i=todo.popleft(); queued.remove(i)
            for adj,b,sign in ((fwd,hi,1),(rev,lo,-1)):
                for j,c in adj[i]:
                    v=b[i]+sign*c
                    if sign*(b[j]-v)>0:
                        b[j]=v
                        assert lo[j]<=hi[j]
                        if j not in queued:
                            todo.append(j); queued.add(j)
                            depth[j]=depth[i]+1
                            if depth[j]>2*n+2:
                                raise ArithmeticError("inconsistent propagation")
    tighten(range(n))
    forced=0; nclip=0
    for i in order:
        if lo[i]==hi[i]:
            forced+=1
            continue
        v=min(hi[i],max(m.q[i],lo[i]))
        nclip+=int(v!=m.q[i])
        lo[i]=hi[i]=v
        tighten([i])
    assert lo==hi
    # Exact certificate of lexicographic choice. Every change has a chain
    # of tight inequalities to a box bound or an earlier fixed coordinate.
    fixed=set()
    for i in order:
        if lo[i]!=m.q[i]:
            lower=lo[i]>m.q[i]
            graph,b,sign=(fwd,m.l,1) if lower else (rev,m.u,-1)
            todo=[i]; seen={i}
            while todo:
                k=todo.pop()
                if k in fixed or lo[k]==b[k]: break
                for j,c in graph[k]:
                    if j not in seen and sign*(lo[j]-lo[k])==c:
                        todo.append(j); seen.add(j)
            else: raise AssertionError("missing priority certificate")
        fixed.add(i)
    return m.restore(lo),dict(forced=forced,clipped=nclip,certified=n)


def tropical(m):
    """Krivulin, Theorem 6. Max-plus iterations on sparse rows of M."""
    M={}
    for i,j,c in m.edges:
        M[i,j]=max(M.get((i,j),-c),-c)
    entries=[(i,j,c) for (i,j),c in M.items()]
    def star(b):
        # Synchronous, at most n-1 arcs in a simple optimal path.
        x=b[:]
        for it in range(m.n):
            y=x[:]
            for i,j,c in entries:
                v=x[j]+c
                if v>y[i]: y[i]=v
            if y==x: return y,it+1
            x=y
        raise ArithmeticError("positive max-plus circuit")
    L,sl=star(m.l)
    assert m.feasible(L) and all(l<=u for l,u in zip(L,m.u))
    Y,sy=star(m.q)
    a=F(max(v-q for v,q in zip(Y,m.q)),2)
    b=max(v-u for v,u in zip(Y,m.u))
    c=max(l-q for l,q in zip(L,m.q))
    theta=max(a,b,c)
    assert theta>=0
    U=[max(l,q-theta) for l,q in zip(m.l,m.q)]
    X,sx=star(U)
    assert X==[max(l,v-theta) for l,v in zip(L,Y)]
    assert max(abs(x-q) for x,q in zip(X,m.q))==theta
    return m.restore(X),dict(terms=[F(z,m.scale) for z in (a,b,c)],theta=F(theta,m.scale),
            passes=[sl,sy,sx],parallel=len(m.edges)-len(M),no_positive_cycle=True,box_consistent=True)


def with_boxes(m):
    # Last vertex is an anchor with fixed value zero.
    return m.edges+[(m.n,i,v) for i,v in enumerate(m.u)]+[(i,m.n,-v) for i,v in enumerate(m.l)]


def kkt(m,x,dual):
    """Independent weighted-squares primal and Lagrange-dual certificate.

    The multiplier units correspond to the physical objective without a 1/2.
    """
    n=m.n
    edges=with_boxes(m)
    xx=list(x)+[F(0)]
    q=[F(v,m.scale) for v in m.q]
    assert len(x)==n
    y=[F(0)]*n
    residual=F(0); comp=F(0); lin=F(0)
    for e,(i,j,b) in enumerate(edges):
        v=xx[j]-xx[i]-F(b,m.scale)
        residual=max(residual,v)
        if e not in dual: continue
        a=dual[e]
        if i!=n: y[i]-=a
        if j!=n: y[j]+=a
        lin+=a*F(b,m.scale)
        comp=max(comp,abs(a*v))
    assert all(0<=e<len(edges) for e in dual)
    neg=max([0]+[-a for a in dual.values()])
    stat=max(abs(2*w*(v-u)+r) for w,v,u,r in zip(m.w,x,q,y))
    primal=sum(w*(v-u)**2 for w,v,u in zip(m.w,x,q))
    lower=sum(b*v-b*b/(4*w) for w,v,b in zip(m.w,q,y))-lin
    assert residual==neg==comp==stat==primal-lower==0
    return dict(primal_violation=residual,dual_sign=neg,stationarity=stat,
                complementarity=comp,duality_gap=primal-lower,objective=primal,
                dual_objective=lower,support=len(dual))


def quadratic(m):
    """Exact dual active set with a forest of tight incidence rows.

    Insert a violated arc, increasing its multiplier until tight. Components
    translate rigidly, inversely to their total weight. Drop an old arc if
    its multiplier would turn negative. For an internal arc only multipliers
    change until a blocking arc leaves. No initial feasible point is needed.
    """
    n=m.n
    edges=with_boxes(m)
    w=m.w+[F(0)]
    x=m.q[:]+[0]
    lam={}; add=drop=internal=0
    adj=[{} for _ in x]
    while True:
        # Only positive violations compete. Ties use the first arc.
        worst=0; enter=None
        for e,(i,j,c) in enumerate(edges):
            v=x[j]-x[i]-c
            if v>worst: worst=v;enter=e
        if enter is None: break
        assert enter not in lam
        a,b,c=edges[enter]
        pending=F(0)
        while True:
            if add+drop>20*len(edges): raise ArithmeticError("active set limit")
            delta={}; vel={}
            def root(r):
                par={r:None}; nodes=[r]
                for i in nodes:
                    for j,e in adj[i].items():
                        if j==par[i]: continue
                        assert j not in par
                        par[j]=i;nodes.append(j)
                return par,nodes
            left=root(a)
            both=b in left[0]
            internal+=int(both)
            for par,nodes in ([left] if both else [left,root(b)]):
                # Reroot any fixed component so the anchor absorbs reaction.
                if n in par: par,nodes=root(n)
                s=0 if both or n in par else F((1 if a in par else -1),sum(w[i] for i in nodes))
                grad={}
                for i in nodes:
                    vel[i]=s
                    grad[i]=w[i]*s+int(i==b)-int(i==a)
                for j in reversed(nodes[1:]):
                    i=par[j];e=adj[i][j]
                    delta[e]=(-grad[j] if edges[e][1]==j else grad[j])
                    grad[i]+=grad[j]
                assert nodes[0]==n or grad[nodes[0]]==0
            speed=vel[a]-vel[b]
            assert speed>=0
            target=F(x[b]-x[a]-c,speed) if speed else None
            block=min(((F(-lam[e],d),e) for e,d in delta.items() if d<0),default=None)
            remove=target is None or (block is not None and block[0]<target)
            if remove and block is None: raise ArithmeticError("inconsistent boxes or arcs")
            step=block[0] if remove else target
            assert step>=0
            pending+=step
            for i,v in vel.items():
                if v: x[i]+=v*step
            for e,d in delta.items():
                lam[e]+=step*d
                assert lam[e]>=0
            if remove:
                e=block[1];i,j,_=edges[e]
                assert lam.pop(e)==0
                del adj[i][j],adj[j][i]
                drop+=1
            else:
                assert x[b]-x[a]==c and not both
                lam[enter]=pending
                adj[a][b]=adj[b][a]=enter
                add+=1
                break
    sol=m.restore(x[:n])
    dual={e:F(2*y,m.scale) for e,y in lam.items() if y}
    return sol,dict(kkt=kkt(m,sol,dual),dual=dual,insertions=add,drops=drop,internal=internal)
