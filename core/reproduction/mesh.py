"""Exact shared-fraction mesh and independent fixed-delay/slab model."""
from rational import *
def sample(x,t):
    if t<=0:return x[0]
    if t>=len(x)-1:return x[-1]
    j=int(t)
    return x[j]+(x[j+1]-x[j])*(t-j)
def aff(a,b,p):return a+(b-a)*p
def times(T,d,extra=()):
    return sorted(set([F(j) for j in range(T+1)]+list(extra)+[j+d for j in range(T+1) if 0<=j+d<=T]))
def tagtime(v,d):return v[0]+v[1]*d
def label(v):return ('H' if v[1] else 'G')+str(v[0])
def labels(T,a,b,extra=()):
    x=(a+b)/2
    tags=[(F(i),0) for i in range(T+1)]+[(i,0) for i in extra]
    tags+=[(F(j),1) for j in range(T+1) if 0<j+x<T]
    tags=sorted(set(tags),key=lambda q:tagtime(q,x))
    for d in (a,b):
        ts=[tagtime(q,d) for q in tags]
        assert ts==sorted(ts) and sorted(set(ts))==times(T,d,extra)
    return tags
class Problem:
    def __init__(self,g,h,segments):
        self.g,self.h,self.segments=g,h,segments;self.T=len(g)-1
        assert len(g)==len(h) and all(isinstance(x,F) for x in g+h) and segments
        assert all(a<b and 0<=x<=B and 0<=y<=B for a,b,x,y in segments)
        assert all(p[1]==q[0] and p[3]==q[2] for p,q in itertools.pairwise(segments))
        self.d0=segments[0][0];self.d1=segments[-1][1]
        self.E=sorted({d for r in segments for d in r[:2]})
        self.phi=sorted({d-int(d) for d in self.E}|{Z,O})
        self.ts=sorted({i+f for i in range(self.T) for f in self.phi})
        self.ds=sorted({i+f for i in range(int(self.d0),int(self.d1)+1) for f in self.phi if self.d0<=i+f<=self.d1})
        assert set(self.E)<=set(self.ds)
        self.bound=max(abs(r-l)/(b-a) for a,b,l,r in segments)
        self.maxR=max(max(l,r) for a,b,l,r in segments)
    def H(self,t,d):return sample(self.h,t-d)
    def G(self,t):return sample(self.g,t)
    def R(self,d):
        v={aff(x,y,(d-a)/(b-a)) for a,b,x,y in self.segments if a<=d<=b}
        assert len(v)==1
        return v.pop()
    def bounds(self,t,d,delta):
        g=self.G(t);h=self.H(t,d);r=self.R(d)
        cap=min(B,r+delta)
        if t in (Z,self.T):cap=Z
        return max(h-A,g-cap),min(h+A,g+cap)
    def verify_mesh(self):
        # Each triangle has no strict interior integer in t, d or t-d. Check affine data at centroid too.
        count=0
        for a,b in itertools.pairwise(self.ds):
            assert not any(a<u<b for u in self.E)
            x=self.R(a);y=self.R(b)
            for l,r in itertools.pairwise(self.ts):
                assert math.floor(l)+1>=r
                for u,v in ((r,a),(l,b)):
                    values=(l-a,r-b,u-v)
                    assert math.floor(min(values))+1>=max(values)
                    ct=(l+r+u)/3;cd=(a+b+v)/3
                    assert self.H(ct,cd)*3==self.H(l,a)+self.H(r,b)+self.H(u,v)
                    assert self.G(ct)*3==self.G(l)+self.G(r)+self.G(u)
                    assert self.R(cd)*3==x+y+self.R(v)
                    count+=1
        return count
def constant_R(g,h,a,b):
    """Exact all-pairs elimination on the artificial slab. Prove a constant envelope from both ends."""
    T=len(h)-1;nodelist=labels(T,a,b)
    def f(q,d):
        t=tagtime(q,d);return sample(g,t)-sample(h,t-d)
    def free(q):return int(q not in ((Z,0),(F(T),0)))
    cands=[('zero',Z,Z)];hard=[]
    def put(name,w,den):
        if not den:
            assert max(w)<=0
            hard.append((name,*w))
        else:cands.append((name,w[0]/den,w[1]/den))
    for j,q in enumerate(nodelist):
        for s in (-1,1):
            put('angle/'+label(q)+'/'+str(s),[s*f(q,d)-A for d in [a,b]],free(q))
            for p in nodelist[:j]:
                put('pair/'+label(p)+'/'+label(q)+'/'+str(s),
                    [s*(f(q,d)-f(p,d))-V*(tagtime(q,d)-tagtime(p,d)) for d in [a,b]],free(q)+free(p))
    top=max(max(l,r) for _,l,r in cands)
    flat=[w for w,l,r in cands if l==r==top]
    return top,dict(upper=top,common_lower=flat,candidates=cands,hard=hard)
def pointLP(g,h,d):
    T=len(g)-1;ts=times(T,d);p=LP(len(ts)+1)
    for j,t in enumerate(ts):
        H=sample(h,t-d);G=sample(g,t)
        p.cap('angle/%d'%j,j,H-A,H+A)
        p.absolute('world/%d'%j,{j:O},G,Z,O)
        if t in (Z,T):p.cap('lock/%d'%j,j,G,G)
        if j:
            p.absolute('travel/%d'%j,{j:O,j-1:-O},H-H0,V*(t-ts[j-1]))
        H0=H
    return p
def column_rows(lp,z,grid,idx,delta):
    """Build explicit world-angle constraints for LP, no graph reuse."""
    for d,ts in grid.items():
        r=z.R(d);prev=None
        for t in ts:
            j=idx[d,t];h=z.H(t,d);g=z.G(t);w=str(j)
            lp.cap(w+'/angle',j,h-A,h+A)
            lp.cap(w+'/budget',j,g-B,g+B)
            lp.cap(w+'/cost',j,g-r-delta,g+r+delta)
            if t in (0,z.T):lp.cap(w+'/pin',j,g,g)
            if prev is not None:
                lp.absolute(w+'/travel',{j:O,idx[d,prev]:-O},h-z.H(prev,d),V*(t-prev))
            prev=t
def number(grid):return {(d,t):j for j,(d,t) in enumerate((d,t) for d,ts in grid.items() for t in ts)}
def gridLP(z,delta):
    grid={d:z.ts for d in z.ds};idx=number(grid);p=LP(len(idx)+1)
    column_rows(p,z,grid,idx,delta)
    for a,b in itertools.pairwise(z.ds):
        for t in z.ts:
            i,j=idx[a,t],idx[b,t]
            p.absolute('drift/'+str(j),{i:O,j:-O},Z,Z,b-a)
    return p
def surface(z,delta,details=False):
    """Difference graph in X; node 0 is a shifted zero anchor. Tightest unary rows retained."""
    nt=len(z.ts);nd=len(z.ds)
    edges=[]
    for k,d in enumerate(z.ds):
        row=k*nt+1;x=z.R(d);prev=None
        for j,t in enumerate(z.ts):
            v=row+j;h=z.H(t,d);g=z.G(t)
            lo=[(h-A,'lower angle'),(g-B,'lower budget'),(g-x-delta,'lower cost')]
            hi=[(h+A,'upper angle'),(g+B,'upper budget'),(g+x+delta,'upper cost')]
            if t in (0,z.T):lo.append((g,'lower lock'));hi.append((g,'upper lock'))
            left,source=max(lo);right,dest=min(hi);assert left<=right
            edges.append(Edge(0,v,right,Z,dest));edges.append(Edge(v,0,-left,Z,source))
            if j:
                dist=V*(t-z.ts[j-1]);dh=h-prev
                edges.append(Edge(v-1,v,dist+dh,Z,'time +'))
                edges.append(Edge(v,v-1,dist-dh,Z,'time -'))
            if k:
                w=d-z.ds[k-1]
                edges.append(Edge(v-nt,v,Z,w,'delay +'));edges.append(Edge(v,v-nt,Z,w,'delay -'))
            prev=h
    sol=optimize_graph(1+nt*nd,edges)
    assert sol['status']=='ok'
    r=dict(cost=sol['delta'],cycle=sol['cycle'],steps=sol['steps'],trail=sol['trail'],
           primal=sol['z'][1:],vertices=nt*nd,edge_count=len(edges))
    if details:r['edges']=[dict(e._asdict()) for e in edges]
    if r['cost']>0:assert r['cycle']['lower']==r['cost']
    return r
def verify_surface(z,delta,x,S,full=False):
    nt=len(z.ts);peak=Z;speed=Z;res=Z;vertices=[];tri=[];touched=0
    assert len(x)==nt*len(z.ds)
    for k,d in enumerate(z.ds):
        for j,t in enumerate(z.ts):
            index=k*nt+j;X=x[index];H=z.H(t,d);G=z.G(t);r=z.R(d);Y=X-H
            assert abs(X-G)<=B and abs(X-G)<=r+delta and abs(Y)<=A
            if t in (0,z.T):assert X==G
            if full:vertices.append(dict(node=index+1,t=t,d=d,g=G,H=H,X=X,y=Y,error=X-G,R=r))
            res=max(res,abs(X-G));touched+=int(abs(X-G)==r+delta)
            if j:
                a=z.ts[j-1]
                qt=(Y-(x[index-1]-z.H(a,d)))/(t-a);speed=max(speed,abs(qt))
            if k:
                b=z.ds[k-1]
                qd=(X-x[index-nt])/(d-b);peak=max(peak,abs(qd))
            if j and k and full:
                h00=z.H(a,b);h10=z.H(t,b);h01=z.H(a,d)
                left=(x[index-1]-x[index-nt-1])/(d-b)
                bottom=((x[index-nt]-h10)-(x[index-nt-1]-h00))/(t-a)
                for corner,wt,wd in [('lower_right',bottom,qd),('upper_left',qt,left)]:
                    assert abs(wt)<=V and abs(wd)<=S
                    tri.append(dict(a=a,t=t,b=b,d=d,corner=corner,dy_dt=wt,dX_dd=wd))
    assert speed<=V and peak<=S
    return dict(peak=peak,speed=speed,world=res,active=touched,vertices=vertices,triangles=tri)
