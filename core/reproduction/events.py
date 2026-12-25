"""Affine event preview. All shared boundary values are optimized at once."""
from mesh import *
class Events:
    def __init__(self,z,ds,extra=()):
        self.z=z;self.ds=ds
        assert sorted(set(ds))==ds and set(z.E)<=set(ds)
        self.grid={d:times(z.T,d,extra) for d in ds};self.idx=number(self.grid)
        self.links=[];self.collapsed=0;self.min_t=None
        for a,b in itertools.pairwise(ds):
            tags=labels(z.T,a,b,extra);local=[]
            for tag in tags:
                l=tagtime(tag,a);r=tagtime(tag,b)
                assert (l+r)/2==tagtime(tag,(a+b)/2)
                # The reference, translated head and R are affine along the tagged path.
                assert math.floor(l)+1>=r and math.floor(r-b)+1>=l-a
                assert z.H(l,a)+z.H(r,b)==2*z.H((l+r)/2,(a+b)/2)
                assert z.G(l)+z.G(r)==2*z.G((l+r)/2)
                local.append((self.idx[a,l],self.idx[b,r],l,r,int(tag[1]),label(tag)))
            for row,nxt in itertools.pairwise(local):
                for j in (2,3):
                    dt=nxt[j]-row[j];assert dt>=0
                    if dt==0:self.collapsed+=1;assert row[j-2]==nxt[j-2]
                    else:self.min_t=dt if self.min_t is None else min(self.min_t,dt)
            self.links.append((a,b,local))
    def program(self,delta):
        p=LP(len(self.idx)+1)
        column_rows(p,self.z,self.grid,self.idx,delta)
        # Repeated endpoint rows represent the same inequality. Keep one canonical copy.
        seen=set()
        for a,b,tags in self.links:
            for i,(v,w) in enumerate(itertools.pairwise(tags)):
                length=[w[2]-v[2],w[3]-v[3]]
                for k in (0,1):
                    e=k if length[k] else 1-k
                    assert length[e]>0
                    for tag in (v,w):
                        row=lin((tag[1],O/(b-a)),(tag[0],-O/(b-a)),(w[e],-F(tag[4])/length[e]),(v[e],F(tag[4])/length[e]))
                        norm=tuple(sorted(row.items()))
                        if norm in seen:continue
                        seen.add(norm)
                        p.absolute('D/'+str(a)+'/'+str(i)+'/'+str(k)+'/'+tag[-1],row,Z,Z,O)
        return p
    def verify(self,values,delta,full=False):
        """Evaluate actual derivatives again from control values, independently of LP rows."""
        z=self.z;X=values
        assert len(X)==len(self.idx)
        S=Z;velocity=Z;err=Z;vertices=[];table=[];witness=None
        for d,times0 in self.grid.items():
            last=None
            for t in times0:
                i=self.idx[d,t];x=X[i];h=z.H(t,d);g=z.G(t);y=x-h
                assert abs(y)<=A and abs(x-g)<=B and abs(x-g)<=z.R(d)+delta
                if t in (Z,z.T):assert x==g
                if full:vertices.append(dict(node=i,t=t,d=d,g=g,H=h,X=x,y=y,error=x-g,R=z.R(d)))
                err=max(err,abs(x-g))
                if last is not None:velocity=max(velocity,abs(y-prev)/(t-last))
                last=t;prev=y
        assert velocity<=V
        for a,b,nodes in self.links:
            for left,right in itertools.pairwise(nodes):
                assert left[2:4]!=right[2:4]
                for k in (0,1):
                    chosen=k if left[k+2]!=right[k+2] else 1-k
                    delay=(a,b)[chosen]
                    l=left[chosen+2];r=right[chosen+2]
                    assert r>l
                    q=(X[right[chosen]]-X[left[chosen]])/(r-l)
                    for tag in (left,right):
                        slope=(X[tag[1]]-X[tag[0]])/(b-a)
                        tprime=(tag[3]-tag[2])/(b-a);assert tprime==tag[4]
                        val=slope-q*tprime
                        if abs(val)>S or full:
                            record=dict(a=a,b=b,between=left[-1]+'..'+right[-1],at=(a,b)[k],quotient_at=delay,collapsed=int(k!=chosen),
                                tag=tag[-1],t0=tag[2],t1=tag[3],X0=X[tag[0]],X1=X[tag[1]],q=q,dx=slope,dt=tprime,partial=val)
                            if full:table.append(record)
                            if abs(val)>S:S=abs(val);witness=record
        return dict(peak=S,speed=velocity,world=err,worst=witness,vertices=vertices,derivatives=table)
    def project(self,x,delta):
        # Exact feasible fallback for the upper bound only. Never alter the constraints.
        z=self.z;out=[]
        for d,ts in self.grid.items():
            bands=[]
            for j,t in enumerate(ts):
                a,b=z.bounds(t,d,delta);h=z.H(t,d)
                if j:
                    q=V*(t-last);dh=h-prev
                    a=max(a,bands[-1][1]-q+dh);b=min(b,bands[-1][2]+q+dh)
                assert a<=b
                bands.append((t,a,b,h));last=t;prev=h
            path=[]
            for t,a,b,h in reversed(bands):
                if path:
                    q=V*(last-t);dh=h-prev
                    a=max(a,path[-1]-q+dh);b=min(b,path[-1]+q+dh)
                assert a<=b
                path.append(max(a,min(b,x[self.idx[d,t]])));last=t;prev=h
            out.extend(reversed(path))
        return out+[self.verify(out,delta)['peak']]
