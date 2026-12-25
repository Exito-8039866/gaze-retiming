"""Archived physical model, areas and constraint graph only (study 34)."""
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


