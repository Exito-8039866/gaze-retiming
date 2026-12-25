from fractions import Fraction as F
from collections import namedtuple
import math
Z=F(0)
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
