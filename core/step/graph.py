"""Exact one-step objectives on the existing grid."""
from fractions import Fraction as F
from itertools import pairwise
from exact_lp import Edge,optimize_graph
from records import fingerprint
from inputs import flatten
Z=F(0)
def pairs(z):
    idx={a:i for i,a in enumerate(z.d)}
    starts=[a for a in z.d if a+1<=z.d[-1]]
    ends=[a for a in z.d if a-1>=z.d[0]]
    assert [a+1 for a in starts]==ends
    keys=[(idx[a],idx[a+1]) for a in starts]
    assert keys==[(i,j) for i,u in enumerate(z.d) for j,v in enumerate(z.d) if v-u==1]
    if not keys:assert z.d[-1]-z.d[0]<1
    else:
        assert starts[0]==z.d[0] and starts[-1]+1==z.d[-1]
        assert all(k==i+1 and l==j+1 and z.d[k]-z.d[i]==z.d[l]-z.d[j] for (i,j),(k,l) in pairwise(keys))
    return keys
def model(z):
    lo,hi,links,pot=z.constraints()
    n=len(pot)
    q=flatten(z.X['Q'])
    assert len(q)==z.n*z.m
    links1=[(i*z.n+j,i*z.n+k) for i in range(z.m) for j,k in pairs(z)]
    return n,lo,hi,links,q,links1

def edges_of(model,mode,bound):
    n,lo,hi,links,q,jumps=model
    assert mode in ('minimum','unbounded','radius')
    assert (mode=='unbounded')==(bound is None)
    assert len(q)==len(lo)==len(hi)
    edges=[Edge(i,j,F(c),Z,label) for i,j,c,label in links]
    for i,(a,b,r) in enumerate(zip(lo,hi,q,strict=True)):
        edges.extend((Edge(n,i,F(b),Z,'cap+'),Edge(i,n,-F(a),Z,'cap-')))
        if mode!='unbounded':
            init,charge=(F(bound),Z) if mode=='minimum' else (Z,F(1))
            edges.extend((Edge(n,i,r+init,charge,'anchor+'),Edge(i,n,-r+init,charge,'anchor-')))
    base,count=(F(bound),Z) if mode=='radius' else (Z,F(1))
    for i,j in jumps:
        edges.extend((Edge(i,j,base,count,'step+'),Edge(j,i,base,count,'step-')))
    return edges

def certificate(n,edges,sol,mode,bound):
    v=sol['delta']
    assert sol['status']=='ok' and v>=0 and len(sol['z'])==n+1
    x=[a-sol['z'][n] for a in sol['z']]
    assert x[n]==0
    slacks=[x[w.u]+w.b+w.c*v-x[w.v] for w in edges]
    assert min(slacks)>=0
    proof=dict(mode=mode,fixed=bound,value=v,nodes=n+1,edges=len(edges),
               minimum_slack=min(slacks),tight_edges=sum(q==0 for q in slacks),
               iterations=sol['steps'],trail=sol['trail'],certificate='nonnegativity',
               solution_sha256=fingerprint(x))
    if v>0:
        ids=[e['index'] for e in sol['cycle']['rows']]
        loop=[edges[k] for k in ids]
        assert len(loop)>0 and len(set(e.u for e in loop))==len(loop)
        assert all(e.v==nxt.u for e,nxt in zip(loop,loop[1:]+loop[:1]))
        c=sum(e.c for e in loop);b=sum(e.b for e in loop)
        anchor=sum(e.origin.startswith('anchor') for e in loop)
        steps=sum(e.origin.startswith('step') for e in loop)
        assert 0<=anchor<=2 and c>0 and -b/c==v
        assert c==(anchor if mode=='radius' else steps)
        assert mode!='unbounded' or anchor==0
        free=b-(bound*steps if mode=='radius' else bound*anchor if mode=='minimum' else 0)
        assert free+v*c+(0 if bound is None else bound*(steps if mode=='radius' else anchor))==0
        assert all(slacks[k]==0 for k in ids)
        proof.update(certificate='cycle',constant=free,fixed_intercept=b,charge=c,anchors=anchor,
            step_edges=steps,loop=[[k,e.u,e.v,e.origin] for k,e in zip(ids,loop)],cycle_digest=fingerprint(loop))
    return proof,x
def solve(model,mode,bound=None):
    n,lo,hi,links,q,jumps=model
    edges=edges_of(model,mode,bound)
    sol=optimize_graph(n+1,edges)
    proof,x=certificate(n,edges,sol,mode,bound)
    v=proof['value']
    change=max(abs(x[i]-a) for i,a in enumerate(q))
    step=max((abs(x[i]-x[j]) for i,j in jumps),default=None)
    if mode=='minimum':assert change<=bound
    if mode=='radius':
        assert change==v and (step is None or step<=bound)
    else:assert step==v if jumps else v==0
    proof.update(achieved_step=step,achieved_change=change)
    return proof,x
def flow(models,e0):
    # Share the window caps. A short component still constrains the radius.
    first=[solve(m,'minimum',e0) for m in models]
    free=[solve(m,'unbounded') for m in models]
    g0=max((p['value'] for m,(p,x) in zip(models,first) if m[-1]),default=None)
    gi=max((p['value'] for m,(p,x) in zip(models,free) if m[-1]),default=None)
    last=[solve(m,'radius',gi if gi is not None else Z) for m in models]
    e1=max(p['value'] for p,x in last)
    assert e1>=e0 and max(p['achieved_change'] for p,x in first)==e0
    if gi is not None:
        assert gi<=g0 and (gi==g0)==(e0==e1) and 2*(e1-e0)>=g0-gi
    return (g0,gi,e1),list(zip(first,free,last))
