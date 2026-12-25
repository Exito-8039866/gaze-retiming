"""Fully specified cases, including a separate brute two-variable oracle."""
from methods import Model,priority,quadratic,tropical,areas
from common import F,fp,dump
from itertools import product
import sys

def test(name,q,lo,hi,arcs,w,rf,rr,ls,kl,radius):
    m=Model(lo,hi,arcs,q,list(map(F,w)))
    a,_=priority(m,range(m.n))
    b,_=priority(m,list(reversed(range(m.n))))
    c,proof=quadratic(m)
    d,t=tropical(m)
    assert a==rf and b==rr and c==ls and d==kl and t["theta"]==radius,(name,a,b,c,d)
    assert m.zero==(radius==0)
    return dict(name=name,forward=a,reverse=b,weighted=c,tropical=d,radius=radius,kkt=proof["kkt"])

def run():
    edge=[(0,1,1),(1,0,1)]
    cases=[]
    for w,s in [([1,1],F(1,2)),([1,3],F(3,4))]:
        cases.append(test("pair"+str(w[1]),[0,2],[-3]*2,[3]*2,edge,w,[0,1],[1,2],[s,1+s],[F(1,2),F(3,2)],F(1,2)))
    cases.append(test("lock",[0,2],[0,-3],[0,3],edge,[1,1],[0,1],[0,1],[0,1],[0,1],1))
    cases.append(test("negative and parallel",[0,2],[-3]*2,[3]*2,[(0,1,-1),(0,1,1),(1,0,3)],
                      [1,1],[0,-1],[3,2],[F(3,2),F(1,2)],[F(3,2),F(1,2)],F(3,2)))
    cases.append(test("unchanged",[0,1],[-3]*2,[3]*2,edge,[1,1],[0,1],[0,1],[0,1],[0,1],0))
    # An unrelated free variable distinguishes an endpoint from a centered witness.
    cases.append(test("free third coordinate",[0,2,0],[-3]*3,[3]*3,edge,[1]*3,[0,1,0],[1,2,0],
                      [F(1,2),F(3,2),0],[F(1,2),F(3,2),F(-1,2)],F(1,2)))
    w=areas([F(0),F(1),F(3)],[F(0),F(2)])
    assert w==[F(2,3),F(1,3),F(5,3),F(4,3),F(2,3),F(4,3)]
    count=drops=0;results=[]
    # Boxes and difference limits are integral, so polygon vertices and
    # clipped priority choices are integral. Half steps suffice for minimax.
    for l,h,p,r,b in product([-2,0],[0,2],[-3,0,3],[-3,0,3],[-2,-1,0,1,2]):
        xx=[(F(u,2),F(v,2)) for u in range(l*2,h*2+1) for v in range(-4,5) if v-u<=2*b]
        if not xx: continue
        m=Model([l,-2],[h,2],[(0,1,b)],[p,r],[F(1),F(3)])
        s,_=priority(m,[0,1]);t,_=priority(m,[1,0])
        assert tuple(s)==min(xx,key=lambda y:(abs(y[0]-p),abs(y[1]-r)))
        assert tuple(t)==min(xx,key=lambda y:(abs(y[1]-r),abs(y[0]-p)))
        y,pr=tropical(m)
        assert pr["theta"]==min(max(abs(u-p),abs(v-r)) for u,v in xx)
        # Independent weighted projection onto the box, or its intersection
        # with v=u+b when the unconstrained box optimum violates the edge.
        clip=lambda a,x,b:max(a,min(b,x))
        u=clip(l,p,h); v=clip(-2,r,2)
        if v-u>b:
            u=clip(max(l,-2-b),F(p+3*(r-b),4),min(h,2-b));v=u+b
        sol,pr=quadratic(m)
        assert sol==[u,v]
        drops+=pr["drops"];count+=1;results.append([s,t,y,sol])
    # A deliberately redundant edge is most violated at the start.
    # It must leave the working set when the two inner boxes become active.
    switch=Model([F(1,2),-3],[3,F(-1,2)],[(0,1,0)],[-1,1],[F(1),F(1)])
    sx,sp=quadratic(switch)
    assert sx==[F(1,2),F(-1,2)] and sp["drops"]>0
    drops+=sp["drops"]
    try: tropical(Model([-5,-5],[5,5],[(0,1,-2),(1,0,1)],[1,0],[F(1)]*2))
    except ArithmeticError:pass
    else:raise AssertionError("missed positive cycle")
    return dict(cases=cases,areas=w,enumerated=count,checks_sha256=fp(results),active_drops=drops,
                inconsistent_cycle_rejected=True,drop_case=dict(x=sx,drops=sp["drops"],kkt=sp["kkt"]))
if __name__=="__main__":
    v=run();dump(sys.argv[1],v);print("PASS",len(v["cases"]),v["enumerated"],v["active_drops"])
