"""One analytic input. Check the predicted boundaries and a separate all-pairs LP."""
import argparse
from fractions import Fraction as Q
from itertools import pairwise
from pathlib import Path
import math
import traceback
from envelopes import Grid, V, ZERO, analyse, prove_witness
from linear import TOY, solve_cases
from records import TOL, dump, seal


def rho(u):
    return max(ZERO,min(u,Q(1)))


def G(t):
    return V*(rho(t-2)+rho(t-3))


def H(t,d):
    return -Q(12,5)*rho(t-d-1)


def R(d):
    return Q(6,5)*min(d,Q(1))


def mesh_certificate(z):
    # H breaks on integer t-d, G on integer t and R on integer d.
    triangles=0
    for l,r in pairwise(z.t):
        for a,b in pairwise(z.d):
            for u,v in ((r,a),(l,b)):
                for x in ((l,r,u),(a,b,v),(l-a,r-b,u-v)):
                    assert math.floor(min(x))+1>=max(x)
                t=(l+r+u)/3
                d=(a+b+v)/3
                assert 3*H(t,d)==H(l,a)+H(r,b)+H(u,v)
                assert 3*G(t)==G(l)+G(r)+G(u)
                assert 3*R(d)==R(a)+R(b)+R(v)
                triangles+=1
    return triangles


def peak_certificate(z):
    # Overlap of a falling head with the rising target forces a residual drop.
    spans=[]
    for l,r in pairwise(z.d):
        endpoints=[]
        for d in (l,r):
            a,b=max(Q(2),1+d),2+d
            drop=G(b)-G(a)-(H(b,d)-H(a,d))-V*(b-a)
            assert drop==2*R(d) and b-a==min(d,Q(1))
            endpoints.append(dict(d=d,a=a,b=b,drop=drop,lower=drop/2))
        # The same affine branches apply up to either end of this interval.
        assert r<=1 or l>=1
        spans.append(endpoints)
    u=Q(6,5)
    residual=[[ZERO]*3 for _ in z.t]
    residual[2]=[ZERO,u,u]
    residual[3]=[ZERO,-u,u]
    residual[4]=[ZERO,-u,-u]
    x=[[G(t)+v for v in row] for t,row in zip(z.t,residual)]
    # This witness is for the pointwise minimum before the rate and width caps.
    check=prove_witness(z,2*u,2*u,u,ZERO,x)
    assert [max(abs(v) for v in col) for col in zip(*residual)]==z.r
    return dict(lower=spans,upper_residual=residual,upper_check=check,
                argument="Piecewise affine overlap endpoints force twice the displayed peak. The triangle cap matches it.")


def predicted(z,S,W,r):
    # An independent proposed residual surface, affine in r on the entire front.
    x=1+r
    y=Q(14,5)-r
    residual=[[ZERO]*3 for _ in z.t]
    residual[2]=[r,x,x]
    residual[3]=[ZERO,r-Q(7,5),r-Q(2,5)]
    residual[4]=[-r,-x,-y]
    X=[[G(t)+v for v in row] for t,row in zip(z.t,residual)]
    check=prove_witness(z,S,W,y,r,X)
    increments=[[X[i+1][j]-X[i][j]-z.h[i+1][j]+z.h[i][j] for j in range(3)]
                for i in range(z.m-1)]
    assert increments[2]==[V-r,V,V-Q(7,5)]
    assert increments[3]==[V-r,V-(2*r-Q(2,5)),V]
    other=[v for i,row in enumerate(increments) if i not in (2,3) for v in row]
    assert min(other)>=0 and max(other)<=Q(33,10) and check["max_eye"]==Q(108,5)
    assert x+y==Q(19,5) and check["peak"]==y and check["excess"]==r
    return dict(residual=residual,checks=check,central_steps=increments[2:4],
                noncentral_min=min(other),noncentral_max=max(other))


def main(out):
    out.mkdir(parents=True,exist_ok=False)
    t=list(map(Q,range(26)))
    d=list(map(Q,range(3)))
    S,W=Q(1),Q(11,10)
    z=Grid(t,d,list(map(G,t)),[[H(i,j) for j in d] for i in t],list(map(R,d)))
    dump(out/"input.json",dict(**z.raw(),S=S,W=W))
    failures=[]
    try:
        result,evidence=analyse(z,S,W)
        dump(out/"exact.json",dict(result=result,evidence=evidence))
        predicted_bounds=dict(b=Q(19,10),e=Q(17,20),c=Q(14,5))
        assert result["status"]=="ok"
        mismatch=[k for k,v in predicted_bounds.items() if result[k]!=v]
        if mismatch:
            failures.append(dict(phase="boundary_prediction",keys=mismatch))
        B0,D0=Q(19,10),Q(17,20)
        offsets=[ZERO,B0,D0]
        conflicts={pair:cost-offsets[int(pair[0])]-offsets[int(pair[1])]
                   for pair,cost in result["D"].items() if cost>offsets[int(pair[0])]+offsets[int(pair[1])]}
        endpoints=[predicted(z,S,W,v) for v in (D0,Q(9,10))]
        assert result["q"]==Q(1,20) and max(conflicts.values())==result["q"]
        assert result["sum_min"]==result["c"]
        assert all(e["checks"]["B"]+e["checks"]["delta"]==result["c"] for e in endpoints)
        dump(out/"construction.json",dict(triangles=mesh_certificate(z),peak=peak_certificate(z),
             corner=[B0,D0],conflicts=conflicts,endpoints=endpoints,
             segment="All point and edge inequalities are linear in the residual and budgets. Interpolate the two endpoints with one weight."))
    except Exception as exc:
        failures.append(dict(phase="exact",error=type(exc).__name__,
                             lines=[(Path(t.filename).name,t.lineno) for t in traceback.extract_tb(exc.__traceback__)]))
    try:
        ordinary=solve_cases(z.raw(),S,W,TOY)
        dump(out/"ordinary.json",ordinary)
        expected=dict(B=result["b"],delta=result["e"],sum=result["sum_min"],
                      fixed19=max(result["e"],result["c"]-Q(19,10)))
        checks=[]
        for query in ordinary:
            name=query["case"]
            item=query["final"]
            if name=="corner":
                ok=item["state"]=="infeasible"
                checks.append(dict(case=name,ok=ok,state=item["state"]))
            else:
                diff=(abs(Q.from_float(item["objective"])-expected[name])
                      if item["state"]=="ok" else None)
                ok=diff is not None and diff<=TOL
                checks.append(dict(case=name,ok=ok,absolute_difference=diff,expected=expected[name]))
            if not ok:
                failures.append(dict(phase="ordinary",case=name))
        dump(out/"comparison.json",checks)
    except Exception as exc:
        failures.append(dict(phase="ordinary",error=type(exc).__name__,
                             lines=[(Path(t.filename).name,t.lineno) for t in traceback.extract_tb(exc.__traceback__)]))
    dump(out/"failures.json",failures)
    seal(out)
    if failures:
        raise RuntimeError("Preserve evidence and inspect the synthetic discrepancy before continuing")
    print("Exact analytic input and five ordinary LP checks passed")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,required=True)
    main(p.parse_args().out)
