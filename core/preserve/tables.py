"""Per-component and within-window summaries, with exact comparisons before rounding."""
from collections import defaultdict
from itertools import groupby, pairwise
from fractions import Fraction as F
from decimal import Decimal, getcontext
from pathlib import Path
from statistics import median
import argparse
from inputs import companion, TOL, LABELS
from geometry import root

PRECISION=100
getcontext().prec=PRECISION
BANDS=("all","positive","q_rate_high","dev","holdout","identity","dev_positive","holdout_positive",
       "dev_high","holdout_high")
CODES=("less","tie","greater","unresolved","not_applicable")


def dec(v):
    return Decimal(v.numerator)/Decimal(v.denominator) if isinstance(v,F) else Decimal(v)


def sqrt_order(a,b,eps):
    if a==b:
        return "tie"
    # sqrt(A) - sqrt(B) > e iff d=A-B-e^2>0 and d^2 > 4 e^2 B.
    lo,hi=sorted((a,b))
    d=hi-lo-eps*eps
    return ("less" if a<b else "greater") if d>0 and d*d>4*eps*eps*lo else "tie"


def order(a,b,metric,eps):
    if metric=="RMSE":
        return sqrt_order(a,b,eps)
    return "less" if a+eps<b else "greater" if b+eps<a else "tie"


def change(a,b,metric):
    if metric!="RMSE":
        return a-b
    v=root(a,PRECISION)-root(b,PRECISION)
    for eps in (F(0),TOL):
        state=sqrt_order(a,b,eps)
        approx="less" if v < -dec(eps) else "greater" if v>dec(eps) else "tie"
        if approx!=state:
            high,low=max(a,b),min(a,b)
            edge=high-low-eps*eps
            assert state=="tie" and edge>=0 and edge**2==4*eps**2*low
            v=dec(eps)*(-1 if a<b else 1)
    return v


def stats(vals):
    if not vals:
        return dict(minimum="",median="",p95="",maximum="")
    a=sorted(vals)
    return dict(minimum=a[0],median=median(a),p95=a[(95*len(a)-1)//100],maximum=a[-1])


def merge(block,unit):
    first=block[0]
    names=("seq","key","person","split")
    base={k:first[k] for k in names}
    assert all(all(r[k]==base[k] for k in names) for r in block)
    assert len(block)%5==0 and [r["method"] for r in block]==list(LABELS)*(len(block)//5)
    parts=block[::5]
    if unit=="window":
        assert [int(p["component"]) for p in parts]==list(range(len(parts)))
        assert all(F(p["end"])<F(q["start"]) for p,q in pairwise(parts))
    else:
        assert len(parts)==1
    base.update(unit=unit,component="" if unit=="window" else first["component"],
                components=len(parts),positive=max(int(v["positive"]) for v in parts),
                any_q_rate_high=max(int(v["prior_q_rate_high"]) for v in parts),
                S_star=max(F(a["S_star"]) for a in parts),W_star=max(F(a["W_star"]) for a in parts),
                eta_ok=min(int(r["eta_ok"]) for r in parts),eta=max(F(r["eta"]) for r in parts))
    variants={}
    for name in LABELS:
        a=[r for r in block if r["method"]==name]
        area=sum(F(v["area"]) for v in a)
        integral=sum(F(v["integral"]) for v in a)
        assert integral==sum(F(v["midpoint_integral"]) for v in a)
        valid=[r for r in a if r["G_state"]=="ok"]
        assert all(r["G_state"] in ("ok","not_applicable") for r in a)
        score=max((F(r["G"]) for r in valid),default=None)
        data=dict(method=name,stable=min(int(v["stable"]) for v in a),G=score,
                  G_state="ok" if valid else "not_applicable",G_comparable=len(valid),G_short=len(a)-len(valid),
                  area=area,integral=integral,mse=integral/area,RMSE=root(integral/area,PRECISION),
                  G_components=",".join(r["component"] for r in valid if F(r["G"])==score))
        for k in ("S","W","change"):
            data[k]=max(F(r[k]) for r in a)
            data[k+"_components"]=",".join(r["component"] for r in a if F(r[k])==data[k])
        variants[name]=data
    base["q_rate_high"]=int(variants["Q"]["S"]>base["S_star"])
    assert base["eta"]==variants["P"]["change"]
    assert all(x["area"]==variants["Q"]["area"] for x in variants.values())
    return base,variants


def pairs(base,v):
    tasks=[("P",k,"change") for k in ("SW","Mid","S-only")]
    tasks.extend((k,"Q",metric) for k in LABELS if k!="Q" for metric in ("G","RMSE"))
    for method,ref,metric in tasks:
        x,y=v[method],v[ref]
        key="mse" if metric=="RMSE" else metric
        a,b=x[key],y[key]
        reason=""
        if a is None or b is None:
            state="not_applicable"
            reason="no_one_step_pair"
        elif (method=="P" and not base["eta_ok"]) or (metric=="change" and not y["stable"]):
            state="unresolved"
            reason="LP_conflict" if not base["eta_ok"] else "unstable_comparator"
        else:
            state="ok"
        diff=change(a,b,metric) if a is not None and b is not None else None
        yield dict(**base,method=method,reference=ref,metric=metric,method_stable=x["stable"],
            reference_stable=y["stable"],value=x[metric],baseline=y[metric],delta=diff,
            delta_decimal=float(diff) if diff is not None else "",state=state,reason=reason,
            exact=order(a,b,metric,F(0)) if state=="ok" else state,
            tol=order(a,b,metric,TOL) if state=="ok" else state)


def member(r,g):
    return (g=="all" or r["split"]==g or (g=="identity" and not r["positive"])
            or (g in ("positive",r["split"]+"_positive") and r["positive"])
            or (g in ("q_rate_high",r["split"]+"_high") and r["q_rate_high"]))


def people(rows):
    return len({r["person"] for r in rows})


def describe(prefix,v,values):
    result=dict(**prefix,n=len(v),people=people(v),known=len(values))
    for k,score in stats(values).items():
        result[k]=score
        result[k+"_decimal"]=float(score) if score!="" else ""
    return result


def groups(compare,values):
    partition=defaultdict(list)
    for r in compare:
        partition[r["unit"],r["method"],r["reference"],r["metric"]].append(r)
    paired=[]
    for (unit,name,ref,metric),block in partition.items():
        for g in BANDS:
            a=[r for r in block if member(r,g)]
            for rule in ("exact","tol"):
                prefix=dict(unit=unit,group=g,method=name,reference=ref,metric=metric,rule=rule)
                item=describe(prefix,a,[r["delta"] for r in a if r["state"]=="ok"])
                for state in CODES:
                    subset=[r for r in a if r[rule]==state]
                    item[state]=len(subset)
                    item[state+"_people"]=people(subset)
                assert sum(item[k] for k in CODES)==len(a)
                item["non_tie_people"]=people([r for r in a if r[rule] in ("greater","less")])
                paired.append(item)
    assert len(partition)==22 and len(paired)==len(BANDS)*44
    original=[]
    for unit in ("component","window"):
        for name in LABELS:
            cohort=[r for r in values if r["unit"]==unit and r["method"]==name]
            for g in BANDS:
                a=[r for r in cohort if member(r,g)]
                for metric in ("change","G","RMSE","S","W"):
                    known=[r for r in a if r[metric] is not None]
                    for rule,eps in (("exact",F(0)),("tol",TOL)):
                        nz=[r for r in known if (r["mse"]>eps*eps if metric=="RMSE" else r[metric]>eps)]
                        prefix=dict(unit=unit,group=g,method=name,metric=metric,rule=rule)
                        item=describe(prefix,a,[r[metric] for r in known])
                        item.update(above=len(nz),above_people=people(nz),at_or_below=len(known)-len(nz),
                            not_applicable=len(a)-len(known),unstable=sum(not r["stable"] for r in a),
                            eta_disputed=sum(not r["eta_ok"] for r in a),
                            min_above=min((r[metric] for r in nz),default=""),max_above=max((r[metric] for r in nz),default=""))
                        original.append(item)
    return paired,original


def run(args):
    rec,_=companion(args.choices)
    rec.verify(args.checked)
    args.out.mkdir(parents=True,exist_ok=False)
    rows=rec.read(args.checked/"components.csv")
    summaries=[]
    compare=[]
    for unit,field,size in (("window","key",700),("component","index",701)):
        markers=[]
        for _,it in groupby(rows,lambda v:v[field]):
            base,v=merge(list(it),unit)
            assert int(base["seq"])==len(markers) if unit=="window" else True
            markers.append(base)
            summaries.extend(dict(**base,**r) for r in v.values())
            compare.extend(pairs(base,v))
        assert len(markers)==size and sum(r["positive"] for r in markers)==(83 if unit=="window" else 84)
        if unit=="window":
            assert sum(r["split"]=="dev" for r in markers)==132
            assert sum(r["split"]=="holdout" for r in markers)==568
    paired,raw=groups(compare,summaries)
    assert len(compare)==1401*11 and len(summaries)==1401*5
    rec.write(args.out/"windows.csv",[r for r in summaries if r["unit"]=="window"])
    rec.write(args.out/"components.csv",[r for r in summaries if r["unit"]=="component"])
    rec.write(args.out/"paired.csv",compare)
    rec.write(args.out/"groups.csv",paired)
    rec.write(args.out/"method_groups.csv",raw)
    rec.write(args.out/"primary.csv",[r for r in paired if r["unit"]=="window" and r["group"] in
        ("all","positive","q_rate_high","dev","holdout") and r["method"]=="P"])
    rec.write(args.out/"changes.csv",[r for r in compare if r["state"]!="ok" or r["exact"]!="tie"],list(compare[0]))
    rec.write(args.out/"disagreements.csv",[r for r in compare if r["exact"]!=r["tol"] or r["state"]=="unresolved"],list(compare[0]))
    rec.dump(args.out/"definitions.json",dict(contrasts="Method minus reference. Smaller change wins. Negative G or RMSE difference means a decrease.",
        methods=LABELS,threshold=TOL,strict="Exact fractions, including squared RMSE comparisons.",
        tolerance="Inclusive ties. Root differences tested by rational squaring and checked with 100-digit decimals.",
        windows="Take maxima separately for change and G on eligible components. Pool area and integral before the square root.",
        positive="Original peak error strictly positive at the displayed level.",
        q_rate_high="Original Q rate strictly exceeds the optimum at the displayed level. Also retain the any-component flag.",
        quantiles="Median includes the mean of the middle two for even n. P95 uses nearest rank.",
        applicability="A missing one-step pair is not a zero. Untested cases are never assigned ties.",
        scope="Within-source results only. The high-rate group was identified in the earlier comparison."))
    rec.seal(args.out)
    print("Paired results",len(compare),"group rows",len(paired),len(raw))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("choices","checked","out"):
        p.add_argument("--"+name,type=Path,required=True)
    run(p.parse_args())
