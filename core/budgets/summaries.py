"""Pair windows by their original keys and intersect their component regions."""
import argparse
from collections import Counter
from fractions import Fraction as Q
from itertools import groupby, pairwise
from pathlib import Path
from statistics import median
from records import TOL, dump, read, seal, verify, write


def windows(rows):
    out=[]
    for seq,block in groupby(rows,key=lambda r:r["seq"]):
        a=list(block)
        assert int(seq)==len(out) and [int(r["component"]) for r in a]==list(range(len(a)))
        assert all(Q(l["end"])<Q(r["start"]) for l,r in pairwise(a))
        head={k:a[0][k] for k in ("key","seq","split","person")}
        assert all(all(r[k]==v for k,v in head.items()) for r in a)
        known=[r for r in a if r["status"]=="ok"]
        pos=max(int(r["positive"]) for r in a)
        assert all(int(r["positive_window"])==pos for r in a)
        complete=len(a)==len(known)
        any_q=max((Q(r["q"]) for r in known),default=None)
        state="ok" if complete else "unresolved"
        for s in ("empty","hard_infeasible","lock_conflict"):
            if any(r["status"]==s for r in a):
                state=s
        row=dict(**head,components=len(a),positive=pos,status=state,b="",e="",c="",q="",
                 sum_min="",B2_status="",delta2="",b_terms="",e_terms="",c_terms="",
                 q_largest_component=any_q if complete else "",any_exact="",any_tol="",
                 component_flags=",".join(r["status"] for r in a),
                 original_ok=int(all(r["original_ok"]=="1" for r in a)),
                 common_ok=int(all(r["common_ok"]=="1" for r in a)),
                 lp_count=sum(int(r["lp_count"]) for r in a),lp_matches=sum(int(r["lp_matches"]) for r in a))
        for tag,eps in (("exact",Q(0)),("tol",TOL)):
            if any_q is not None and any_q>eps:
                row["any_"+tag]=1
            elif complete:
                row["any_"+tag]=0
        if complete:
            for k in ("b","e","c"):
                row[k]=max(Q(r[k]) for r in a)
                row[k+"_terms"]=",".join(r["component"] for r in a if Q(r[k])==row[k])
            b,e,c=row["b"],row["e"],row["c"]
            q=max(Q(0),c-b-e)
            row.update(q=q,sum_min=max(c,b+e),B2_status="ok" if b<=2 else "infeasible",
                       delta2=max(e,c-2) if b<=2 else "")
            assert q<=any_q
            if b<=2:
                assert row["delta2"]==max(Q(r["delta2"]) for r in a)
        out.append(row)
    return out


def describe(values):
    if not values:
        return [""]*4
    pos=[v for v in values if v>0]
    return [min(values),median(values),max(values),min(pos,default="")]


def group(a,unit,name,rule,eps):
    def persons(x):
        return len({r["person"] for r in x})
    known=[r for r in a if r["status"]=="ok"]
    fixed=[r for r in known if r["B2_status"]=="ok"]
    above=[r for r in known if Q(r["q"])>eps]
    any_pos=([r for r in a if r["any_"+rule]==1] if unit=="window" else above)
    uncertain=(sum(r["any_"+rule]=="" for r in a) if unit=="window" else len(a)-len(known))
    result=dict(unit=unit,group=name,rule=rule,threshold=eps,n=len(a),people=persons(a),known=len(known),
                unknown=len(a)-len(known),q_positive=len(above),q_positive_people=persons(above),
                q_at_or_below=len(known)-len(above),any_component_q_positive=len(any_pos),
                any_component_people=persons(any_pos),any_unknown=uncertain,
                cap2_feasible=len(fixed),cap2_infeasible=len(known)-len(fixed),
                cap2_unknown=len(a)-len(known),cap2_excess_above=sum(Q(r["b"])-2>eps for r in known),
                lp_count=sum(int(r["lp_count"]) for r in a),lp_matches=sum(int(r["lp_matches"]) for r in a),
                original_matches=sum(int(r["original_ok"]) for r in a),
                common_matches=sum(int(r["common_ok"]) for r in a))
    for key in ("b","e","c","q","sum_min","delta2"):
        cohort=fixed if key=="delta2" else known
        data=[Q(r[key]) for r in cohort]
        nonzero=[r for r in cohort if Q(r[key])>eps]
        result[key+"_n"]=len(data)
        result[key+"_above"]=len(nonzero)
        result[key+"_people"]=persons(nonzero)
        for label,v in zip(("min","median","max","min_strictly_positive"),describe(data)):
            result[key+"_"+label]=v
            result[key+"_"+label+"_decimal"]="" if v=="" else float(v)
        values=[Q(r[key]) for r in nonzero]
        result[key+"_min_above"]=min(values,default="")
        result[key+"_max_above"]=max(values,default="")
    assert result["q_above"]==result["q_positive"] and len(above)<=len(any_pos)
    return result


def report(args):
    verify(args.checked)
    args.out.mkdir(parents=True,exist_ok=False)
    components=read(args.checked/"components.csv")
    wins=windows(components)
    assert len(wins)==700 and len(components)==701
    write(args.out/"windows.csv",wins)
    groups=[]
    for unit,rows in (("window",wins),("component",components)):
        for name in ("all","positive","identity","dev","holdout","dev_positive","holdout_positive"):
            a=[r for r in rows if name=="all" or name==r["split"] or
               (name in ("positive",r["split"]+"_positive") and int(r["positive"])) or
               (name=="identity" and not int(r["positive"]))]
            if unit=="window" and name in ("dev","holdout","positive","identity"):
                assert len(a)==dict(dev=132,holdout=568,positive=83,identity=617)[name]
            if unit=="component" and name=="positive":
                assert len(a)==84
            for rule,eps in (("exact",Q(0)),("tol",TOL)):
                groups.append(group(a,unit,name,rule,eps))
    write(args.out/"groups.csv",groups)
    write(args.out/"mixed_term.csv",[r for r in wins if r["any_exact"]==1],list(wins[0]))
    write(args.out/"separated.csv",[r for r in wins if r["components"]>1],list(wins[0]))
    dump(args.out/"definitions.json",dict(units="degrees",tolerance=TOL,
         main="Each original component has its own fixed half-rate and half-width. The original interval is never trimmed.",
         positive="Original peak R above zero at this unit.",
         q="First take the largest b, e and c separately within a window. Then compute max(0,c-b-e).",
         comparison="Strict and tolerance counts use > 0 and > 1e-7. Fixed-cap feasibility and all extrema remain exact.",
         statuses={unit:dict(Counter(r["status"] for r in rows)) for unit,rows in (("window",wins),("component",components))}))
    seal(args.out)
    print("Budget tables",len(wins),len(components),len(groups))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--checked",type=Path,required=True)
    parser.add_argument("--out",type=Path,required=True)
    report(parser.parse_args())
