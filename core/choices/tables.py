"""Paired, non-imputed tables with the original window as the main unit."""
import argparse
from fractions import Fraction as Q
from itertools import groupby, pairwise
from pathlib import Path
from statistics import median
from records import METHODS, TOL, dump, read, seal, verify, write


def quantiles(x):
    if not x:
        return ("", "", "")
    a = sorted(x)
    return median(a), a[(95 * len(a) - 1) // 100], a[-1]


def make_windows(rows):
    out = []
    for seq, seqrows in groupby(rows, key=lambda r: r["seq"]):
        group = list(seqrows)
        first = group[0]
        assert int(seq) == len(out) // len(METHODS)
        prefix = {k: first[k] for k in ("seq", "split", "person", "key")}
        assert all(all(r[k] == v for k, v in prefix.items()) for r in group)
        assert [r["method"] for r in group] == list(METHODS) * (len(group) // len(METHODS))
        for method in METHODS:
            a = [r for r in group if r["method"] == method]
            assert [int(r["component"]) for r in a] == list(range(len(a)))
            assert all(Q(x["end"]) < Q(y["start"]) for x, y in pairwise(a))
            pos = max(int(r["positive"]) for r in a)
            assert all(int(r["positive_window"]) == pos for r in a)
            item = dict(**prefix, positive=pos, components=len(a), method=method,
                        S_star=max(Q(r["S_star"]) for r in a), W_star=max(Q(r["W_star"]) for r in a),
                        status="unresolved", S="", W="", S_components="", W_components="")
            if all(r["status"] == "ok" for r in a):
                item["status"] = "ok"
                for metric in ("S", "W"):
                    item[metric] = max(Q(r[metric]) for r in a)
                    item[metric+"_components"] = ",".join(
                        str(r["component"]) for r in a if Q(r[metric]) == item[metric])
            out.append(item)
    return out


def result(val, tol):
    if val == "":
        return "unknown"
    return "win" if val < -tol else "loss" if val > tol else "tie"


def paired(rows, level):
    out = []
    for i in range(0, len(rows), len(METHODS)):
        group = rows[i:i+len(METHODS)]
        assert tuple(r["method"] for r in group) == METHODS
        ref = group[-1]
        for r in group:
            assert ref["key"] == r["key"] and r.get("component") == ref.get("component")
            item = dict(level=level, seq=r["seq"], split=r["split"], person=r["person"], key=r["key"],
                        component=r.get("component", ""), positive=int(r["positive"]), method=r["method"],
                        status=r["status"], SW_status=ref["status"])
            for metric in ("S", "W"):
                a = Q(r[metric]) if r["status"] == "ok" else ""
                b = Q(ref[metric]) if ref["status"] == "ok" else ""
                diff = a - b if a != "" and b != "" else ""
                item[metric] = a
                item["SW_"+metric] = b
                item["delta_"+metric] = diff
                item["decimal_delta_"+metric] = float(diff) if diff != "" else ""
                item[metric+"_exact"] = result(diff, Q(0))
                item[metric+"_tol"] = result(diff, TOL)
            out.append(item)
    return out


def summary(a, level, group, method, mode):
    v = [r for r in a if r["method"] == method]
    def people(rows):
        return len({r["person"] for r in rows})
    sc, wc = "S_"+mode, "W_"+mode
    ok = [r for r in v if r[sc] != "unknown" and r[wc] != "unknown"]
    row = dict(level=level, group=group, method=method, rule=mode,
               n=len(v), people=people(v), paired=len(ok), unknown=len(v)-len(ok))
    for metric in ("S", "W"):
        field = metric+"_"+mode
        for state in ("win", "tie", "loss", "unknown"):
            rows = [r for r in v if r[field] == state]
            row[metric+"_"+state] = len(rows)
            row[metric+"_"+state+"_people"] = people(rows)
        row[metric+"_different_people"] = people([r for r in ok if r[field] != "tie"])
        assert sum(row[metric+"_"+state] for state in ("win","tie","loss","unknown")) == len(v)
        for name in (metric, "delta_"+metric):
            scores = [r[name] for r in v if r[name] != ""]
            row[name+"_n"] = len(scores)
            for label, value in zip(("median","p95","max"), quantiles(scores)):
                col = name+"_"+label
                row[col] = value
                row[col+"_decimal"] = float(value) if value != "" else ""
    for first in ("win","tie","loss"):
        for second in ("win","tie","loss"):
            subset = [r for r in ok if (r[sc], r[wc]) == (first, second)]
            label = "S_"+first+"_W_"+second
            row[label] = len(subset)
            row[label+"_people"] = people(subset)
    assert sum(row["S_"+x+"_W_"+y] for x in ("win","tie","loss") for y in ("win","tie","loss")) == len(ok)
    row["any_difference_people"] = people([r for r in ok if (r[sc], r[wc]) != ("tie","tie")])
    return row


def summarize(components, windows):
    pairs, groups = [], []
    for level, values in (("component", components), ("window", windows)):
        recent = paired(values, level)
        pairs.extend(recent)
        for sel in ("all", "positive", "dev", "holdout", "dev_positive", "holdout_positive", "identity"):
            a = [r for r in recent if (sel == "all" or sel == r["split"] or
                 (sel in ("positive",r["split"]+"_positive") and r["positive"]) or
                 (sel == "identity" and not r["positive"]))]
            for method in METHODS:
                for mode in ("exact", "tol"):
                    row = summary(a, level, sel, method, mode)
                    if level == "window" and sel in ("all","positive","dev","holdout","identity"):
                        assert row["n"] == dict(all=700, positive=83, dev=132, holdout=568, identity=617)[sel]
                    if level == "component" and sel in ("all", "positive"):
                        assert row["n"] == (701 if sel == "all" else 84)
                    groups.append(row)
    return pairs, groups


def report(args):
    verify(args.checked)
    args.out.mkdir(parents=True, exist_ok=False)
    rows = read(args.checked / "components.csv")
    windows = make_windows(rows)
    assert len(rows) == 701*len(METHODS) and len(windows) == 700*len(METHODS)
    pairs, groups = summarize(rows, windows)
    write(args.out / "windows.csv", windows)
    write(args.out / "paired.csv", pairs)
    write(args.out / "groups.csv", groups)
    write(args.out / "tradeoffs.csv",
          [r for r in pairs if r["S_exact"] == "loss" and r["W_exact"] == "win"], list(pairs[0]))
    write(args.out / "disagreements.csv", [r for r in pairs if r["S_exact"] != r["S_tol"] or
          r["W_exact"] != r["W_tol"] or "unknown" in (r["S_exact"],r["W_exact"])], list(pairs[0]))
    primary = []
    for r in groups:
        if r["level"] == "window" and r["method"] in ("Q", "S-only"):
            metric = "S" if r["method"] == "Q" else "W"
            item = {k: r[k] for k in ("group","method","rule","n","people","paired","unknown")}
            item.update(metric=metric, win=r[metric+"_win"], tie=r[metric+"_tie"], loss=r[metric+"_loss"],
                        difference_people=r[metric+"_different_people"],
                        median_change=r["delta_"+metric+"_median"], p95_change=r["delta_"+metric+"_p95"],
                        max_change=r["delta_"+metric+"_max"])
            primary.append(item)
    write(args.out / "primary.csv", primary)
    dump(args.out / "definitions.json", dict(direction="method minus SW, smaller wins", units=dict(
         S="degrees per 40 ms of delay", W="degrees"), tolerance=TOL, p95="nearest rank",
         primary=["window Q on S", "window S-only on W"],
         unknown="not imputed, comparison and statistic denominators are explicit",
         groups="positive means peak R > 0 in the stated unit. Splits are unchanged."))
    seal(args.out)
    print("window rows", len(windows), "paired rows", len(pairs), "group rows", len(groups))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--checked", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    report(p.parse_args())
