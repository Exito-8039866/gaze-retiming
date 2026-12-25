"""Re-read primal witnesses and verify exact bounds and independent LP agreement."""
from fractions import Fraction as F
from pathlib import Path
import json
from itertools import pairwise
from records import verify,sha,read,write,seal,fingerprint,dump,private_read,TOL
from model import fetch,load,issue,evaluate
from graph import model,edges_of
def validate(z,tag,mode,bound,proof,x):
    data=model(z);n=data[0]
    x=list(map(F,x))
    value=F(proof['value'])
    assert proof['mode']==mode and (None if proof['fixed'] is None else F(proof['fixed']))==bound
    assert fingerprint(x)==proof['solution_sha256'] and x[n]==0 and len(x)==n+1
    edges=edges_of(data,mode,bound)
    assert proof['edges']==len(edges)
    slack=[e.b+e.c*value+x[e.u]-x[e.v] for e in edges]
    assert min(slack)==F(proof['minimum_slack'])>=0
    assert slack.count(0)==proof['tight_edges']
    result=evaluate(z,z.surface(x[:z.nv]))
    assert fingerprint(result)==fingerprint(proof['verified'])
    if mode=='radius':
        assert result['change']==value
        assert result['G'] is None or result['G']<=bound
    else:
        if mode=='minimum':assert result['change']<=bound
        assert value==(result['G'] or F(0))
    if value:
        loop=[]
        for k,u,v,origin in proof['loop']:
            e=edges[k]
            assert (e.u,e.v,e.origin)==(u,v,origin) and slack[k]==0
            loop.append(e)
        assert loop and all(u.v==v.u for u,v in pairwise(loop+[loop[0]]))
        assert len(loop)==len(set(e.v for e in loop)) and fingerprint(loop)==proof['cycle_digest']
        b=sum(e.b for e in loop);c=sum(e.c for e in loop)
        assert F(proof['fixed_intercept'])==b and F(proof['charge'])==c>0 and -b/c==value
        assert sum(e.origin.startswith('anchor') for e in loop)==proof['anchors']<=2
        assert sum(e.origin.startswith('step') for e in loop)==proof['step_edges']
        assert c==(proof['anchors'] if mode=='radius' else proof['step_edges'])
        assert F(proof['constant'])+proof['anchors']*(value if mode=='radius' else (bound or F(0)))+proof['step_edges']*(bound if mode=='radius' else value)==0
    else:assert proof['certificate']=='nonnegativity'
    return dict(key=z.key,component=z.part,problem=tag,exact=value,certificate=proof['certificate'],
        vertices=result['vertices'],triangles=result['all_triangles'],translated_triangles=result['translated_triangles'],
        step_pairs=result['step_pairs'],step_edges=proof.get('step_edges',0),anchor_edges=proof.get('anchors',0),
        primal_edges=len(edges),checked=1)
def main(root):
    out=root/'checked';out.mkdir()
    E=root/'exact';L=root/'linear';X=root/'witnesses'
    for path in [E,L,X]:verify(path)
    assert sha(X/'FILES.sha256')==json.loads((E/'checks.json').read_text())['private_digest']
    key=lambda x:(x['key'],int(x['component']))
    windows={r['key']:r for r in read(E/'windows.csv')}
    exact={key(r):r for r in read(E/'components.csv')}
    proofs={key(x):x for x in map(json.loads,(E/'certificates.jsonl').read_text().splitlines())}
    lp={key(r):r for r in read(L/'components.csv')}
    assert set(exact)==set(proofs)
    checks=[];summary=[];issues=[]
    for job in load(root):
        grids,e0=fetch(job)
        k=grids[0].key
        if k not in windows:
            issues.append(dict(key=k,stage='unresolved_graph'));continue
        try:
            w=windows[k];file=X/(k+'.json.gz')
            assert sha(file)==w['sha256']
            saved=private_read(file)
            assert e0==F(w['e0'])
            gi=F(w['Ginf']) if w['Ginf'] else None
            parts=[];bad=[]
            for z,values in zip(grids,saved,strict=True):
                idx=(k,z.part);row=exact[idx];ref=lp[idx];bundle=proofs[idx]
                assert fingerprint(bundle)==row['proof_sha256']
                assert F(row['e0'])==e0 and F(row['eta_part'])<=e0
                assert row['applicable']==ref['applicable']
                if gi is not None:assert F(row['cap_infinite'])==gi
                for name,mode,bound in [('G0','minimum',e0),('Ginf','unbounded',None),('e1','radius',gi or F(0))]:
                    proof=bundle['stages'][name]
                    data=validate(z,name,mode,bound,proof,values[name])
                    assert data['exact']==F(row[name] or '0')
                    required=ref['applicable']=='1' or name=='e1'
                    success=ref[name+'_state']=='ok'
                    gap=abs(F(ref[name])-data['exact']) if success and required else None
                    ok=success and (not required or gap<=TOL)
                    if not ok:bad.append((z.part,name))
                    parts.append(dict(**data,applicable=int(required),lp=ref[name],lp_gap=gap,lp_ok=int(ok)))
            checks.extend(parts)
            for name in ('G0','Ginf','e1'):
                vals=[r for r in parts if r['problem']==name and r['applicable']]
                if not vals:
                    assert not w[name];continue
                value=F(w[name])
                assert value==max(r['exact'] for r in vals)
                if all(r['lp_ok'] for r in vals):
                    num=max(F(r['lp']) for r in vals)
                    assert abs(num-value)<=TOL
                    if name=='Ginf':
                        assert all(F(lp[(k,z.part)]['lp_own_cap'])==num for z in grids)
            if bad:issues.append(dict(key=k,stage='ordinary_lp',pairs=bad))
            summary.append(dict(key=k,parts=len(grids),proofs=len(parts),exact_ok=1,lp_ok=int(not bad),
                max_gap=max((r['lp_gap'] for r in parts if r['lp_gap'] is not None),default=None)))
        except Exception as exc:issues.append(issue(exc,'audit',key=k))
    dump(out/'issues.json',issues)
    if not summary:raise RuntimeError('check proof records')
    write(out/'checks.csv',checks);write(out/'windows.csv',summary)
    dump(out/'totals.json',dict(windows=len(summary),review=len(issues),programs=len(checks),
        certificates=sum(x['certificate']=='cycle' for x in checks),
        primal_edges=sum(x['primal_edges'] for x in checks),translated_triangles=sum(x['translated_triangles'] for x in checks),
        max_gap=max((x['lp_gap'] for x in checks if x['lp_gap'] is not None),default=None)))
    seal(out)
    print('Audit retained',len(summary),'windows',len(checks),'proofs',len(issues),'issues')
if __name__=='__main__':main(Path('../work'))
