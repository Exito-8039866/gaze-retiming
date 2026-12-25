"""Checks over the same frozen vertices. No public trace samples."""
from fractions import Fraction as F
from itertools import pairwise,groupby
from pathlib import Path
from collections import Counter
import traceback, json
from records import sha,verify,read,private_read,fingerprint
from inputs import Grid,flatten,V

def issue(e,stage,**fields):
    return dict(**fields,stage=stage,reason=type(e).__name__,
        lines=[[Path(t.filename).name,t.name,t.lineno] for t in traceback.extract_tb(e.__traceback__)])

def load(root):
    path=root/'list'
    verify(path);verify(root/'subset')
    assert json.loads((path/'source.json').read_text())['subset_digest']==sha(root/'subset/FILES.sha256')
    rows=read(path/'selected.csv')
    jobs=[]
    for key,seq in groupby(rows,key=lambda x:x['key']):
        selected=list(seq)
        assert all(int(r['parts'])==len(selected) for r in selected)
        assert len(set(r['e0'] for r in selected))==1
        assert [int(r['component']) for r in selected]==list(range(len(selected)))
        jobs.append((root,selected))
    assert len(jobs)==12 and len(rows)==13
    return jobs

def fetch(job):
    root,selected=job
    models=[]
    for r in selected:
        p=root/'subset'/('%04d.json.gz'%int(r['index']))
        assert sha(p)==r['sha256']
        z=Grid(private_read(p))
        assert (z.key,z.part,z.seq)==(r['key'],int(r['component']),int(r['seq']))
        assert fingerprint([z.t,z.d,z.events,z.r])==r['grid_sha256']
        assert z.s==F(r['S']) and z.w==F(r['W'])
        models.append(z)
    assert all(z.d[-1]<y.d[0] for z,y in pairwise(models))
    return models,F(selected[0]['e0'])

def evaluate(z,x):
    assert len(x)==z.m and all(len(row)==z.n for row in x)
    for i,row in enumerate(x):
        assert max(row)-min(row)<=z.w
        for j,v in enumerate(row):
            assert abs(v-z.g[i])<=min(z.r[j],2)
            assert abs(v-z.h[i][j])<=22
            if i in (0,z.m-1):assert v==z.g[i]
            if i:
                inc=v-z.h[i][j]-x[i-1][j]+z.h[i-1][j]
                assert abs(inc)<=V*(z.t[i]-z.t[i-1])
            if j:assert abs(v-row[j-1])<=z.s*(z.d[j]-z.d[j-1])
    assert all(max(abs(row[j]-q) for row,q in zip(x,z.g))==z.r[j] for j in range(z.n))
    assert max(max(row)-min(row) for row in x)==z.w
    assert max(abs(row[j]-row[j-1])/(z.d[j]-z.d[j-1]) for row in x for j in range(1,z.n))==z.s
    diff=max(abs(a-b) for a,b in zip(flatten(x),flatten(z.X['Q']),strict=True))
    index={v:i for i,v in enumerate(z.d)}
    starts=sorted(set(z.d) & {v-1 for v in z.d})
    assert bool(starts)==(z.d[-1]-z.d[0]>=1)
    assert starts==[v for v in z.d if v<=z.d[-1]-1]
    assert [v+1 for v in starts]==[v for v in z.d if v>=z.d[0]+1]
    peak=max(((abs(row[index[d+1]]-row[index[d]]),i,index[d],index[d+1])
           for i,row in enumerate(x) for d in starts),default=(None,None,None,None))
    triangles=0
    for a,b in pairwise(starts):
        assert index[b]==index[a]+1 and index[b+1]==index[a+1]+1
        for i in range(z.m-1):
            corners=[(i,a),(i+1,a),(i+1,b),(i,b)]
            for k in (1,3):
                # For each triangle, the two functions share barycentric weights.
                corners3=[corners[k],corners[0],corners[2]]
                assert all(abs(x[u][index[v+1]]-x[u][index[v]])<=peak[0] for u,v in corners3)
                triangles+=1
    assert triangles==2*(z.m-1)*max(len(starts)-1,0)
    return dict(change=diff,G=peak[0],peak_indices=peak[1:],step_pairs=len(starts),
        translated_triangles=triangles,all_triangles=2*(z.m-1)*(z.n-1),
        exact_one_step_segment=int(z.d[-1]-z.d[0]==1),vertices=z.n*z.m,
        delay_edges=z.m*(z.n-1),time_edges=z.n*(z.m-1),all_width_pairs=z.m*z.n*(z.n-1)//2,
        solution_sha256=fingerprint(x))
