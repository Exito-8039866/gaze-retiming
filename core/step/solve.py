"""Exact optima. Previous step measures are intentionally not mounted."""
from concurrent.futures import ProcessPoolExecutor
import multiprocessing as mp
import os
from pathlib import Path
from records import write,dump,private_write,serial,seal,sha,fingerprint
from model import load,issue,fetch,evaluate
from graph import model,flow
def work(job):
    root,subset=job
    key=subset[0]['key']
    try:
        grids,e0=fetch(job)
        values,witness=flow([model(z) for z in grids],e0)
        g0,gi,e1=values
        proofs=[];rows=[];saved=[]
        for z,r,solutions in zip(grids,subset,witness,strict=True):
            record=dict(key=key,component=z.part,index=r['index'],seq=z.seq,person=r['person'],split=r['split'],
                    start=z.d[0],end=z.d[-1],applicable=int(z.d[-1]-z.d[0]>=1),e0=e0,eta_part=r['eta_part'],
                    cap_infinite=gi)
            evidence=dict(key=key,component=z.part,stages={})
            store={}
            for tag,(proof,x) in zip(('G0','Ginf','e1'),solutions,strict=True):
                details=evaluate(z,z.surface(x[:z.nv]))
                assert details['change']==proof['achieved_change'] and details['G']==proof['achieved_step']
                if tag=='G0':assert details['change']<=e0
                if tag=='e1':assert details['G'] is None or details['G']<=gi
                record[tag]=details['G'] if tag!='e1' else details['change']
                evidence['stages'][tag]=dict(**proof,verified=details)
                store[tag]=x
            record['proof_sha256']=fingerprint(evidence)
            rows.append(record);proofs.append(evidence);saved.append(store)
        assert [max((r[k] for r in rows if r[k] is not None),default=None) for k in ['G0','Ginf','e1']]==list(values)
        digest=private_write(root/'witnesses'/(key+'.json.gz'),saved)
        summary=dict(key=key,seq=grids[0].seq,person=subset[0]['person'],split=subset[0]['split'],parts=len(rows),
            applicable=sum(x['applicable'] for x in rows),e0=e0,G0=g0,Ginf=gi,e1=e1,sha256=digest)
        return summary,rows,proofs,[]
    except Exception as exc:
        return None,[],[],[issue(exc,'graph',key=key)]
def main(root):
    jobs=load(root);out=root/'exact';private=root/'witnesses'
    out.mkdir();private.mkdir(mode=0o700)
    workers=min(6,len(os.sched_getaffinity(0)))
    windows=[];parts=[];errors=[]
    with ProcessPoolExecutor(max_workers=workers,mp_context=mp.get_context('fork')) as pool, \
         (out/'certificates.jsonl').open('x') as fp:
        for w,rows,proofs,bad in pool.map(work,jobs):
            if w:windows.append(w)
            parts.extend(rows);errors.extend(bad)
            for p in proofs:fp.write(serial(p)+'\n')
            print('Exact',len(windows),'resolved',len(errors),'unresolved',flush=True)
    dump(out/'issues.json',errors)
    if not windows:raise RuntimeError('all exact cases unresolved')
    write(out/'windows.csv',windows);write(out/'components.csv',parts)
    seal(private)
    dump(out/'checks.json',dict(windows=len(windows),components=len(parts),workers=workers,unresolved=len(errors),
        private_digest=sha(private/'FILES.sha256')))
    seal(out)
    print('Exact checks sealed',sha(out/'FILES.sha256'))
if __name__=='__main__':main(Path('../work'))
