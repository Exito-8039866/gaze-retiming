"""Portable, offline CLI. Use a fresh output directory for each invocation."""
import os,sys
if not __debug__:raise RuntimeError('Assertion checks must stay enabled')
for var in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[var]='1'
import argparse, time, csv, traceback, json, multiprocessing as mp
from pathlib import Path
from reader import rebuild,reconstruct
from sensitivity import Problem,component,window
from rational import dump,save,digest,ser,F,EPS
from ramps import run as ramps

def write_rows(name,rows):
    if rows:
        save(name+'.csv',rows,list(dict.fromkeys(k for r in rows for k in r)))
    else:
        with open(name+'.csv','x') as f:f.write('')
def evaluate(item):
    try:
        seq,meta,g,h=item
        m,cc,cache,cells,segs,columns=reconstruct(item)
        cs=[component(Problem(g,h,s),cache,m,j) for j,s in enumerate(cc)]
        wins=window(m,cs)
        return dict(key=m['key'],cells=cells,segments=segs,columns=columns,drift=wins,
            components=[r for c in cs for r in c[0]],bounds=[p for c in cs for p in c[1]])
    except Exception as ex:
        return dict(key=item[1]['key'],failure=type(ex).__name__,
            location=[(Path(t.filename).name,t.lineno,t.name) for t in traceback.extract_tb(ex.__traceback__)])
def public(args):
    trials,wins,fixed,selected,samples=rebuild(args.data)
    for name,rows in [('trials',trials),('screen',wins),('fixed',fixed),('selection',selected)]:
        write_rows(name,rows)
    print('Screened',len(wins),'eligible',len(fixed),'selected',len(selected),flush=True)
    items=[(seq,m,*samples[m['key']]) for seq,m in enumerate(selected) if args.key is None or m['key']==args.key]
    if not items:raise ValueError('Key missing from fixed selection')
    if args.emit_example:
        _,m,g,h=items[0]
        Path('example.txt').write_text(' '.join(repr(float(v)) for v in g+h)+'\n')
    gathered={name:[] for name in ('cells','segments','columns','drift','components','bounds')}
    failed=[]
    with mp.get_context('spawn').Pool(args.jobs) as pool:
        for i,r in enumerate(pool.imap(evaluate,items,chunksize=1),1):
            if 'failure' in r:failed.append(r)
            else:
                for name in gathered:gathered[name].extend(r[name])
            if i==1 or i%100==0 or i==len(items):print(i,'of',len(items),'failures',len(failed),flush=True)
    with open('bounds.jsonl','x') as f:
        for p in gathered.pop('bounds'):f.write(ser(p)+'\n')
    for name,rows in gathered.items():write_rows(name,rows)
    dump('failures.json',failed)
    diag=dict(requested=len(items),completed=len(items)-len(failed),failed=len(failed),
              missing_certificates=sum(1-r['exact_all'] for r in gathered['components']),
              numerical_issues=sum(1-r['numeric_ok'] for r in gathered['components']))
    dump('status.json',diag);print('Coverage',diag,flush=True)
    if failed or diag['missing_certificates'] or diag['numerical_issues']:raise SystemExit(3)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('mode',choices=('ramps','public'))
    p.add_argument('--data',type=Path)
    p.add_argument('--out',required=True,type=Path)
    p.add_argument('--key',help='One selected key for the exact part only')
    p.add_argument('--jobs',type=int,default=1)
    p.add_argument('--emit-example',action='store_true',help='Write one sensitive local input for the optional C++ example')
    args=p.parse_args()
    if args.jobs<1 or (args.mode=='public' and args.data is None):p.error('Set a valid worker count and data directory')
    if args.data:args.data=args.data.resolve(strict=True)
    if args.mode=='ramps' and (args.data or args.key or args.emit_example):p.error('Unexpected public option')
    args.out.mkdir(parents=True,exist_ok=False)
    os.chdir(args.out);start=time.monotonic()
    if args.mode=='ramps':ramps()
    else:public(args)
    print('Elapsed seconds',time.monotonic()-start)
if __name__=='__main__':main()
