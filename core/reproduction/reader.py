"""Obtain all trials from a user-provided public directory and rebuild the fixed sample."""
from pathlib import Path
import hashlib, csv, itertools, json, math
from fractions import Fraction as F
import projection as pr
from construct import construct_window

def read_csv(path):
    with open(path,encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))

def verify_inputs(folder):
    manifest=read_csv(Path(__file__).with_name('public_files.csv'))
    files={}
    for row in manifest:
        name=row['name'];code=row['id']
        assert Path(name).name==name and code.isdecimal() and name not in files
        paths=[folder/k for k in (name,code,code+Path(name).suffix) if (folder/k).is_file()]
        if len(paths)!=1:raise ValueError('Provide exactly one public file for '+name)
        p=paths[0]
        if p.stat().st_size!=int(row['size']) or pr.sha(p)!=row['sha256']:
            raise ValueError('Public input mismatch: '+name)
        files[name]=dict(**row,local=p)
    return files

def rebuild(folder):
    files=verify_inputs(folder)
    trials=[];windows=[];fixed=[];selected=[];samples={}
    for n in range(1,26):
        split='dev' if n<=5 else 'holdout'
        p='D%02d'%n if n<=5 else 'H%02d'%(n-5)
        for t in range(3):
            meta,wins,raw=pr.trial(files[f'User{n}_RapidVisualSearch_{t}.csv'],p,t)
            trials.append(dict(split=split,**meta))
            windows.extend(dict(split=split,**w) for w in wins)
            rank=0
            for w in wins:
                if not w['source_ok']:continue
                key=w['key'];h,e,g=raw[key];rank+=1
                r=pr.compare(key,p,h,e,g,2,True)[0]
                fixed.append(dict(split=split,**r,repair2=int(r['A_fail'] and r['B2'])))
                if rank<=10:
                    selected.append(dict(split=split,person=p,trial=t,window=w['window'],key=key,rank=rank))
                    assert key not in samples
                    samples[key]=([F.from_float(float(x)) for x in g],[F.from_float(float(x)) for x in h])
    return trials,windows,fixed,selected,samples

def reconstruct(item):
    seq,meta,g,h=item
    cells,segs,columns,cache=construct_window(meta,g,h)
    pieces=[];cc=[]
    for r in segs:
        if r['domain']!='budget':continue
        a,b,l,u=(r[k] for k in ('start','end','R0','R1'))
        assert a<b
        if not cc or cc[-1][-1][1]<a:cc.append([])
        if cc[-1]:assert cc[-1][-1][1]==a and cc[-1][-1][3]==l
        cc[-1].append((a,b,l,u));pieces.append((a,b,l,u))
    assert pieces and {p[i] for p in pieces for i in (0,1)}==set(cache)
    mx=max(max(l,u) for a,b,l,u in pieces)
    m=dict(seq=seq,split=meta['split'],person=meta['person'],key=meta['key'],components=len(cc),
           positive_cells=sum(r['budget_type']=='segment' for r in cells),
           empty_cells=sum(r['budget_type']=='empty' for r in cells),
           segments=len(pieces),columns=len(cache),max_R=mx,positive=int(mx>0))
    return m,cc,cache,cells,segs,columns
