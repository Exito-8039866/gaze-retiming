"""Select only changed keys. The optimization stages receive no previous step angles."""
from pathlib import Path
from fractions import Fraction as F
import shutil
from records import read,write,seal,sha,dump,verify,private_read,fingerprint
from inputs import Grid
W='7ffd501d71e75a3942dc17a86d44ac0a2d5d4942ea1529491a8a1f376429821d'
C='bc82e1351aa1a585f9e8d7a77b28fd34ab1c60948868000b9f7f9174e3383ed3'
V='3de08d5476b292799d437cb98a4a6668fffd7c5ee570618ebdc75582bf933d18'
def freeze():
    root=Path('../work');up=Path('../reference');v=Path('../frozen')
    public=root/'list';private=root/'subset'
    public.mkdir();private.mkdir(mode=0o700)
    assert sha(up/'windows.csv')==W and sha(up/'components.csv')==C and sha(v/'FILES.sha256')==V
    pins={name:h for h,name in [line.split('  ') for line in (v/'FILES.sha256').read_text().splitlines()]}
    windows=[x for x in read(up/'windows.csv') if x['method']=='P' and F(x['change'])>0]
    assert len(windows)==len(set(x['key'] for x in windows))==12
    given={w['key']:w for w in windows}
    parts=[x for x in read(up/'components.csv') if x['method']=='P']
    chosen=[]
    for index,r in enumerate(parts):
        if r['key'] not in given:continue
        w=given[r['key']]
        assert w['eta_ok']==r['eta_ok']=='1'
        assert F(r['eta'])==F(r['change'])<=F(w['eta'])==F(w['change'])
        name='%04d.json.gz'%index
        assert sha(v/name)==pins[name]
        assert sha(v/(name+'.sha256'))==pins[name+'.sha256']
        assert (v/(name+'.sha256')).read_text().strip()==pins[name]
        shutil.copyfile(v/name,private/name)
        assert sha(private/name)==pins[name]
        z=Grid(private_read(private/name))
        assert z.key==r['key'] and z.seq==int(w['seq'])==int(r['seq']) and z.part==int(r['component'])
        assert F(r['S_star'])==z.s and F(r['W_star'])==z.w
        chosen.append(dict(index=index,key=z.key,person=w['person'],split=w['split'],seq=z.seq,
              component=z.part,parts=int(w['components']),start=z.d[0],end=z.d[-1],rows=z.m,cols=z.n,
              eta_part=F(r['eta']),e0=F(w['eta']),S=z.s,W=z.w,sha256=pins[name],
              grid_sha256=fingerprint([z.t,z.d,z.events,z.r])))
    assert len(chosen)==13
    for k,r in given.items():
        subset=[u for u in chosen if u['key']==k]
        assert len(subset)==int(r['components'])
        assert [x['component'] for x in subset]==list(range(len(subset)))
        assert all(l['end']<r['start'] for l,r in zip(subset,subset[1:]))
        assert max(x['eta_part'] for x in subset)==F(r['change'])
    seal(private)
    write(public/'selected.csv',chosen)
    dump(public/'source.json',dict(window_sha256=W,component_sha256=C,private_source_manifest=V,
         subset_digest=sha(private/'FILES.sha256'),windows=len(given),components=len(chosen),
         rule='All components of windows whose nearest solution changes the baseline by a strictly positive amount.'))
    seal(public)
    print('Frozen',len(given),'windows',len(chosen),'components',sha(public/'FILES.sha256'))
if __name__=='__main__':freeze()
