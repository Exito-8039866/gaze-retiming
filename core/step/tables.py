"""Only this stage reads the old G(P) and G(Q) measurements."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from statistics import median
from pathlib import Path
from records import verify,read,write,dump,seal,sha,TOL
from pick import C,W

def describe(rows):
    ans=dict(count=len(rows),persons=len({x['person'] for x in rows}))
    for col in ('GP_minus_G0','G0_minus_Ginf','e1_minus_e0','increment_lower_bound','slack'):
        values=[x[col] for x in rows]
        if values:ans[col]=dict(min=min(values),median=median(values),max=max(values))
    return ans

def main(root):
    out=root/'tables';out.mkdir()
    for x in ['exact','linear','checked','list']:verify(root/x)
    ref=Path('../reference')
    assert sha(ref/'windows.csv')==W and sha(ref/'components.csv')==C
    items=read(root/'list/selected.csv')
    selected=sorted({r['key'] for r in items})
    old={(r['key'],r['method']):r for r in read(ref/'windows.csv') if r['key'] in selected and r['method'] in ('Q','P')}
    prior={(r['key'],r['component'],r['method']):r for r in read(ref/'components.csv') if r['key'] in selected and r['method'] in ('Q','P')}
    assert len(old)==24 and len(prior)==26
    ties={k for k in selected if old[(k,'P')]['G'] and F(old[(k,'P')]['G'])==F(old[(k,'Q')]['G'])}
    assert len(ties)==4
    windows={r['key']:r for r in read(root/'exact/windows.csv')}
    status={r['key']:r for r in read(root/'checked/windows.csv')}
    rows=[];by_part=[];pending=[];counts={};different=[]
    for r in read(root/'exact/components.csv'):
        a,b=[prior[(r['key'],r['component'],m)] for m in ('Q','P')]
        assert F(b['change'])==F(r['eta_part'])
        if r['applicable']=='1':
            assert a['G'] and b['G'] and F(r['Ginf'])<=F(r['G0'])<=F(b['G'])
        else:assert not r['G0'] and not r['Ginf']
        by_part.append(dict(**r,GQ=a['G'],GP=b['G'],checked=int(r['key'] in status and status[r['key']]['lp_ok']=='1')))
    for k in selected:
        if k not in status or status[k]['lp_ok']!='1' or status[k]['exact_ok']!='1':
            pending.append(dict(key=k,reason='unresolved'));continue
        r=windows[k];a,b=old[(k,'Q')],old[(k,'P')]
        if not r['Ginf']:
            pending.append(dict(key=k,reason='no_step_pair'));continue
        gq,gp,e0,g0,gi,e1=map(F,(a['G'],b['G'],r['e0'],r['G0'],r['Ginf'],r['e1']))
        assert e0==F(b['eta'])==F(b['change'])>0
        assert gi<=g0<=gp<=gq and e0<=e1 and (e0==e1)==(g0==gi)
        assert 2*(e1-e0)>=g0-gi
        base=dict(key=k,seq=r['seq'],person=r['person'],split=r['split'],parts=r['parts'],applicable=r['applicable'],
             initial_tie=int(k in ties),GQ=gq,GP=gp,e0=e0,G0=g0,Ginf=gi,e1=e1,
             GP_minus_G0=gp-g0,G0_minus_Ginf=g0-gi,e1_minus_e0=e1-e0,increment_lower_bound=(g0-gi)/2,slack=e1-e0-(g0-gi)/2)
        comparisons={}
        for layer,eps in [('strict',F(0)),('1e-7',TOL)]:
            category='not_in_original_four'
            if k in ties:
                category='A' if gq-gi<=eps else 'B' if gq-g0<=eps else 'C'
            values=dict(category=category,GP_above_G0=int(gp-g0>eps),G0_above_Ginf=int(g0-gi>eps),
                e1_above_e0=int(e1-e0>eps),bound_tight=int(e1-e0-(g0-gi)/2<=eps))
            rows.append(dict(**base,layer=layer,**values))
            comparisons[layer]=values
        for key,value in comparisons['strict'].items():
            if value!=comparisons['1e-7'][key]:
                different.append(dict(key=k,test=key,exact=value,relaxed=comparisons['1e-7'][key]))
    for label in ('strict','1e-7'):
        cases=[x for x in rows if x['layer']==label]
        groups={'all':cases,'tied':[x for x in cases if x['initial_tie']],'other':[x for x in cases if not x['initial_tie']]}
        for s in ('dev','holdout'):
            group=[x for x in cases if x['split']==s]
            if group:groups[s]=group
        for s in sorted({x['split'] for x in cases}):groups[s]=[x for x in cases if x['split']==s]
        counts[label]={}
        for kind,seq in groups.items():
            stats=describe(seq)
            stats.update(classes={letter:[x['key'] for x in seq if x['category']==letter] for letter in ('A','B','C')})
            for k in ('GP_above_G0','G0_above_Ginf','e1_above_e0','bound_tight'):
                stats[k]=sum(x[k] for x in seq)
            counts[label][kind]=stats
    assert len(rows)//2+len(pending)==12
    write(out/'components.csv',by_part)
    write(out/'windows.csv',rows)
    write(out/'differences.csv',different,['key','test','exact','relaxed'])
    write(out/'pending.csv',pending,['key','reason'])
    dump(out/'groups.json',counts)
    dump(out/'summary.json',dict(selected=12,ties=sorted(ties),resolved=len(rows)//2,pending=pending,differences=len(different),
          inputs={x:sha(root/x/'FILES.sha256') for x in ('list','exact','linear','checked')}))
    seal(out)
    print('Sealed comparisons',len(rows)//2,'windows',len(different),'decisions differ',len(pending),'pending')
if __name__=='__main__':main(Path('../work'))
