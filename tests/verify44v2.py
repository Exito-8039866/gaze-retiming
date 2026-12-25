"""Compare exported values, physical constraints and serialization against exact expectations."""
from ref44 import *
TINY=F(1,2*10**12)
WH='time_ms,target_deg,world_deg,error_deg,pin'.split(',')
FH='time_ms,head_deg,target_deg,eye_deg,world_deg,error_deg,pin'.split(',')
EXPORTS=('world','first','middle','last')
INDICATORS=['pin_deg','cap_deg','angle_deg','speed_deg_s']
def table(p):
    with p.open(encoding='utf8',newline='') as f:return list(csv.DictReader(f))
def clean(x):return None if x=='infinity' else F(x)
def require(ok,detail):
    if not ok:raise ValueError(detail)
def pv(z):return [tuple(F(x) for x in r) for r in z]
def curves(a,d,sh,model,world=False):
    """Maximum constraint residuals using exact fractions of the columns as read."""
    t,bands,edges=model
    ex={k:ZERO for k in ('sum_deg','error_column_deg','head_deg','target_deg','pin_deg','cap_deg','angle_deg','speed_deg_s','peak_deg','local_cap_deg','local_pin_deg')}
    def put(n,b):ex[n]=max(ex[n],b)
    if world:
        require([r[0] for r in a]==t,'world times')
        for (u,g,w,e,pin),(lo,hi,target,p) in zip(a,bands,strict=True):
            require(pin==p,'world pin mask')
            put('angle_deg',max(lo-w,w-hi));put('target_deg',abs(g-target))
            put('peak_deg',abs(w-target));put('cap_deg',abs(w-target)-sh.B)
            put('error_column_deg',abs(e-w+g));put('pin_deg',p*abs(w-target))
        for (r,s),(l,h) in zip(pairwise(a),edges,strict=True):
            dx=s[2]-r[2];dt=s[0]-r[0]
            put('speed_deg_s',1000*max(l-dx,dx-h)/dt)
    else:
        require([r[0] for r in a]==sorted(set(t)|sh.shifted(d)),'full times')
        for u,h,g,y,w,e,pin in a:
            require(pin==int(u in sh.pins),'full pin mask')
            put('sum_deg',abs(w-h-y));put('head_deg',abs(sh.H(u-d)-h));put('target_deg',abs(g-sh.G(u)))
            put('error_column_deg',abs(e-w+g));put('angle_deg',abs(y)-sh.A)
            put('peak_deg',abs(w-sh.G(u)));put('cap_deg',abs(w-sh.G(u))-sh.B)
            put('pin_deg',pin*abs(w-sh.G(u)))
            put('local_cap_deg',abs(h+y-sh.G(u))-sh.B);put('local_pin_deg',pin*abs(h+y-sh.G(u)))
        for r,s in pairwise(a):
            put('speed_deg_s',1000*abs(r[3]-s[3])/(s[0]-r[0])-sh.V)
    return ex
def check_export(sh,stamp,ref,raw,exact,name,model,peak):
    world=name=='world';header=WH if world else FH
    c=csv.reader(io.StringIO(raw))
    require(next(c)==header,'header')
    data=list(c)
    require(len(data)==len(exact)==len(ref),'row count')
    require(all(len(r)==len(header) for r in data),'field count')
    require(all(len(x.split('.')[-1])<=12 for r in data for x in r if '.' in x),'precision')
    printed=pv(data)
    for q,r,x in zip(printed,exact,ref,strict=True):
        require(q[0]==r[0]==x[0] and q[-1]==r[-1]==x[-1],'time or pin mismatch')
    same=int(exact==ref)
    require(same,'curve differs from independent extrema midpoint')
    err=curves(exact,stamp,sh,model,world)
    require(err['peak_deg']==peak,'peak not tight')
    require(all(v==0 for k,v in err.items() if k!='peak_deg'),'exact residual')
    check=curves(printed,stamp,sh,model,world)
    # Independent round-to-nearest test at every scalar, including negative ties.
    colmax=Counter()
    for q,r in zip(printed,exact,strict=True):
        for field,a,b in zip(header,q,r,strict=True):
            delta=abs(a-b)
            require(delta<=TINY and (delta<TINY or abs(a)>abs(b)),'wrong rounding for '+field)
            colmax[field]=max(colmax[field],delta)
    drift=max(colmax.values())
    # Additional range and speed checks if the importer reconstructs the eye as rounded world minus rounded head.
    alt_eye=alt_vel=ZERO
    if not world:
        for row in printed:alt_eye=max(alt_eye,abs(row[4]-row[1])-sh.A)
        for u,v in pairwise(printed):
            alt_vel=max(alt_vel,abs(v[4]-v[1]-u[4]+u[1])*1000/(v[0]-u[0])-sh.V)
    check.update(derived_eye_deg=alt_eye,derived_speed_deg_s=alt_vel)
    direct=any(check[n]>0 for n in INDICATORS)
    composed=any(check[n]>0 for n in ['local_pin_deg','local_cap_deg','derived_eye_deg','derived_speed_deg_s'])
    count=len(exact);added=0 if world else count-len(model[0])
    result=dict(rows=count,new_shifted_keys=added,exact_curve_agreement=same,exact_excess=0,
        round_max=drift,round_max_deg=show(drift),field_checks=count*len(header),
        numeric_recheck=int(direct or composed),direct_excess=int(direct),reconstructed_excess=int(composed),
        consistency_recheck=int(check['sum_deg']!=0 or check['error_column_deg']!=0))
    for k,v in check.items():
        result[k]=v;result[k+'_decimal']=show(v)
    for k,v in colmax.items():result['round_'+k]=v
    return result
def run(cases,refroot,obs,out):
    out.mkdir()
    official={r['id']:r for r in table(refroot/'settings.csv')}
    by={r['id']:r for r in obs}
    assert set(official)==set(by)=={r['id'] for r in cases} and len(official)==len(by)==len(cases)==len(obs)
    ex=defaultdict(list);cuts=defaultdict(list)
    for r in table(refroot/'expected.csv'):
        ex[r['id'],r['export']].append(tuple(F(r[n]) for n in (WH if r['export']=='world' else FH)))
    for r in table(refroot/'crossings.csv'):cuts[r['id']].append((F(r['delay']),clean(r['minimum'])))
    settings=[];fail=[];exports=[];doors=[];measured=[];traces=[];denoms=[];roundset=set();unique_queries=set()
    for test in cases:
        id=test['id'];sh=Shot(test);v=by[id];p=official[id]
        R=clean(p['R_exact']);D=clean(p['D_exact']);needed=p['decision'] in ('share','track')
        base=dict(id=id,source=test['source'],trajectory=test['trajectory'])
        short=dict(id=id,source=test['source'])
        def failure(phase,why):
            fail.append(dict(**short,phase=phase,detail=str(why)))
        start=len(fail)
        summary=dict(**base,**test['cfg'],R_reference=p['R_exact'],D_reference=p['D_exact'],decision_reference=p['decision'],
          R_JS=fmt(opt(v.get('R'))),D_JS=fmt(opt(v.get('D'))),decision_JS=v.get('decision','error'),hidden_pin=p['hidden'],
          R_equal_budget=int(sh.B==R),D_equal_budget=int(sh.B==D),infinite_shared=int(D==None),infinite_fixed=int(R==None),
          shared_allowed=int(needed),crossing_count=len(cuts[id]))
        if v.get('exception'):
            failure('execution',v['exception'])
            settings.append(dict(**summary,pass_check=0))
            continue
        try:
            require(R==opt(v['R']) and D==opt(v['D']),'threshold mismatch')
            require(v['decision']==p['decision'],'decision mismatch')
            require([(F(x),opt(y)) for x,y in v['samples']]==cuts[id],'critical delays or values')
            if R==None:require((F(v['hard']),None) in cuts[id],'wrong witness delay')
            for (x,y),(d,m) in zip(cuts[id],v['samples'],strict=True):
                traces.append(dict(id=id,delay=x,reference=fmt(y),actual=fmt(opt(m)),exact=1))
            if D!=None:
                require(len(v['exact_world'])==len(sh.geometry()[0]),'shared grid')
                residual=curves(pv(v['exact_world']),None,sh,sh.geometry(),True)
                # A finite internal optimum is computed even when D exceeds the requested cap.
                # Its exact residual against B must then be D-B. No such curve may be exported.
                require(residual['peak_deg']==D and residual['cap_deg']==max(ZERO,D-sh.B),'wrong optimum or budget excess')
                require(all(not x for k,x in residual.items() if k not in ('peak_deg','cap_deg')),'internal shared constraints')
                require(needed==(D<=sh.B),'shared budget gate')
            else:require(not v['exact_world'],'world curve with infinite threshold')
        except Exception as err:failure('solve',err)
        require(len(v['full'])==3,'number of delay requests')
        for label,stamp,record in zip(EXPORTS,[None,sh.a,(sh.a+sh.b)/2,sh.b],[v['world'],*v['full']],strict=True):
            row=dict(**short,export=label,delay_ms=stamp)
            doors.append(dict(**row,required=int(needed),exported=int(record['ok']),blocked_reason=record.get('reason','')))
            try:
                if label!='world':require(F(record['d'])==stamp,'requested delay')
                require(bool(record['ok'])==needed,'export gate')
                if not needed:
                    require('text' not in record and bool(record.get('reason')),'missing rejection')
                    continue
                unique_queries.add((id,stamp))
                exact=pv(v['exact_world'] if label=='world' else record['exact'])
                raw=record['text']
                result=check_export(sh,stamp,ex[id,label],raw,exact,label,sh.geometry(),D)
                exports.append(dict(**row,**result,sha256=hashlib.sha256(raw.encode()).hexdigest()))
                if result['numeric_recheck']:roundset.add(id)
            except Exception as err:failure(label,err)
        settings.append(dict(**summary,pass_check=int(len(fail)==start)))
    for group in ['all','builtin','fixed','generated']:
        a=[x for x in settings if group=='all' or group==x['source']]
        ee=[x for x in exports if group=='all' or group==x['source']]
        b=Counter(x['decision_reference'] for x in a)
        denoms.append(dict(source=group,settings=len(a),trajectories=len({r['trajectory'] for r in a}),
            **{key:b[key] for key in ('pin','cap','adapt','share','track')},shareable=b['share']+b['track'],
            rejected=b['pin']+b['cap']+b['adapt'],passing_checks=sum(x['pass_check'] for x in a),
            R_on_budget=sum(x['R_equal_budget'] for x in a),D_on_budget=sum(x['D_equal_budget'] for x in a),
            exported=len(ee),round_recheck=sum(x['numeric_recheck'] for x in ee)))
    write(out/'settings.csv',settings);write(out/'groups.csv',denoms);write(out/'gates.csv',doors)
    write(out/'samples.csv',traces);write(out/'failures.csv',fail,['id','source','phase','detail'])
    write(out/'exports.csv',exports)
    write(out/'rounding_flags.csv',[v for v in exports if v['numeric_recheck']],list(dict.fromkeys(n for r in exports for n in r)))
    keys=['round_max','head_deg','target_deg','pin_deg','cap_deg','angle_deg','speed_deg_s','sum_deg','error_column_deg',
          'local_cap_deg','local_pin_deg','derived_eye_deg','derived_speed_deg_s']
    for group in ['all','world','full']:
        a=[r for r in exports if group=='all' or (group=='world')==(r['export']=='world')]
        for key in keys:
            if not a:continue
            x=max(a,key=lambda r:r[key])
            measured.append(dict(group=group,metric=key,exports=len(a),nonzero=sum(r[key]>0 for r in a),
                settings_nonzero=len({r['id'] for r in a if r[key]>0}),max_exact=x[key],max_decimal=show(x[key]),
                example=x['id'] if x[key] else '',request=x['export'] if x[key] else ''))
    write(out/'residuals.csv',measured)
    report=dict(**denoms[0],errors=len(fail),critical_delay_values=len(traces),gates=len(doors),
        blocked=sum(1-r['exported'] for r in doors),full_requests=sum(r['export']!='world' for r in exports),
        world_requests=sum(r['export']=='world' for r in exports),unique_setting_export_pairs=len(unique_queries),
        exported_rows=sum(r['rows'] for r in exports),fields_checked=sum(r['field_checks'] for r in exports),
        extra_head_rows=sum(r['new_shifted_keys'] for r in exports),files_with_added_keys=sum(r['new_shifted_keys']>0 for r in exports),
        rounding_recheck_settings=sorted(roundset),direct_excess_files=sum(r['direct_excess'] for r in exports),
        reconstructed_excess_files=sum(r['reconstructed_excess'] for r in exports),sum_or_error_column_files=sum(r['consistency_recheck'] for r in exports),
        finite_r=sum(not r['infinite_fixed'] for r in settings),finite_d=sum(not r['infinite_shared'] for r in settings))
    save(out/'summary.json',report)
    return report
if __name__=='__main__':
    result=run(read('cases.json')['cases'],Path('reference'),read('observed.json'),Path('verified'))
    print(json.dumps(result,sort_keys=True))
    if result['errors']:raise SystemExit(2)
