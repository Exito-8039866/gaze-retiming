"""Physical-time sensitivity, drift certificates and reporting."""
from events import *
def get_K(z,e,cache):
    out=[]
    for d,ts in e.grid.items():
        col=cache[d]
        assert F(col['R'])==z.R(d) and len(ts)==len(col['y'])
        for t,w in zip(ts,col['y']):out.append(F(w)/col['scale']+z.H(t,d))
    return out

def graph_solution(z,delta):
    # One exact solve and a separately assembled world-angle LP.
    sol=surface(z,delta)
    p=gridLP(z,delta);ans,meta=p.raw()
    assert p.feasible(sol['primal']+[sol['cost']])
    evidence=verify_surface(z,delta,sol['primal'],sol['cost'])
    assert evidence['peak']==sol['cost']
    meta['error']=abs(float(sol['cost'])-meta['value'])
    sol.update(LP=meta,numeric_agree=(meta['error']<=float(EPS) and meta['violation']<=float(EPS)),
       numeric_solution=ans.x.tolist(),numeric_multipliers=ans.ineqlin.marginals.tolist(),validation=evidence)
    return sol
def refine(e,ep,x):
    """Restrict any E representation to the finer delay columns. No new playback tags."""
    coordinates={}
    for a,b,labels0 in e.links:
        for d in ep.ds:
            if not a<=d<=b:continue
            p=(d-a)/(b-a)
            for ia,ib,t0,t1,_,tag in labels0:
                t=aff(t0,t1,p);w=aff(x[ia],x[ib],p)
                if (d,t) in coordinates:assert coordinates[d,t]==w
                coordinates[d,t]=w
    assert set(coordinates)==set(ep.idx)
    return [coordinates[v] for v in ep.idx]
def solve_events(e,z,delta,graph,fallback):
    p=e.program(delta);r=p.solve(lambda x:e.project(x,delta),True)
    xx=r['primal'][:-1];test=e.verify(xx,delta)
    assert test['peak']<=r['ub']
    best=(test['peak'],'dual_simplex' if not r['projection'] else 'projected',xx)
    mid={(d,t):graph['primal'][i*len(z.ts)+j] for i,d in enumerate(z.ds) for j,t in enumerate(z.ts)}
    for name,trial in [('grid_nodes',[mid[pair] for pair in e.idx]),('coarser',fallback)]:
        # Restrict grid potentials to the allowed event nodes, then use the event derivative checks anew.
        check=e.verify(trial,delta)
        if check['peak']<best[0]:best=(check['peak'],name,trial)
    high,how,x=best
    assert high>=max(r['lb'],graph['cost'])
    if x!=xx:assert p.feasible(x+[high])
    v=e.verify(x,delta)
    assert v['peak']==high
    r.update(upper=high,lower=max(graph['cost'],r['lb']),selected=how,vector=x,test=v)
    return r
def diag(d):
    if d is None:return dict(lp='',lperr='',objective_gap='',projection=0,repairs=0,stationary='',choice='identity',rows=0,variables=0)
    n=d['numeric']
    return dict(lp=n['value'],lperr=n['violation'],objective_gap=abs(n['value']-float(d['upper'])),
         projection=int(d['projection']),repairs=len(d['repair']),stationary=int(d['dual']['stationary']),
         choice=d['selected'],rows=n['rows'],variables=n['variables'])
def keyed(d,prefix):return {prefix+k:v for k,v in d.items()}
def classify(a,b):
    if a==b==Z:return 'tie','tie'
    assert b>=a>=0
    exact='strict' if a>0 else 'unresolved'
    num='strict' if a>EPS else 'tie' if b<=EPS else 'unresolved'
    return exact,num
def gap(out,name,lo,hi):
    # A subset relation is a valid lower bound zero even if independent intervals overlap.
    a=max(Z,lo);b=hi
    assert b>=a
    q,t=classify(a,b)
    out.update({name+'_lo':a,name+'_hi':b,name+'_exact':q,name+'_test':t})
def add_tests(out,delta):
    m=out['M'];a=out['Ep_lo'];b=out['Ep_hi'];c=out['E_lo'];d=out['E_hi']
    assert Z<=m<=a<=c and a<=b<=d and c<=d
    gap(out,'Ep_M',a-m,b-m);gap(out,'E_M',c-m,d-m);gap(out,'M_positive',m,m)
    if delta==0:
        k=out['K'];L=out['R_slope']
        assert m>=L and k>=d
        gap(out,'K_E',k-d,k-c);gap(out,'M_slope',m-L,m-L)
    return out
def analysis(z,e,ep,xK,meta,delta):
    identical=z.ds==z.E
    if not z.maxR:
        # Identity proof for a whole component. Row values follow from g(t), no LP needed.
        x=[z.G(t) for d,t in e.idx];xx=[z.G(t) for d,t in ep.idx]
        assert xK==x
        assert e.verify(x,delta)['peak']==0
        if not identical:assert ep.verify(xx,delta)['peak']==0
        xmesh=[z.G(t) for d in z.ds for t in z.ts]
        assert verify_surface(z,delta,xmesh,Z)['peak']==Z
        g=dict(cost=Z,cycle=None,proof='X=g',edge_count=2*len(xmesh)+2*((len(z.ts)-1)*len(z.ds)+(len(z.ds)-1)*len(z.ts)),steps=0,
             LP=None,numeric_agree=True)
        r=rp=None;m=lo=hi=pl=pu=Z
    else:
        g=graph_solution(z,delta);m=g['cost']
        r=solve_events(e,z,delta,g,xK)
        if identical:rp=r
        else:rp=solve_events(ep,z,delta,g,refine(e,ep,r['vector']))
        pl,pu=rp['lower'],rp['upper'];lo=max(pl,r['lower']);hi=r['upper']
    gstats=g.get('LP') or {}
    reported=bool(g['numeric_agree']) and all(v is None or (abs(v['numeric']['value']-float(v['upper']))<=float(EPS) and v['numeric']['violation']<=float(EPS)) for v in (r,rp))
    out=dict(**meta,delta=delta,M=m,Ep_lo=pl,Ep_hi=pu,E_lo=lo,E_hi=hi,exact_all=int(lo==hi and pl==pu),
        M_edges=g['edge_count'],cycle_steps=g['steps'],cycle_length=len(g['cycle']['rows']) if g['cycle'] else 0,
        M_independent=gstats.get('value',''),M_independent_gap=gstats.get('error',''),M_violation=gstats.get('violation',''),
        numeric_ok=int(reported),**keyed(diag(r),'E_'),**keyed(diag(rp),'Ep_'))
    if delta!=0:out['K']=''
    add_tests(out,delta)
    proof=dict(key=meta['key'],component=meta['component'],delta=delta,zero=not z.maxR,identical=identical,M=m,
        E=[lo,hi],Ep=[pl,pu],M_cycle=g['cycle'],E_dual=r['dual'] if r else None,
        Ep_dual=rp['dual'] if rp and not identical else None)
    private=dict(delta=delta,M=g,E=r,Ep=rp if not identical else None,identical=identical)
    return out,proof,private
def stats(e):
    return dict(columns=len(e.ds),steps=len(e.ds)-1,nodes=len(e.idx),collapsed=e.collapsed,min_play=e.min_t,
          min_delay=min(b-a for a,b in itertools.pairwise(e.ds)),
          same_labels=sum(len(seq) for a,b,seq in e.links))
def component(z,cache,base,j):
    tris=z.verify_mesh()
    e=Events(z,z.E);ep=Events(z,z.ds) if z.E!=z.ds else e
    K=get_K(z,e,cache);test=e.verify(K,Z)
    k=test['peak']
    info=dict(**base,component=j,start=z.d0,end=z.d1,peak_R=z.maxR,component_Rpos=int(z.maxR>0),
      R_slope=z.bound,K=k,K_peak_error=test['world'],K_speed=test['speed'],phases=len(z.phi),
      playback_steps=len(z.ts)-1,delay_steps=len(z.ds)-1,triangles=tris,vertices=len(z.ds)*len(z.ts),
      dt_min=min(b-a for a,b in itertools.pairwise(z.ts)),dd_min=min(b-a for a,b in itertools.pairwise(z.ds)),
      more_columns=int(z.ds!=z.E),**keyed(stats(e),'E_'),**keyed(stats(ep),'Ep_'))
    assert k>=z.bound and test['world']==z.maxR
    payload=dict(metadata=info,axes=[z.ts,z.ds,z.E],world_K_digest=digest(K),K_worst=test['worst'],outputs=[])
    outs=[];proofs=[]
    for delta in (Z,B):
        r,f,p=analysis(z,e,ep,K,info,delta)
        f.update(axes_hash=digest(payload['axes']),K_hash=payload['world_K_digest'])
        outs.append(r);proofs.append(f);payload['outputs'].append(p)
    assert outs[1]['M']<=outs[0]['M']
    for method in ('E','Ep'):assert outs[1][method+'_lo']<=outs[0][method+'_hi']
    return outs,proofs,payload
def window(base,components):
    output=[]
    for j,delta in enumerate((Z,B)):
        ls=[c[0][j] for c in components]
        identity=dict(**base,delta=delta,more_columns=int(any(r['more_columns'] for r in ls)))
        metrics={n:max(r[n] for r in ls) for n in ('R_slope','M','E_lo','E_hi','Ep_lo','Ep_hi','K')}
        extent={n:sum(r[n] for r in ls) for n in ('vertices','triangles','delay_steps','playback_steps','E_columns','Ep_columns','E_nodes','Ep_nodes')}
        row=dict(**identity,**metrics,**extent,numeric_ok=int(all(r['numeric_ok'] for r in ls)))
        row['exact_all']=int(row['E_lo']==row['E_hi'] and row['Ep_lo']==row['Ep_hi'])
        output.append(add_tests(row,delta))
    return output
