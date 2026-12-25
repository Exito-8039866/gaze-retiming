"""Stage A. No theoretical sensitivity formulas imported."""
from events import *
def inputs(name):
    cfg=json.load(open(Path(__file__).with_name('artificial.json')))
    assert (A,V,B)==tuple(F(cfg[k]) for k in ['A','V','budget'])
    c=cfg[name];T=c['T'];d0,d1=map(F,cfg['delay']);head=cfg['head']
    h=[F(head['height'])*min(O,max(Z,F(t-head['start'],head['end']-head['start']))) for t in range(T+1)]
    g=[]
    for t in range(T+1):
        (a,x),(b,y)=next((u,v) for u,v in itertools.pairwise(c['g']) if u[0]<=t<=v[0])
        g.append(aff(F(x),F(y),F(t-a,b-a)))
    return g,h,d0,d1,[F(t) for t in c['delta']],F(c['add_for']),F(cfg['extra_t'])
def solve_case(name):
    g,h,a,b,deltas,add_when,key=inputs(name)
    R,proof=constant_R(g,h,a,b)
    dump('a_'+name+'_R.json',proof)
    if not proof['common_lower']:raise ArithmeticError('R is not certified constant')
    print(name,'verified R',R,'constant lower',proof['common_lower'],flush=True)
    for j,d in enumerate((a,(a+b)/2,b)):
        lp=pointLP(g,h,d);v=lp.solve(store_raw=True)
        dump(f'a_{name}_point{j}.json',dict(g=g,h=h,d=d,rows=lp.rows,answer=v))
        assert v['lb']==v['ub']==R
    z=Problem(g,h,[(a,b,R,R)])
    triangles=z.verify_mesh()
    assert z.ds==z.E
    cases=[];controls=[];faces=[];partials=[]
    for j,delta in enumerate(deltas):
        tag=name+str(j)
        graph=surface(z,delta,True)
        m=gridLP(z,delta);mlp=m.solve(store_raw=True)
        check=verify_surface(z,delta,graph['primal'],graph['cost'],True)
        assert m.feasible(graph['primal']+[graph['cost']])
        assert mlp['lb']==graph['cost']==mlp['ub']==check['peak']
        assert len(check['triangles'])==triangles
        row=dict(name=name,T=z.T,delta=delta,R=R,M=graph['cost'],M_LP=mlp['ub'],M_lower=mlp['lb'],
            t_nodes=len(z.ts),d_nodes=len(z.ds),triangles=triangles,grid_vertices=len(z.ts)*len(z.ds),M_speed=check['speed'],M_world=check['world'])
        dump('a_'+tag+'_M.json',dict(axes=[z.ts,z.ds],grid=graph,LP=mlp,rows=m.rows,actual=check))
        controls.extend(dict(name=name,delta=delta,method='M',**r) for r in check['vertices'])
        faces.extend(dict(name=name,delta=delta,**r) for r in check['triangles'])
        for mode,extra in [('E',()),('added',(key,))]:
            if extra and delta!=add_when:
                row.update({mode+p:None for p in ('','_lb','_nodes','_collapsed','_speed','_world')});continue
            e=Events(z,z.E,extra);p=e.program(delta)
            opt=p.solve(lambda v:e.project(v,delta),True)
            val=e.verify(opt['primal'][:-1],delta,True)
            dump('a_'+tag+'_'+mode+'.json',dict(vars=[(j,d,t) for (d,t),j in e.idx.items()],links=e.links,rows=p.rows,answer=opt,actual=val))
            assert opt['lb']==opt['ub']==val['peak'] and graph['cost']<=opt['ub']
            controls.extend(dict(name=name,delta=delta,method=mode,**r) for r in val['vertices'])
            partials.extend(dict(name=name,delta=delta,method=mode,**r) for r in val['derivatives'])
            row.update({mode:opt['ub'],mode+'_lb':opt['lb'],mode+'_nodes':len(e.idx),mode+'_collapsed':e.collapsed,
                        mode+'_speed':val['speed'],mode+'_world':val['world']})
        print(name,'delta',delta,'M',row['M'],'E',row['E'],'added',row['added'],flush=True);cases.append(row)
    return cases,controls,faces,partials
def run():
    data=[solve_case(name) for name in ('short','extended')]
    for i,fn in enumerate(['a_cases','a_controls','a_triangles','a_derivatives']):
        save(fn+'.csv',[r for case in data for r in case[i]])
