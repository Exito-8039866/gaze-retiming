"""Compute all hard and budget segments and one consistent event assignment."""
from columns import *
from reference_pairs import direct,match
def interval(z,k,pre):
    return {pre+'_type':kind(z),pre+'_a':z[0]+k if z else '',pre+'_b':z[1]+k if z else '',
        pre+'_unit':int(z==(Z,O)),pre+'_short':int(bool(z and z!=(Z,O)))}
def make(raw,k):
    D,g,h,v=raw;nodes=events(raw,k)
    cond=hard_limits(D,v,nodes);hard,why=region(cond)
    pieces,tests,depth=build(hard,D,lambda x:oracle(D,v,nodes,x))
    assert span(pieces)==hard
    legal=clip(pieces,D)
    return dict(k=k,nodes=nodes,hard=hard,why=why,limits=cond,pieces=pieces,tests=tests,depth=depth,legal=legal)
def construct(run,z):
    D,g,h,v=run
    frames={};table={};base=set();owners=defaultdict(list)
    for c in z:
        k=c['k'];fr={};arcs=c['legal']
        if arcs:
            base.update(k+x for x in span(arcs))
        for u in knots(arcs):
            r=getR(arcs,u,D)
            block=frame(c['nodes'],D,v,u,r);d=k+u;fr[u]=block
            if d in frames:
                twin=frames[d]
                assert (twin['s'],twin['y'],twin['nodes'],twin['R'])==(block['s'],block['y'],block['nodes'],block['R'])
            else:
                frames[d]=block
                table[d]=path(block)
            owners[d].append(k)
        c['frames']=fr
    return frames,table,base,owners
def certified(c,table):
    k=c['k'];fr=c['frames'];arcs=c['legal']
    count=0
    for a,b,L in arcs:
        for u in {a,b}:support(fr[u],L)
        assert a<=b and all(len(fr[u]['mapping'])==len(c['nodes']) for u in (a,b))
        for j,(tag,lock,i,h,p,q) in enumerate(c['nodes']):
            for u in (a,b):
                blk=fr[u];t,f,_=blk['nodes'][blk['mapping'][j]]
                assert t==i*u.denominator+h*u.numerator and f==p*u.denominator+q*u.numerator
            count+=1
    return count

def construct_window(meta,g,h):
    key=meta['key'];raw=setup(g,h);D,_,_,v=raw
    z=[make(raw,k) for k in range(4)]
    frames,table,base,owners=construct(raw,z)
    origins=dict(split=meta['split'],person=meta['person'],key=key)
    cells0=[];segments=[];columns=[];ind=[]
    for c in z:
        k=c['k'];ident=dict(**origins,k=k);arcs=c['legal'];pieces=c['pieces'];fr=c['frames'];hard=c['hard'];bd=span(arcs)
        hh,bb,q1,q2,count=direct(g,h,k)
        assert hh==hard and bb==bd and match(pieces,q1,D) and match(arcs,q2,D)
        good=True
        mp=certified(c,table)
        row=dict(**ident,labels=len(c['nodes']),**interval(hard,k,'hard'),**interval(bd,k,'budget'),
          hard_pieces=len(pieces),hard_bends=max(0,len(pieces)-1),budget_pieces=len(arcs),budget_bends=max(0,len(arcs)-1),
          oracle=len(c['tests']),depth=c['depth'],active_left=c['why'].get('left',''),active_right=c['why'].get('right',''),
          hard_conflict=c['why'].get('empty',''),checked=mp,crosscheck=int(good),certified=int(bool(arcs)),exact_defect=0)
        cells0.append(row)
        for group,lines in [('hard',pieces),('budget',arcs)]:
            for j,(a,b,(p,m,w)) in enumerate(lines):
                segments.append(dict(**ident,domain=group,n=j,start=k+a,end=k+b,u0=a,u1=b,R0=(p+m*a)/D,R1=(p+m*b)/D,
                    slope=F(m,D),intercept_u=F(p,D),intercept_d=F(p-k*m,D),witness=w,
                    path_a=digest(table[k+a]) if group=='budget' else '',path_b=digest(table[k+b]) if group=='budget' else ''))
    for d,fr in sorted(frames.items()):
        z0=table[d]
        checks=validate(fr,z0)
        columns.append(dict(**origins,d=d,time_ms=40*d,R=fr['r'],owners=','.join(map(str,owners[d])),shared=int(len(owners[d])>1),
            base=int(d in base),denominator=fr['s'],angles_sha256=digest(z0),**checks))
    cache={d:dict(d=d,scale=fr['s'],R=fr['r'],y=table[d]) for d,fr in frames.items()}
    return cells0,segments,columns,cache
