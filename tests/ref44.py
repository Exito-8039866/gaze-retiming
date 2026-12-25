"""Independent rational all-pairs difference constraints for piecewise-linear shots.
All time values in ms. Degrees/ms internally, degrees/s in reports.
"""
from fractions import Fraction as F
from collections import Counter,defaultdict
from itertools import pairwise,product
from bisect import bisect_right
from pathlib import Path
import hashlib,json,io,csv
from decimal import Decimal as Dec,localcontext
ZERO=F(0)
def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def read(p):return json.loads(Path(p).read_text(encoding='utf8'))
def save(p,v):
    with Path(p).open('x',encoding='utf8',newline='') as f:json.dump(v,f,sort_keys=True,default=str,indent=2);f.write('\n')
def write(file,rows,header=None):
    fields=header or list(dict.fromkeys(k for r in rows for k in r))
    with Path(file).open('x',encoding='utf8',newline='') as f:
        out=csv.DictWriter(f,fieldnames=fields,lineterminator='\n')
        out.writeheader();out.writerows(rows)
def show(q):
    if q is None:return 'infinity'
    if not q:return '0'
    with localcontext() as c:
        c.prec=32
        return format(Dec(q.numerator)/Dec(q.denominator),'.17g')
def opt(x):return None if x is None else F(x)
def fmt(x):return 'infinity' if x==None else str(x)
def interp(t,x,u):
    if u<=t[0]:return x[0]
    if u>=t[-1]:return x[-1]
    j=bisect_right(t,u)
    return ((t[j]-u)*x[j-1]+(u-t[j-1])*x[j])/(t[j]-t[j-1])
def classify(r,d,budget):
    if r is None:return 'pin'
    if budget<r:return 'cap'
    if d is None or budget<d:return 'adapt'
    if d>0:return 'share'
    return 'track'
def graph_minimum(boxes,edges):
    # The world value x_i must lie inside both an amplitude box and a target box.
    # Dist[s][i] is an upper bound on x_i - x_s from all travel constraints.
    n=len(boxes);idx=range(n)
    dist=[[None]*n for i in idx]
    for i in idx:dist[i][i]=ZERO
    for i,(l,h) in enumerate(edges):
        if l>h:return None,'incompatible_slopes',None,dict(edge=i,low=l,high=h)
        dist[i][i+1]=h;dist[i+1][i]=-l
    for k in idx:
        for i in idx:
            if dist[i][k]==None:continue
            for j in idx:
                if dist[k][j]==None:continue
                q=dist[i][k]+dist[k][j]
                if dist[i][j] is None or dist[i][j]>q:dist[i][j]=q
    assert all(dist[i][i]==0 for i in idx)
    lo=[];hi=[]
    for i,(x,y,g,pin) in enumerate(boxes):
        tag='pin' if pin else 'target'
        lo.extend([(i,x,0,'angle'),(i,g,1-pin,tag)])
        hi.extend([(i,y,0,'angle'),(i,g,1-pin,tag)])
    cap=ZERO;why={'zero':1}
    for (i,x,c,t),(j,y,d,u) in product(lo,hi):
        gap=x-y-dist[j][i]
        if gap<=0:continue
        w=dict(i=i,j=j,lower=t,upper=u,excess=gap,coeff=c+d)
        if not (c+d):return None,'fixed_pair',None,w
        r=gap/(c+d)
        if r>cap:cap=r;why=w
    # An independent upper witness is the mean of two globally closed feasible envelopes.
    points=[]
    for k in idx:
        low=max(x-c*cap-dist[k][i] for i,x,c,_ in lo)
        high=min(y+c*cap+dist[j][k] for j,y,c,_ in hi)
        assert low<=high
        points.append((low+high)/2)
    for w,(x,y,g,pin) in zip(points,boxes,strict=True):
        assert x<=w<=y and abs(w-g)<=(1-pin)*cap
    for (x,y),(l,h) in zip(pairwise(points),edges,strict=True):assert l<=y-x<=h
    assert max(abs(x-a[2]) for x,a in zip(points,boxes))==cap
    return cap,'finite',points,why
class Shot:
    def __init__(self,test):
        self.test=test
        self.a,self.b,self.A,self.V,self.B=[F(test['cfg'][n]) for n in ('a','b','A','V','B')]
        self.v=self.V/1000
        assert self.a<=self.b and min(self.A,self.V,self.B)>=0
        records=list(csv.DictReader(io.StringIO(test['raw'])))
        self.t,self.h,self.g=[[F(v[n]) for v in records] for n in ('time_ms','head_deg','target_deg')]
        self.pins={t for t,v in zip(self.t,records) if v['pin']=='1'}
        assert len(self.t)>1 and self.t[0]==0 and all(x<y for x,y in pairwise(self.t))
        self.end=self.t[-1]
        self.cuts=sorted({self.a,self.b}|{x-y for x in self.t for y in self.t if self.a<=x-y<=self.b})
    def H(self,t):return interp(self.t,self.h,t)
    def G(self,t):return interp(self.t,self.g,t)
    def shifted(self,d):return {t+d for t in self.t if 0<=t+d<=self.end}
    def geometry(self,delay=None):
        a,b=(self.a,self.b) if delay==None else (delay,delay)
        ts=sorted(set(self.t)|self.shifted(a)|self.shifted(b))
        boxes=[];edges=[]
        for t in ts:
            vals=[self.H(t-a),self.H(t-b)]+[v for x,v in zip(self.t,self.h) if t-b<=x<=t-a]
            boxes.append((max(vals)-self.A,min(vals)+self.A,self.G(t),int(t in self.pins)))
        for t,u in pairwise(ts):
            if delay!=None:
                # Fixed delay uses the exact head increment, independent of shared slope intersection.
                delta=self.H(u-delay)-self.H(t-delay)
                edges.append((delta-(u-t)*self.v,delta+(u-t)*self.v))
            else:
                # The open temporal cell swept by the delay interval projects to (t-b,u-a).
                left=t-b;right=u-a;slopes=set()
                for i,(l,h) in enumerate(pairwise(self.t)):
                    if max(l,left)<min(h,right):slopes.add((self.h[i+1]-self.h[i])/(h-l))
                if left<0 or right>self.end:slopes.add(ZERO)
                assert slopes
                edges.append(((max(slopes)-self.v)*(u-t),(min(slopes)+self.v)*(u-t)))
        return ts,boxes,edges
    def solve(self,d=None):
        t,boxes,edges=self.geometry(d)
        value,reason,w,certificate=graph_minimum(boxes,edges)
        return dict(t=t,boxes=boxes,edges=edges,value=value,reason=reason,x=w,witness=certificate)
    def analyze(self):
        one={d:self.solve(d) for d in self.cuts}
        vals=[v['value'] for v in one.values()]
        r=None if None in vals else max(vals)
        common=self.solve();d=common['value']
        if d!=None:assert r!=None and r<=d
        inner={}
        for i,j in pairwise(self.cuts):
            m=(i+j)/2;mid=self.solve(m)['value'];inner[m]=mid
            x=one[i]['value'];y=one[j]['value']
            if x is not None and y is not None:
                assert mid is not None and mid<=(x+y)/2
        if self.a==self.b:assert r==d
        return one,inner,common,r,d,classify(r,d,self.B)
def expected_curves(shot,ref,d=None):
    wt,x=ref['t'],ref['x']
    if d==None:return [(t,shot.G(t),w,w-shot.G(t),int(t in shot.pins)) for t,w in zip(wt,x)]
    out=[]
    for t in sorted(set(wt)|shot.shifted(d)):
        w=interp(wt,x,t);h=shot.H(t-d);g=shot.G(t)
        out.append((t,h,g,w-h,w,w-g,int(t in shot.pins)))
    return out
def independently_solve(cases,path):
    path.mkdir();summ=[];witnesses=[];curves=[];allcuts=[];midpoints=[]
    for c in cases:
        sh=Shot(c);id=c['id']
        one,inner,cm,r,d,decision=sh.analyze()
        summ.append(dict(id=id,source=c['source'],trajectory=c['trajectory'],**c['cfg'],
          R_exact=fmt(r),D_exact=fmt(d),R_deg=show(r),D_deg=show(d),decision=decision,
          tested_cuts=len(one),interior_probes=len(inner),delay_hard=int(r==None),shared_failure=cm['reason'],
          first_R=fmt(one[sh.a]['value']),last_R=fmt(one[sh.b]['value']),
          hidden=int(r==None and one[sh.a]['value']!=None and one[sh.b]['value']!=None)))
        for t,v in one.items():
            allcuts.append(dict(id=id,delay=t,minimum=fmt(v['value']),events=len(v['t']),status=v['reason']))
        for t,b in inner.items():midpoints.append(dict(id=id,delay=t,minimum=fmt(b)))
        for t,v in [('shared',cm),*one.items()]:
            witnesses.append(dict(id=id,delay=t,status=v['reason'],threshold=fmt(v['value']),**v['witness']))
        if d!=None and d<=sh.B:
            for mode,delay in zip(('world','first','middle','last'),(None,sh.a,(sh.a+sh.b)/2,sh.b)):
                for row in expected_curves(sh,cm,delay):
                    t,h,g,y,x,e,pin=row if delay!=None else (row[0],None,row[1],None,row[2],row[3],row[4])
                    curves.append(dict(id=id,export=mode,delay=delay,time_ms=t,head_deg=h,target_deg=g,eye_deg=y,world_deg=x,error_deg=e,pin=pin))
    write(path/'settings.csv',summ);write(path/'crossings.csv',allcuts);write(path/'interiors.csv',midpoints)
    write(path/'certificates.csv',witnesses);write(path/'expected.csv',curves)
    stats=dict(settings=len(cases),unique_trajectories=len({c['trajectory'] for c in cases}),crossings=len(allcuts),
        extra_probes=len(midpoints),decisions=Counter(r['decision'] for r in summ),
        shared_finite=sum(r['D_exact']!='infinity' for r in summ),delay_finite=sum(r['R_exact']!='infinity' for r in summ))
    save(path/'summary.json',stats);return stats
if __name__=='__main__':
    print(json.dumps(independently_solve(read('cases.json')['cases'],Path('reference')),sort_keys=True))
