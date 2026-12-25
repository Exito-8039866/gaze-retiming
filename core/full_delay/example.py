"""One synthetic full-delay example. Units are degrees and 40 ms. No external input."""
from fractions import Fraction as F
from itertools import pairwise,combinations
from pathlib import Path
import sys,json,csv,argparse
T=25;V=F(48,5);A=F(22);B=F(2);m=F(6,5)
t=tuple(range(T+1));d=tuple(range(5));levels=tuple(map(F,['0','3/5','4/5','6/5','2']))
def ramp(x):return min(F(1),max(F(0),x))
def H(i,j):return -2*m*ramp(i-1-j)
def G(i):return V*(ramp(i-2)+ramp(i-3))
def span(v):return max(v)-min(v)
def step(v):return max(abs(b-a) for a,b in pairwise(v))
def overlap(j):return max(F(0),min(F(4),2+j)-max(F(2),1+j))
def point_lower(j):
 # Forced residual decrease between playback times 2 and 4.
 z=G(4)-G(2)-2*V-H(4,j)+H(2,j)
 assert z==2*m*overlap(j)
 return z/2
def screening():
 h=[H(i,0) for i in t];g=[G(i) for i in t];e=[a-b for a,b in zip(g,h)]
 assert len(h)==26 and h[0]==0
 checks=dict(head_abs=max(map(abs,h)),head_step=step(h),local_abs=max(map(abs,e)),local_step=step(e))
 limits=dict(head_abs=F(30),head_step=F(72,25),local_abs=A,local_step=V)
 assert all(checks[k]<=v for k,v in limits.items())
 assert min(e)==0 and all(x<=y for x,y in pairwise(e))
 return dict(t=t,h=h,g=g,local=e,checks=checks,limits=limits)
def lower(delta):
 a=min(B,m+delta)
 # Forced drops in residual. There are three different unit-delay comparisons.
 drop1=G(3)-G(2)-V+H(2,1)-H(3,1)
 drop2=G(4)-G(3)-V+H(3,2)-H(4,2)
 assert drop1==drop2==2*m
 u=drop1+drop2-2*a
 v=(drop1+drop2-2*delta)/3
 return a,u,v,max(u,v)
def witness(q):
 a,u,v,s=lower(q)
 x=2*m-s/2
 assert m<=x<=a and q<=x and x-q<=s
 bands={2:[q,x,x,q,q],3:[F(0),-s/2,s/2,F(0),F(0)],4:[-q,-x,-x,-q,-q]}
 xw=[[G(i)+bands.get(i,[F(0)]*5)[j] for j in d] for i in t]
 return xw,x
def validate(X,delta=None):
 e=[[y-G(i) for y in row] for i,row in enumerate(X)]
 local=[[y-H(i,j) for j,y in enumerate(row)] for i,row in enumerate(X)]
 assert len(X)==len(t) and all(len(r)==len(d) for r in X)
 assert all(e[i][j]==0 for i in (0,T) for j in d)
 assert max(abs(x) for r in local for x in r)<=A
 E=[max(abs(r[j]) for r in e) for j in d]
 if delta is not None:
  assert all(E[j]<=B and E[j]<=point_lower(j)+delta for j in d)
  if not delta:assert E==[point_lower(j) for j in d]
 tags=[]
 for i,k in pairwise(t):
  for j,l in pairwise(d):
   for p in [[(i,j),(k,j),(k,l)],[(i,j),(i,l),(k,l)]]:
    # No interior ramp break. The head is affine in t-d here; the reference is affine in t.
    td=[u-v for u,v in p]
    assert max(td)-min(td)==1 and all(not min(td)<z<max(td) for z in (1,2))
    assert all(not i<z<k for z in (2,3,4))
    assert all(not j<z<l for z in (0,1,2,3,4))
    # Derivatives of the affine interpolant read on its horizontal and vertical edges.
    for (u,v),(r,b) in pairwise(p):
     if u!=r:
      assert r==u+1 and b==v
      ve=local[r][b]-local[u][v]
     else:
      assert b==v+1
      sx=X[r][b]-X[u][v]
    assert abs(ve)<=V
    tags.append([i,j,len(tags)%2,ve,sx])
 speed=max(abs(a[-1]) for a in tags)
 width=max(span(r) for r in X)
 assert speed==max(step(row) for row in X)
 assert len(tags)==200
 return dict(x=X,residual=e,local_angles=local,column_peaks=E,local_min=min(map(min,local)),local_max=max(map(max,local)),local_step_min=min(a[3] for a in tags),local_step_max=max(a[3] for a in tags),S=speed,W=width,triangles=tags)
def exact():
 initial=screening()
 R=[point_lower(j) for j in d]
 # On each open delay cell the overlap has no change of formula.
 assert R==[F(0),m,m,F(0),F(0)]
 assert max(R)<=B and step(R)==m
 cases=[];lines=[]
 for q in levels:
  a,u,v,s=lower(q);X,x=witness(q)
  cert=validate(X,q)
  assert cert['S']==cert['W']==s
  assert cert['local_step_min']>=0
  assert cert['local_max']==G(T)-H(T,0)
  e=cert['residual']
  moves=[e[2][1]-e[2][0],e[3][2]-e[3][1],e[4][3]-e[4][2]]
  assert moves==[x-q,s,x-q] and sum(moves)==4*m-2*q
  assert e[3][1]-e[2][1]==-2*m and e[4][2]-e[3][2]==-2*m
  assert e[2][1]<=a and -e[4][2]<=a
  assert max(moves)==s
  cases.append(dict(delta=q,a=a,first_bound=u,second_bound=v,s=s,x=x,L=max(F(0),m-q),forced_pairs=moves,certificate=cert))
 for l,r in pairwise(cases):
  # There must be a common winning affine line, including ties at either end.
  h,k=l['delta'],r['delta']
  assert not h<B-m<k and not h<m<k
  labels=[z for z in ('first_bound','second_bound') if l[z]==l['s'] and r[z]==r['s']]
  assert labels
  slope=(r['s']-l['s'])/(k-h)
  lines.append(dict(left=h,right=k,branch=labels[0],slope=slope,intercept=l['s']-h*slope))
 # Independent shared-curve bound at the two successive tight steps.
 force=sum(G(i+1)-G(i)-V+H(i,j)-H(i+1,j) for i,j in [(2,1),(3,2)])
 D=force/2
 shared=validate([[G(i)+{2:2*m,4:-2*m}.get(i,F(0)) for j in d] for i in t])
 assert shared['W']==shared['S']==0 and max(shared['column_peaks'])==D>B
 return dict(initial=initial,pointwise=R,levels=cases,pieces=lines,static_lower=D,static=shared)

def program(mode,columns,ceilings=None,speed=None):
 # Original world-angle variables. No hand solution or predicted optimum is given to this routine.
 import numpy as np
 from scipy.optimize import linprog
 from scipy.sparse import coo_matrix
 stationary=mode in ('shared','capped')
 n=len(columns);last=(T+1)*(1 if stationary else n)
 active=mode!='capped';dim=last+int(active)
 cost=np.zeros(dim);box=[(None,None)]*last
 if active:cost[last]=1;box.append((0,None))
 def col(i,k):return i if stationary else i*n+k
 I=[];J=[];X=[];b=[]
 def add(bound,*terms):
  for j,v in terms:I.append(len(b));J.append(j);X.append(v)
  b.append(float(bound))
 for i in t:
  # Evaluate all input knots directly. This assembly does not use a residual table.
  g=9.6*min(2,max(0,i-2))
  for k,j in enumerate(columns):
   y=col(i,k);h=-2.4*min(1,max(0,i-j-1))
   add(22+h,(y,1));add(22-h,(y,-1))
   if i==0 or i==T:box[y]=(g,g)
   if mode in ('point','shared'):
    add(g,(y,1),(last,-1));add(-g,(y,-1),(last,-1))
   else:
    r=2.0 if stationary else ceilings[k]
    add(g+r,(y,1));add(-g+r,(y,-1))
   if i:
    dh=h+2.4*min(1,max(0,i-j-2));prev=col(i-1,k)
    add(9.6+dh,(y,1),(prev,-1));add(9.6-dh,(prev,1),(y,-1))
   if k and (mode=='rate' or speed is not None):
    prev=col(i,k-1);wt=columns[k]-columns[k-1]
    for u,v in [(prev,y),(y,prev)]:
     if mode=='rate':add(0,(u,1),(v,-1),(last,-wt))
     else:add(speed*wt,(u,1),(v,-1))
  if mode in ('width','at_rate'):
   # All unordered pairs, in both directions; not just the first and last columns.
   for h,k in combinations(range(n),2):
    u,v=col(i,h),col(i,k)
    add(0,(u,1),(v,-1),(last,-1));add(0,(v,1),(u,-1),(last,-1))
 M=coo_matrix((X,(I,J)),shape=(len(b),dim)).tocsr()
 r=linprog(cost,A_ub=M,b_ub=b,bounds=box,method='highs-ds',options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
 entry=dict(mode=mode,status=int(r.status),variables=dim,inequalities=len(b),columns=list(columns),input_rate=speed,input_caps=ceilings)
 if r.success:
  sol=r.x;lo=r.lower.marginals;hi=r.upper.marginals;mu=r.ineqlin.marginals
  bound_error=max(abs(sol[i]-lower) for i,(lower,upper) in enumerate(box[:last]) if lower is not None)
  dual=np.dot(mu,b)+sum((l or 0)*lo[i]+(u or 0)*hi[i] for i,(l,u) in enumerate(box))
  grid=[[float(sol[col(i,k)]) for k in range(n)] for i in t]
  entry.update(objective=float(r.fun),angles=grid,actual_range=max(map(span,grid)),actual_rate=max(map(step,grid)) if n>1 else None,
   dual=float(dual),duality_gap=float(abs(dual-r.fun)),stationarity=float(np.max(np.abs(cost-M.T@mu-lo-hi))),
   max_violation=float(max(0.,bound_error,max(M@sol-b),-sol[last] if active else 0)))
 else:entry.update(message=str(r.message))
 return entry
def ordinary():
 exact_columns=list(d);rows=[]
 for j in exact_columns:
  r=program('point',[j]);rows.append(r)
 # The resource bounds for this computation come from the independent point programs.
 if any(row['status'] for row in rows):return rows
 point=[r['objective'] for r in rows]
 for q in levels:
  caps=[min(2.,p+float(q)) for p in point]
  r=program('rate',exact_columns,caps)
  u=program('width',exact_columns,caps)
  if r['status']!=0:return rows+[r,u]
  w=program('at_rate',exact_columns,caps,speed=r['objective'])
  for v in [r,u,w]:v['delta']=q;rows.append(v)
 rows.extend([program('shared',exact_columns),program('capped',exact_columns)])
 return rows
def evaluate(proof,lp):
 assert len(lp)==22
 tests=[];b={c['delta']:c for c in proof['levels']}
 for k,r in enumerate(lp):
  mode=r['mode'];i=r.get('delta')
  if mode=='capped':
   assert r['status']==2
   tests.append(dict(mode=mode,case='cap=2',status=2,expected='infeasible',objective=None,error=None,primal=None,dual_gap=None,stationarity=None))
   continue
  assert r['status']==0
  if mode=='point':target=proof['pointwise'][r['columns'][0]]
  elif mode=='shared':target=proof['static_lower']
  else:target=b[i]['s']
  err=abs(r['objective']-float(target))
  assert max(err,r['max_violation'],r['duality_gap'],r['stationarity'])<=1e-7
  tests.append(dict(mode=mode,case=('d='+str(k) if mode=='point' else 'delta='+str(i) if i is not None else 'no absolute cap'),status=r['status'],expected=target,objective=r['objective'],error=err,primal=r['max_violation'],dual_gap=r['duality_gap'],stationarity=r['stationarity']))
 return tests
def write(path,value):
 with path.open('x') as h:json.dump(value,h,default=str,separators=(',',':'),allow_nan=False)
def main():
 if not __debug__:raise RuntimeError('Enable Python assertions')
 a=argparse.ArgumentParser(description=__doc__)
 a.add_argument('--out',type=Path,required=True,help='Fresh output directory')
 out=a.parse_args().out
 out.mkdir(parents=True,exist_ok=False)
 result=exact();write(out/'rational.json',result)
 programs=ordinary();write(out/'programs.json',programs)
 tests=evaluate(result,programs)
 with (out/'verification.csv').open('x',newline='') as h:
  w=csv.DictWriter(h,fieldnames=list(tests[0]));w.writeheader();w.writerows(tests)
 print('Initial geometry:',result['initial']['checks'])
 print('Point errors (deg):',*[str(x) for x in result['pointwise']])
 print('delta (deg), minimum rate (deg per 40 ms), minimum width (deg), width at minimum rate (deg)')
 for r in result['levels']:print(str(r['delta']),str(r['s']),str(r['certificate']['W']),str(r['certificate']['W']))
 print('Static cost (deg):',str(result['static_lower']),'capped static feasible:',programs[-1]['status']!=2)
 print('LPs:',len(tests),'maximum absolute objective error:',max(r['error'] or 0. for r in tests))
if __name__=='__main__':main()
