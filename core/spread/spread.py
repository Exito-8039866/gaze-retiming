"""Minimum worst spread in degrees on a fixed common-fraction grid.
All certified paths and vectors use fractions.Fraction. No sampling or phase search.
"""
from fractions import Fraction as Q
from itertools import pairwise
import hashlib,json
def text(x):
 return json.dumps(x,default=str,separators=(',',':'),sort_keys=True,allow_nan=False)
def fingerprint(x):return hashlib.sha256(text(x).encode('ascii')).hexdigest()
class Grid:
 def __init__(self,t,d,G,H,R,S,V=Q(48,5),A=Q(22),B=Q(2),delta=Q(0)):
  self.t=list(map(Q,t));self.d=list(map(Q,d))
  self.m=m=len(t);self.n=n=len(d)
  self.S=Q(S);self.V=Q(V);self.A=Q(A);self.B=Q(B);self.delta=Q(delta)
  assert m>=2 and n>=1 and self.S>=0 and all(a<b for a,b in pairwise(self.t)) and all(a<b for a,b in pairwise(self.d))
  self.H=[[Q(H(i,j)) for j in self.d] for i in self.t];self.G=[Q(G(i)) for i in self.t];self.R=[Q(R(j)) for j in self.d]
  assert min(self.R)>=0 and self.delta>=0
  self.cap=[[Q(0) if i==0 or i==m-1 else min(self.B,r+self.delta) for r in self.R] for i in range(m)]
  self.lower=[[max(h-self.A,self.G[i]-a) for h,a in zip(row,self.cap[i])] for i,row in enumerate(self.H)]
  self.upper=[[min(h+self.A,self.G[i]+a) for h,a in zip(row,self.cap[i])] for i,row in enumerate(self.H)]
  self.dh=[[b-a for a,b in zip(first,last)] for first,last in pairwise(self.H)]
  self.dv=[self.V*(b-a) for a,b in pairwise(self.t)]
  self.ds=[self.S*(b-a) for a,b in pairwise(self.d)]
  self.room=[2*v-(max(r)-min(r)) for r,v in zip(self.dh,self.dv)]
  self.potential=[max(r)-v for r,v in zip(self.dh,self.dv)]
  self.scan_ok=min(self.room)>=0
 @classmethod
 def public(cls,z,S):return cls(z.ts,z.ds,z.G,z.H,z.R,S)
def spread(x):return max(x)-min(x)
def check(z,x,W=None,lock=None):
 # Re-evaluate the inequalities in local-eye coordinates.
 assert len(x)==z.m
 for i,r in enumerate(x):
  assert len(r)==z.n and all(isinstance(q,Q) for q in r)
  for j,y in enumerate(r):
   assert abs(y-z.G[i])<=z.cap[i][j] and abs(y-z.H[i][j])<=z.A
   if i:assert abs((y-z.H[i][j])-(x[i-1][j]-z.H[i-1][j]))<=z.V*(z.t[i]-z.t[i-1])
   if j:assert abs(y-r[j-1])<=z.S*(z.d[j]-z.d[j-1])
  if W is not None:assert spread(r)<=W
 if lock is not None:assert x[lock[0]]==lock[1]
 return max(map(spread,x))
def upper(z,W=None,sign=1,lock=None):
 """Largest signed solution or infeasible upper labels. Parents encode a single shortest path."""
 assert z.scan_ok and sign in (1,-1) and (W is None or W>=0)
 m,n=z.m,z.n
 def scan(backward):
  labels=[None]*m
  for i in (range(m-1,-1,-1) if backward else range(m)):
   prev=i+1 if backward else i-1
   a=[(v if sign==1 else -v,None,i,j,'start') for j,v in enumerate(z.upper[i] if sign==1 else z.lower[i])]
   if lock and i==lock[0]:a=[(sign*v,None,i,j,'start') for j,v in enumerate(lock[1])]
   if 0<=prev<m:
    ii=min(prev,i)
    for j,q in enumerate(labels[prev]):
     c=q[0]+z.dv[ii]+sign*(i-prev)*z.dh[ii][j]
     if c<a[j][0]:a[j]=(c,q,i,j,'time')
   base=min(a,key=lambda x:x[0])
   for h in (1,-1):
    for j in (range(1,n) if h>0 else range(n-2,-1,-1)):
     q=a[j-h];c=q[0]+z.ds[min(j,j-h)]
     if c<a[j][0]:a[j]=(c,q,i,j,'rate')
   if W is not None:
    c=base[0]+W
    for j in range(n):
     if c<a[j][0]:a[j]=(c,base,i,j,'width')
   labels[i]=a
  return labels
 A=scan(False);B=scan(True)
 D=[[a if a[0]<=b[0] else b for a,b in zip(ar,br)] for ar,br in zip(A,B)]
 x=[[v[0]*sign for v in row] for row in D]
 def items():
  for i,row in enumerate(D):
   for j,v in enumerate(row):
    req=z.lower[i][j] if sign==1 else -z.upper[i][j]
    if lock and lock[0]==i:req=sign*lock[1][j]
    yield v[0]-req,v
 slack,q=min(items(),key=lambda y:y[0])
 path=[]
 while q is not None:
  path.append(q[2:]);q=q[1]
 return x,slack,path[::-1]
def sum_path(z,path):
 first=path[0];last=path[-1]
 assert first[2]=='start'
 c=z.upper[first[0]][first[1]]-z.lower[last[0]][last[1]]
 count=0;charges=set();dirs=set()
 for (i,j,_),(h,k,kind) in pairwise(path):
  if kind=='time':
   assert abs(h-i)==1 and j==k
   dirs.add(h-i)
   c+=z.V*abs(z.t[i]-z.t[h])+z.H[h][k]-z.H[i][j]
  elif kind=='rate':
   assert h==i and abs(j-k)==1
   c+=z.S*abs(z.d[j]-z.d[k])
  else:
   assert h==i and k!=j and kind=='width' and h not in charges
   count+=1;charges.add(h)
 assert len(dirs)<=1
 return c,count
def solve(z):
 if not z.scan_ok:raise ValueError('nonmonotone-path case; use general differences instead')
 assert all(all(h-v<=c<=h+v for h in row) for row,v,c in zip(z.dh,z.dv,z.potential))
 U,su,_=upper(z);L,sl,_=upper(z,sign=-1)
 assert min(su,sl)>=0
 check(z,U);check(z,L)
 assert all(l<=u for a,b in zip(L,U) for l,u in zip(a,b))
 rows=[max(Q(0),max(l)-min(u)) for l,u in zip(L,U)]
 P=max(rows);i=rows.index(P);left=max(L[i]);right=min(U[i]);q=(left+right)/2
 target=[min(u,max(l,q)) for l,u in zip(L[i],U[i])]
 assert spread(target)==P
 fix=(i,target);Xp,s,_=upper(z,lock=fix)
 assert s>=0;check(z,Xp,lock=fix)
 W=Q(0);limit=z.m+1;witnesses=[]
 while True:
  X,slack,path=upper(z,W)
  if slack>=0:break
  c,k=sum_path(z,path)
  assert 0<k<limit and c+k*W==slack
  w=-c/k;assert w>W and w<=z.S*(z.d[-1]-z.d[0])
  witnesses.append(dict(trial=W,slack=slack,c=c,k=k,new=w,path=path))
  W=w;limit=k
 assert P<=W<=z.S*(z.d[-1]-z.d[0])
 if min(z.R)==0 and z.delta==0:assert W>=max(z.R)
 assert check(z,X,W)==W
 return dict(P=P,W=W,row=i,time=z.t[i],left_col=L[i].index(left),right_col=U[i].index(right),min_slack=slack,steps=witnesses),dict(low=L,up=U,locked=Xp,solution=X,rows=rows)
