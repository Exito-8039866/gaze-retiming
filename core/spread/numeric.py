"""Independent numerical reference. One interval origin per row, plus the objective width."""
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
def program(z,pin=None):
 m,n=z.m,z.n
 cells=m*n;last=cells+m;dim=last+1
 obj=np.zeros(dim);obj[last]=1
 I=[];J=[];vals=[];rhs=[];box=[]
 def row(r,terms):
  for j,v in terms:
   I.append(len(rhs));J.append(j);vals.append(v)
  rhs.append(float(r))
 def two(a,b,x,y):
  row(x,[(a,1),(b,-1)]);row(y,[(b,1),(a,-1)])
 for i in range(m):
  for j in range(n):
   v=i*n+j
   g,h=z.G[i],z.H[i][j]
   rad=0 if i in (0,m-1) else min(z.B,z.R[j]+z.delta)
   low=max(g-rad,h-z.A);hi=min(g+rad,h+z.A)
   if pin==i:
    assert low<=g<=hi
    low=hi=g
   box.append((float(low),float(hi)))
   if i:
    dt=z.t[i]-z.t[i-1]
    two(v,v-n,z.V*dt+h-z.H[i-1][j],z.V*dt-h+z.H[i-1][j])
   if j:
    hstep=z.S*(z.d[j]-z.d[j-1]);two(v,v-1,hstep,hstep)
   row(0,[(cells+i,1),(v,-1)])
   row(0,[(v,1),(cells+i,-1),(last,-1)])
 box += [(None,None)]*m+[(0,None)]
 mat=coo_matrix((vals,(I,J)),shape=(len(rhs),dim)).tocsr()
 b=np.asarray(rhs)
 opt=linprog(obj,A_ub=mat,b_ub=b,bounds=box,method='highs-ds',options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
 if not opt.success:return dict(ok=False,status=opt.status,why=opt.message),None
 x=opt.x
 values=x[:cells].reshape(m,n)
 v=max([0.0]+[float((mat@x-b).max())]+[float(l-x[k]) for k,(l,u) in enumerate(box) if l is not None]+[float(x[k]-u) for k,(l,u) in enumerate(box) if u is not None])
 # Check original inequalities directly without multiplying the LP matrix.
 err=[0.0];actual=0.0
 for i,r in enumerate(values):
  actual=max(actual,float(max(r)-min(r)))
  for j,y in enumerate(r):
   err.extend([abs(y-float(z.G[i]))-float(z.cap[i][j]),abs(y-float(z.H[i][j]))-float(z.A)])
   if i:err.append(abs(y-float(z.H[i][j])-values[i-1,j]+float(z.H[i-1][j]))-float(z.V*(z.t[i]-z.t[i-1])))
   if j:err.append(abs(y-r[j-1])-float(z.S*(z.d[j]-z.d[j-1])))
   if pin==i:err.append(abs(y-float(z.G[i])))
 err.append(actual-opt.fun)
 lam=opt.ineqlin.marginals;lb=opt.lower.marginals;ub=opt.upper.marginals
 dual=b@lam+sum((l or 0)*lb[i]+(u or 0)*ub[i] for i,(l,u) in enumerate(box))
 stat=float(np.max(np.abs(obj-mat.T@lam-lb-ub)))
 signs=float(max(0,lam.max(),-lb.min(),ub.max()))
 return dict(ok=True,status=opt.status,objective=float(opt.fun),actual=actual,matrix_violation=float(v),direct_violation=float(max(err)),dual=float(dual),duality_gap=float(abs(opt.fun-dual)),stationarity=stat,signs=signs,rows=len(rhs),variables=dim),x.tolist()
