"""Ordinary LP oracle in direct world coordinates. No graph results are mounted."""
from itertools import combinations,pairwise
from fractions import Fraction as F
from pathlib import Path
from collections import Counter
from scipy.sparse import coo_matrix
from scipy.optimize import linprog
import numpy as np
from model import fetch,load,issue
from records import serial,write,dump,sha,seal,TOL
class Program:
    def __init__(self,z,mode,e0,gi):
        self.mode=mode
        n=z.n;m=z.m
        self.counts=Counter();self.bounds=[]
        self.step=[];self.objective=m*n
        self.v=[];self.I=[];self.J=[];self.b=[]
        def row(terms,b,tag):
            self.counts[tag]+=1
            for i,v in terms:self.I.append(len(self.b));self.J.append(i);self.v.append(float(v))
            self.b.append(float(b))
        def two(u,v,s,offset,tag,variable=False):
            for sign in (1,-1):
                terms=[(u,sign),(v,-sign)]
                if variable:terms.append((m*n,-1))
                row(terms,float(s)+float(sign*offset),tag)
        def anchored(u,center,limit,variable):
            for sign in (1,-1):
                terms=[(u,sign)]
                if variable:terms.append((m*n,-1))
                row(terms,limit+sign*center,'absolute_change')
        for i in range(m):
            for j in range(n):
                u=i*n+j;g=z.g[i];h=z.h[i][j]
                self.bounds.append((float(g),float(g)) if i in (0,m-1) else (None,None))
                for sign in (1,-1):
                    row([(u,sign)],sign*h+22,'angle')
                    row([(u,sign)],sign*g+min(F(2),z.r[j]),'peak_error')
                if mode=='minimum':anchored(u,z.X['Q'][i][j],e0,False)
                if mode=='radius':anchored(u,z.X['Q'][i][j],F(0),True)
                if i:two(u,u-n,F(48,5)*(z.t[i]-z.t[i-1]),h-z.h[i-1][j],'playback')
                if j:two(u,u-1,z.s*(z.d[j]-z.d[j-1]),0,'delay')
            for j,k in combinations(range(n),2):
                u=i*n+j;v=i*n+k
                two(u,v,z.w,0,'width')
                if z.d[k]-z.d[j]==1:
                    self.step.append((u,v))
                    two(u,v,gi if mode=='radius' else 0,0,'step',mode!='radius')
        self.bounds.append((0,None))
        assert self.counts['width']==m*n*(n-1)
        assert self.counts['step']==2*len(self.step)
        assert bool(self.step)==(z.d[-1]-z.d[0]>=1)
        self.z=z
    def solve(self,algorithm):
        z=self.z;A=coo_matrix((self.v,(self.I,self.J)),shape=(len(self.b),self.objective+1)).tocsr()
        b=np.array(self.b)
        obj=np.zeros(self.objective+1);obj[-1]=1
        res=linprog(obj,A_ub=A,b_ub=b,bounds=self.bounds,method=algorithm,
                    options=dict(primal_feasibility_tolerance=1e-9,dual_feasibility_tolerance=1e-9,ipm_optimality_tolerance=1e-10))
        data=dict(method=algorithm,status=int(res.status),state='unresolved',iterations=int(res.nit))
        if not res.success:return data
        x=res.x;y=res.ineqlin.marginals
        lo,hi=res.lower.marginals,res.upper.marginals
        lhs=float(np.max(A@x-b))
        low=np.array([float(l) if l is not None else -np.inf for l,u in self.bounds])
        high=np.array([float(u) if u is not None else np.inf for l,u in self.bounds])
        primal=max(0.,lhs,float(np.max(low-x)),float(np.max(x-high)))
        dual=float(y@b+sum(l*lo[i]+u*hi[i] for i,(l,u) in enumerate(self.bounds) if l is not None and u is not None))
        signs=max(0.,float(max(y)),float(max(hi)),float(-min(lo)))
        stat=float(np.max(np.abs(obj-A.T@y-lo-hi)))
        gap=float(abs(res.fun-dual))
        observed=max((abs(float(x[u]-x[v])) for u,v in self.step),default=None)
        change=float(np.max(np.abs(x[:-1].reshape(z.m,z.n)-np.asarray(z.X['Q'],dtype=float))))
        target=change if self.mode=='radius' else (observed or 0.)
        peak=abs(target-float(res.fun))
        assert np.isfinite([primal,dual,signs,stat,gap,peak,res.fun,change]).all()
        data.update(objective=float(res.fun),change=change,achieved_G=observed,primal=primal,dual_objective=dual,
                    signs=signs,stationarity=stat,gap=gap,objective_residual=peak)
        if max(primal,signs,stat,gap,peak)<=float(TOL):data['state']='ok'
        return data
def optimize(z,mode,e0,gi=None):
    lp=Program(z,mode,e0,gi)
    hist=[]
    for alg in ['highs-ds','highs-ipm']:
        try:rec=lp.solve(alg)
        except Exception as exc:rec=dict(state='unresolved',method=alg,exception=issue(exc,'LP'))
        hist.append(rec)
        if rec['state']=='ok':break
    return dict(mode=mode,key=z.key,component=z.part,rows=len(lp.b),variables=lp.objective+1,
         row_counts=dict(lp.counts),applicable=int(bool(lp.step)),fixed_step=gi,
         attempts=hist,final=hist[-1])
def main(root):
    out=root/'linear';out.mkdir()
    issues=[];parts=[];records=[]
    for job in load(root):
        grids,e0=fetch(job)
        key=grids[0].key
        # Complete the first two LPs for all parts before fixing their shared numerical optimum.
        results=[dict(G0=optimize(z,'minimum',e0),Ginf=optimize(z,'unbounded',e0)) for z in grids]
        values=[v['Ginf']['final'] for v in results if v['Ginf']['applicable']]
        gi=max((v['objective'] for v in values),default=0.) if all(v['state']=='ok' for v in values) else None
        for z,info in zip(grids,results,strict=True):
            if gi is not None:info['e1']=optimize(z,'radius',e0,gi)
            row=dict(key=key,component=z.part,applicable=info['Ginf']['applicable'],lp_own_cap=gi)
            for name in ('G0','Ginf','e1'):
                value=info[name]['final'] if name in info else dict(state='unresolved')
                if value['state']!='ok':issues.append(dict(key=key,component=z.part,mode=name,detail=value))
                row[name]=value.get('objective') if row['applicable'] or name=='e1' else None
                row[name+'_state']=value['state']
            parts.append(row);records.append(info)
        print('Independent LP',len(parts),'components',len(issues),'unresolved',flush=True)
    write(out/'components.csv',parts);dump(out/'issues.json',issues)
    with (out/'programs.jsonl').open('x') as fp:
        for item in records:fp.write(serial(item)+'\n')
    dump(out/'checks.json',dict(parts=len(parts),programs=sum(len(r) for r in records),issues=len(issues),
        rule='Lock the maximum of the ordinary step optima for this window. No input from the exact optimization.'))
    seal(out)
    print('Sealed independent LPs',sha(out/'FILES.sha256'))
if __name__=='__main__':main(Path('../work'))
