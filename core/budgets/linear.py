"""Independent ordinary LP with all within-row pairs, in residual coordinates."""
import argparse
from array import array
from fractions import Fraction as Q
import hashlib
from itertools import combinations
from pathlib import Path
import traceback
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
from records import TOL, dump, private_read, seal, verify

PUBLIC = (("B",1,0,None,None), ("delta",0,1,None,None),
          ("sum",1,1,None,None), ("fixed2",0,1,Q(2),None))
TOY = PUBLIC[:3] + (("fixed19",0,1,Q(19,10),None), ("corner",0,0,Q(19,10),Q(17,20)))


class Ordinary:
    def __init__(self, data, rate, width):
        # Unknown E is X minus the unshifted reference at this playback row.
        t,d,g,r = [list(map(Q,data[k])) for k in ("t","d","g","r")]
        h=[list(map(Q,row)) for row in data["h"]]
        m,n=len(t),len(d)
        self.N=N=m*n
        self.limits=[]
        indexes=array("i")
        coeffs=array("d")
        offsets=array("i",[0])
        rhs=array("d")

        def add(a,x,b,y,bound):
            indexes.extend([a,b])
            coeffs.extend([x,y])
            offsets.append(len(indexes))
            rhs.append(float(bound))

        for i in range(m):
            for j in range(n):
                v=i*n+j
                lo,hi=h[i][j]-22-g[i],h[i][j]+22-g[i]
                if i in (0,m-1):
                    lo,hi=max(lo,Q(0)),min(hi,Q(0))
                if lo>hi:
                    raise ValueError("hard point conflict")
                self.limits.append((float(lo),float(hi)))
                for sign in (-1,1):
                    add(v,sign,N,-1,0)
                    add(v,sign,N+1,-1,r[j])
                    if i:
                        delta=(g[i]-g[i-1])-(h[i][j]-h[i-1][j])
                        add(v,sign,v-n,-sign,Q(48,5)*(t[i]-t[i-1])-sign*delta)
                    if j:
                        add(v,sign,v-1,-sign,rate*(d[j]-d[j-1]))
            for j,k in combinations(range(i*n,(i+1)*n),2):
                add(j,1,k,-1,width)
                add(k,1,j,-1,width)
        self.mat=csr_matrix((np.asarray(coeffs),np.asarray(indexes),np.asarray(offsets)),
                            shape=(len(rhs),N+2))
        self.mat.sort_indices()
        self.rhs=np.asarray(rhs)
        self.width_rows=m*n*(n-1)
        assert len(rhs)==4*N+2*(m-1)*n+2*m*(n-1)+self.width_rows

    def run(self,case,weight_b,weight_e,fixed_b,fixed_e,method):
        c=np.zeros(self.N+2)
        c[-2:]=weight_b,weight_e
        limits=self.limits+[(0,None) if fixed is None else (float(fixed),float(fixed))
                            for fixed in (fixed_b,fixed_e)]
        res=linprog(c,A_ub=self.mat,b_ub=self.rhs,bounds=limits,method=method,
                    options=dict(primal_feasibility_tolerance=1e-9,dual_feasibility_tolerance=1e-9,
                                 ipm_optimality_tolerance=1e-10))
        item=dict(case=case,method=method,code=int(res.status),state="unresolved",objective=None,
                  B=None,delta=None,primal=None,stationarity=None,sign=None,gap=None,
                  variables=self.N+2,rows=len(self.rhs),width_rows=self.width_rows,
                  witness=None,iterations=int(res.nit or 0))
        if res.status==2:
            item["state"]="infeasible"
            return item
        if not res.success:
            return item
        x=res.x
        lm=res.ineqlin.marginals
        lower,upper=res.lower.marginals,res.upper.marginals
        lo=np.array([a for a,b in limits],dtype=float)
        hi=np.array([np.inf if b is None else b for a,b in limits])
        finite=np.isfinite(hi)
        primal=max(0.0,float(np.max(self.mat@x-self.rhs)),float(np.max(lo-x)),float(np.max(x-hi)))
        stat=float(np.max(np.abs(c-self.mat.T@lm-lower-upper)))
        sign=max(0.0,float(np.max(lm)),float(np.max(-lower)),float(np.max(upper)))
        dual=lm@self.rhs+lower@lo+upper[finite]@hi[finite]
        gap=abs(float(c@x-dual))
        assert np.isfinite([*x[-2:],primal,stat,sign,gap,res.fun]).all()
        item.update(objective=float(res.fun),B=float(x[-2]),delta=float(x[-1]),primal=primal,
                    stationarity=stat,sign=sign,gap=gap,witness=hashlib.sha256(x.astype("<f8").tobytes()).hexdigest())
        if max(primal,stat,sign,gap)<=float(TOL):
            item["state"]="ok"
        return item


def solve_cases(data,rate,width,cases):
    model=Ordinary(data,rate,width)
    results=[]
    for args in cases:
        attempts=[]
        for algorithm in ("highs-ds","highs-ipm"):
            try:
                item=model.run(*args,algorithm)
            except Exception as exc:
                item=dict(case=args[0],method=algorithm,state="unresolved",error=type(exc).__name__,
                          lines=[(Path(t.filename).name,t.lineno) for t in traceback.extract_tb(exc.__traceback__)])
            attempts.append(item)
            if item["state"] in ("ok","infeasible"):
                break
        results.append(dict(case=args[0],attempts=attempts,final=attempts[-1]))
    return results


def run(args):
    verify(args.vault)
    args.out.mkdir(parents=True,exist_ok=False)
    solved=[]
    identity=0
    for index in range(701):
        obj=private_read(args.vault/("%04d.json.gz"%index))
        assert obj["index"]==index
        z=obj["input"]
        if not any(map(Q,z["r"])):
            identity+=1
            continue
        result=dict(index=index,key=obj["key"],component=obj["component"])
        try:
            result["objectives"]=solve_cases(z,Q(obj["S"])/2,Q(obj["W"])/2,PUBLIC)
        except Exception as exc:
            result.update(error=type(exc).__name__,objectives=[],
                          lines=[(Path(t.filename).name,t.lineno) for t in traceback.extract_tb(exc.__traceback__)])
        solved.append(result)
        print("Independent LP component",len(solved),"of",84,flush=True)
    assert len(solved)==84 and identity==617
    dump(args.out/"linear.json",solved)
    seal(args.out)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--vault",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    run(p.parse_args())
