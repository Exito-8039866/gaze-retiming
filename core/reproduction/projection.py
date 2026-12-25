"""Public projection, screening and the fixed two-step comparison."""
import hashlib
def sha(path):
    with open(path,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
from pathlib import Path
from collections import Counter
import csv,json,sys,math,re,datetime
import numpy as np
TOL=1e-8
N=26
GRID=np.arange(N)
HDR='time_stamp(ms),eye_in_head_left_x,eye_in_head_left_y,eye_in_head_left_z,eye_in_head_right_x,eye_in_head_right_y,eye_in_head_right_z,head_x,head_y,head_z'
def peak(x):return float(np.max(np.abs(x)))
def bad_indices(x,limit):return np.flatnonzero(abs(x)>limit+TOL)
def trial(f,p,t):
    path=f['local']
    assert sha(path)==f['sha256']
    with open(path,encoding='utf-8-sig') as fp:assert fp.readline().strip()==HDR
    vals=np.genfromtxt(path,delimiter=',',skip_header=1,dtype=float)
    clock=vals[:,0]-vals[0,0]
    a=vals[:,1:].reshape(-1,3,3)
    m=np.linalg.norm(a,axis=2)
    finite=np.isfinite(a).all(axis=(1,2));zero=(m<1e-10).any(axis=1)
    polar=(np.hypot(a[:,:,0],a[:,:,2])<1e-10).any(axis=1)
    valid=finite&~zero&~polar
    tm_ok=np.isfinite(clock).all() and not (np.diff(clock)<0).any()
    meta=dict(person=p,trial=t,n=len(vals),duration_ms=float(clock[-1]),time_backward=int(sum(np.diff(clock)<0)),
        nonfinite=int(sum(~finite)),zero_vector=int(sum(zero)),undefined_yaw=int(sum(polar&~zero)),
        max_norm_error=peak(m[valid]-1) if any(valid) else None,
        duplicate_rows=0,invalid_rows=0,gaps_over25ms=0,median_interval_ms=None,tail_ms=None,partial_tail=0,windows=0,
        source=('ok' if tm_ok else 'invalid_time'),first_zero=(int(np.argmax(zero)) if any(zero) else None))
    if not tm_ok:return meta,[],{}
    times,indices,num=np.unique(clock,return_index=True,return_counts=True)
    for j in np.flatnonzero(num>1):
        ix=indices[j];c=np.flatnonzero(valid[ix:ix+num[j]])
        if len(c):indices[j]=ix+c[0]
    clock=times;valid=valid[indices];a=a[indices]
    dt=np.diff(clock);span=int(clock[-1]//1000)
    meta.update(duplicate_rows=len(vals)-len(clock),invalid_rows=int(sum(~valid)),gaps_over25ms=int(sum(dt>25)),
        median_interval_ms=float(np.median(dt)),windows=span,tail_ms=float(clock[-1]-span*1000),partial_tail=int(clock[-1]>span*1000))
    assert 4<meta['median_interval_ms']<15
    yaw=np.degrees(np.arctan2(a[:,:,0],a[:,:,2]))
    pitch=np.degrees(np.arctan2(a[:,:,1],np.hypot(a[:,:,0],a[:,:,2])))
    allw=[];src={}
    for w in range(span):
        target=w*1000+40*GRID
        l=np.searchsorted(clock,target[0],side='right')-1
        r=np.searchsorted(clock,target[-1],side='left')
        sl=slice(l,r+1);ninvalid=int(sum(~valid[sl]));ngaps=int(sum(dt[l:r]>25))
        flags=[]
        if ninvalid:flags.append('invalid_sample')
        if ngaps:flags.append('gap_over_25ms')
        ident=f'{p}_{t}_{w:02}'
        z=dict(key=ident,person=p,trial=t,window=w,start_ms=1000*w,invalid_samples=ninvalid,gaps=ngaps,
            valid=int(not flags),source_ok=0,reasons='|'.join(flags),head_ok=None,eyes_ok=None,h5=None,
            h_range=None,e_range=None,g_range=None,h_speed=None,e_speed=None,g_speed=None,
            peak_abs_h=None,peak_abs_e=None,binocular_gap_max=None,binocular_gap_mean=None,
            pitch_min=None,pitch_max=None,head_pitch_range=None,eye_pitch_range=None,first_invalid_time_ms=None)
        allw.append(z)
        if flags:
            if ninvalid:z['first_invalid_time_ms']=float(clock[sl][np.flatnonzero(~valid[sl])[0]])
            continue
        # Only contiguous, valid intervals; no interpolation across lost samples.
        y=np.unwrap(yaw[sl],axis=0,period=360.)
        y[:,1]+=360*round((y[0,0]-y[0,1])/360.)
        ip=lambda v:np.interp(target,clock[sl],v)
        L,R,h=map(ip,y.T)
        e=(L+R)*.5;h=h-h[0];g=h+e
        for v,label in [(h,'h'),(e,'e'),(g,'g')]:
            z[label+'_range']=float(np.ptp(v));z[label+'_speed']=25*peak(np.diff(v))
        for v,limit,reason in [(h,30,'head_angle'),(np.diff(h),2.88,'head_step'),(e,22,'eye_angle'),(np.diff(e),9.6,'eye_step')]:
            if len(bad_indices(v,limit)):flags.append(reason)
        z.update(head_ok=int(not any(k.startswith('head') for k in flags)),eyes_ok=int(not any(k.startswith('eye') for k in flags)),
            source_ok=int(not flags),reasons='|'.join(flags),h5=int(np.ptp(h)>=5),
            peak_abs_h=peak(h),peak_abs_e=peak(e),binocular_gap_max=peak(L-R),binocular_gap_mean=float(np.mean(abs(L-R))),
            pitch_min=float(pitch[sl].min()),pitch_max=float(pitch[sl].max()),
            head_pitch_range=float(np.ptp(pitch[sl,2])),eye_pitch_range=float(np.ptp(pitch[sl,:2])))
        if not flags:src[ident]=(h,e,g)
    return meta,allw,src

def constraints(H):
    delta=np.diff(H,axis=1)
    return H.max(0)-22,H.min(0)+22,delta.max(0)-9.6,delta.min(0)+9.6
def residual(x,H,g,lock):
    return max(0.,peak(x-H)-22,peak(np.diff(x-H))-9.6,abs(x[0]-g[0]),abs(x[-1]-g[-1]) if lock else 0.)
def fit(H,g,lock):
    # Difference constraints. D[i,j] bounds x_i - x_j. All source/destination
    # lower-upper comparisons give hard tests or individual lower bounds on E.
    P,Q,lo,hi=constraints(H)
    u=np.r_[0,np.cumsum(hi)];v=np.r_[0,np.cumsum(lo)]
    D=np.where(GRID[:,None]>=GRID,u[:,None]-u,v[:,None]-v)
    c=np.ones(N);c[0]=0
    if lock:c[-1]=0
    best=0.;cause='reference';lmt=(0,0)
    for A,B,div,name in [(P,Q,np.zeros((N,N)),'angle_angle'),(P,g,np.broadcast_to(c,(N,N)),'angle_ref'),
        (g,Q,np.broadcast_to(c[:,None],(N,N)),'ref_angle'),(g,g,c[:,None]+c,'ref_ref')]:
        d=A[:,None]-B-D
        if np.any((div==0)&(d>TOL)):
            i,j=np.unravel_index(np.argmax(np.where(div==0,d,-np.inf)),d.shape)
            return None,None,f'hard_{name}:{i}>{j}',None
        lb=np.divide(d,div,out=np.zeros_like(d),where=div>0)
        i,j=np.unravel_index(np.argmax(lb),lb.shape)
        if lb[i,j]>best:best=float(lb[i,j]);cause=name;lmt=(i,j)
    L=np.maximum(P,g-c*best);U=np.minimum(Q,g+c*best)
    for i in range(1,N):
        L[i]=max(L[i],L[i-1]+lo[i-1]);U[i]=min(U[i],U[i-1]+hi[i-1])
    assert (L-U).max()<TOL
    x=np.empty(N);x[-1]=np.clip(g[-1],L[-1],U[-1])
    for j in range(N-2,-1,-1):
        x[j]=max(L[j],x[j+1]-hi[j],min(g[j],U[j],x[j+1]-lo[j]))
    res=max(residual(x,H,g,lock),abs(peak(x-g)-best))
    assert res<TOL
    return best,x,f'{cause}:{lmt[0]}>{lmt[1]}',res
def fits(z,b):return z is not None and z<=b+TOL
def compare(key,person,h,e,g,d,lock):
    hd=h[np.maximum(0,GRID-d)]
    a=g-hd;bad=sorted([(int(i),'angle') for i in bad_indices(a,22)]+[(int(i+1),'step') for i in bad_indices(np.diff(a),9.6)])
    assert residual(g,h[None],g,lock)<=TOL
    B=fit(hd[None],g,lock);C=fit(np.stack((h,hd)),g,lock)
    b,c=B[0],C[0]
    assert c is None or b is not None and c>=b-TOL
    assert bad or (fits(b,0) and fits(c,0))
    different=(b is not None and (c is None or c>b+TOL))
    out=dict(key=key,person=person,delay=d,lock=int(lock),h5=int(np.ptp(h)>=5),A_fail=int(bool(bad)),
        first_bad=bad[0][0] if bad else None,first_reason=bad[0][1] if bad else '',eye_angle_fail=int(peak(a)>22+TOL),
        eye_step_fail=int(peak(np.diff(a))>9.6+TOL),last_angle_conflict=int(abs(a[-1])>22+TOL),D_feasible=int(b is not None),
        B=b,C=c,difference=(c-b if c is not None else None),positive_gap=int(different),B_limit=B[2],C_limit=C[2],B_res=B[3],C_res=C[3],
        extra_2deg=int(fits(b,2) and not fits(c,2)))
    for q,qt in [(.5,'05'),(1,'1'),(2,'2')]:
        for mode,val in [('B',b),('C',c)]:out[mode+qt]=int(fits(val,q))
    crit=any(v is not None and any(abs(v-t)<=1e-7 for t in (.5,1,2)) for v in [b,c]) or min(abs(peak(a)-22),abs(peak(np.diff(a))-9.6))<1e-7
    return out,B,C,hd,crit
