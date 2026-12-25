"""Independent physical checks, using no edge generator or optimizer."""
from common import *

def scan(z,x):
    m,n=z.m,z.n
    assert len(x)==m and all(len(row)==n for row in x)
    S=W=F(0); local=F(0); speed=F(0)
    peaks=[F(0)]*n
    for i,row in enumerate(x):
        W=max(W,max(row)-min(row))
        for j,v in enumerate(row):
            assert isinstance(v,F)
            y=v-z.h[i][j]
            local=max(local,abs(y))
            error=abs(v-z.g[i]);peaks[j]=max(peaks[j],error)
            if i==0 or i==m-1:assert error==0
            assert error<=z.r[j] and abs(y)<=22
            if i:
                dt=z.t[i]-z.t[i-1]
                delta=y-(x[i-1][j]-z.h[i-1][j])
                assert -F(48,5)*dt<=delta<=F(48,5)*dt
                speed=max(speed,abs(delta)/dt)
            if j:
                S=max(S,abs(v-row[j-1])/(z.d[j]-z.d[j-1]))
    assert peaks==z.r
    stable=S<=z.s and W<=z.w
    assert S>=z.s and (S>z.s or W>=z.w)
    assert not stable or (S==z.s and W==z.w)
    return dict(S=S,W=W,max_eye=local,max_speed=speed,stable=int(stable))

def step(z,x):
    idx={a:j for j,a in enumerate(z.d)}
    starts=[a for a in z.d if a+1<=z.d[-1]]
    ends=[a for a in z.d if a-1>=z.d[0]]
    assert [a+1 for a in starts]==ends
    if not starts:
        assert z.d[-1]-z.d[0]<1
        return None,0
    # The shift maps each eligible cell and its positive diagonal to a cell
    # of the same triangulation. Extremes are attained at vertices.
    pairs=[(idx[a],idx[b]) for a,b in zip(starts,ends)]
    assert starts[0]==z.d[0] and ends[-1]==z.d[-1]
    assert all(u+1==i and v+1==j for (u,v),(i,j) in pairwise(pairs))
    return max(abs(row[i]-row[j]) for row in x for i,j in pairs),len(pairs)

def measure(z,x):
    a=scan(z,x)
    G,pairs=step(z,x)
    if G is not None:assert G<=min(a["S"],a["W"])
    # Target error is affine on each triangle. Integrate squared error
    # by its symmetric vertex moment and a second, midpoint formula.
    delta=[[v-q for v,q in zip(row,base)] for row,base in zip(x,z.q)]
    diff=[[v-g for v in row] for row,g in zip(x,z.g)]
    eta=max(map(abs,flatten(delta)))
    area=integ=obj=F(0)
    for i,(l,h) in enumerate(pairwise(z.t)):
        for j,(u,v) in enumerate(pairwise(z.d)):
            part=(h-l)*(v-u)/2
            for b in [(i,j+1),(i+1,j)]:
                a0,a1,a2=((i,j),b,(i+1,j+1))
                area+=part
                if eta:
                    obj+=part*sum(delta[p][q]**2 for p,q in (a0,a1,a2))/3
                if max(z.r):
                    s,t,r=[diff[p][q] for p,q in (a0,a1,a2)]
                    f=(s*s+t*t+r*r+s*t+s*r+t*r)/6
                    assert f==((s+t)**2+(t+r)**2+(s+r)**2)/12
                    integ+=part*f
    assert area==25*(z.d[-1]-z.d[0])>0 and 0<=obj<=eta**2*area
    assert 0<=integ<=max(z.r)**2*area
    return dict(**a,eta=eta,G=G,G_pairs=pairs,area=area,integral=integ,objective=obj,
                solution_sha256=fp(x),unchanged=int(not eta))
