"""Fixed-domain analytic budget region. All rational inputs are in grid units."""
from fractions import Fraction as Q
from collections import deque
from itertools import pairwise, product
from records import fingerprint

ZERO = Q(0)
V = Q(48,5)
A = Q(22)
PAIRS = tuple(product(range(3), repeat=2))


class Grid:
    def __init__(self, t, d, g, h, r):
        self.t, self.d, self.g, self.r = (list(map(Q, a)) for a in (t, d, g, r))
        self.h = [list(map(Q, row)) for row in h]
        self.m, self.n = len(t), len(d)
        assert self.m == len(g) == len(h) >= 2 and self.n == len(r)
        assert all(len(row) == self.n for row in h)
        assert all(b>a for axis in (self.t, self.d) for a,b in pairwise(axis))
        assert all(v>=0 for v in self.r)
        self.dt = [b-a for a,b in pairwise(self.t)]
        self.dd = [b-a for a,b in pairwise(self.d)]
        self.dv = [V*v for v in self.dt]
        self.moves = [[b-a for a,b in zip(x,y)] for x,y in pairwise(self.h)]
        self.room = min(2*c-max(row)+min(row) for c,row in zip(self.dv,self.moves)) if self.n else None

    def at(self):
        return product(range(self.m), range(self.n))

    def time_cost(self, i, k, j):
        return self.dv[min(i,k)] + self.h[k][j] - self.h[i][j]

    def boxes(self):
        lo = [[[] for _ in self.t] for _ in range(3)]
        hi = [[[] for _ in self.t] for _ in range(3)]
        for i,j in self.at():
            h, g, r = self.h[i][j], self.g[i], self.r[j]
            hard_lo, hard_hi = h-A, h+A
            if i in (0,self.m-1):
                hard_lo, hard_hi = max(hard_lo,g), min(hard_hi,g)
            for k,(l,u) in enumerate(((hard_lo,hard_hi),(g,g),(g-r,g+r))):
                lo[k][i].append(l)
                hi[k][i].append(u)
        return lo,hi

    def raw(self):
        return dict(t=self.t,d=self.d,g=self.g,h=self.h,r=self.r)


def scan(z, source, S, W):
    """Exact upper labels and tight predecessor chains from one family of boxes."""
    assert z.room >= 0 and min(S,W) >= 0
    rate = [S * gap for gap in z.dd]

    def sweep(step):
        labels = [None] * z.m
        order = range(z.m) if step == 1 else range(z.m-1,-1,-1)
        for i in order:
            row = [(cost, None, i, j, "point") for j,cost in enumerate(source[i])]
            prev = i-step
            if 0 <= prev < z.m:
                for j, parent in enumerate(labels[prev]):
                    val = parent[0] + z.time_cost(prev, i, j)
                    if val < row[j][0]:
                        row[j] = (val, parent, i, j, "time")
            base = min(row, key=lambda v:v[0])
            for s in (1,-1):
                for j in (range(1,z.n) if s==1 else range(z.n-2,-1,-1)):
                    pred = row[j-s]
                    val = pred[0] + rate[min(j,j-s)]
                    if val < row[j][0]:
                        row[j] = (val,pred,i,j,"rate")
            limit = base[0]+W
            for j,item in enumerate(row):
                if limit < item[0]:
                    row[j] = (limit,base,i,j,"width")
            labels[i] = row
        return labels

    f, b = sweep(1), sweep(-1)
    return [[x if x[0] <= y[0] else y for x,y in zip(l,r)] for l,r in zip(f,b)]


def path_to(label):
    steps = []
    while label is not None:
        steps.append(list(label[2:]))
        label = label[1]
    return steps[::-1]


def path_bound(z,S,W,start,end,path):
    i,j,op = path[0]
    assert op == "point" and 0<=i<z.m and 0<=j<z.n
    val = start[i][j]
    for a,b,kind in path[1:]:
        assert 0<=a<z.m and 0<=b<z.n
        if kind == "time":
            assert abs(a-i)==1 and b==j
            val += V*abs(z.t[a]-z.t[i])+z.h[a][b]-z.h[i][j]
        elif kind == "rate":
            assert a==i and abs(b-j)==1
            val += S*abs(z.d[b]-z.d[j])
        else:
            assert kind=="width" and a==i and b!=j
            val += W
        i,j=a,b
    return end[i][j]-val


def edge_check(z, x, S, W):
    """Compute actual edge magnitudes directly, independent of the sweeps."""
    assert len(x) == z.m and all(len(row)==z.n for row in x)
    speed = rate = spread = ZERO
    for i,row in enumerate(x):
        spread = max(spread, max(row)-min(row))
        for j,v in enumerate(row):
            if j:
                rate = max(rate, abs(v-row[j-1])/(z.d[j]-z.d[j-1]))
            if i:
                delta = (v-z.h[i][j])-(x[i-1][j]-z.h[i-1][j])
                speed = max(speed,abs(delta)/(z.t[i]-z.t[i-1]))
    assert speed<=V and rate<=S and spread<=W
    return dict(eye_speed=speed,rate=rate,width=spread)


def prove_envelope(z,U,upper,S,W):
    """Check every directed inequality and reachability from tight source bounds."""
    edge_check(z,U,S,W)
    seen=set()
    for i,j in z.at():
        assert U[i][j] <= upper[i][j]
        if U[i][j] == upper[i][j]:
            seen.add((i,j))
    queue=deque(seen)
    expanded=set()

    def add(a,b):
        if (a,b) not in seen:
            seen.add((a,b))
            queue.append((a,b))

    while queue:
        i,j=queue.popleft()
        v=U[i][j]
        for a in (i-1,i+1):
            if 0<=a<z.m and U[a][j]-v == V*abs(z.t[a]-z.t[i])+z.h[a][j]-z.h[i][j]:
                add(a,j)
        for b in (j-1,j+1):
            if 0<=b<z.n and U[i][b]-v == S*abs(z.d[b]-z.d[j]):
                add(i,b)
        if i not in expanded and v==min(U[i]):
            expanded.add(i)
            for b,u in enumerate(U[i]):
                if u-v == W:
                    add(i,b)
    assert len(seen)==z.m*z.n


def budget_values(D):
    b = max(ZERO,D["01"],D["10"],D["11"]/2)
    e = max(ZERO,D["02"],D["20"],D["22"]/2)
    c = max(ZERO,D["12"],D["21"])
    return dict(b=b, e=e, c=c, q=max(ZERO,c-b-e), sum_min=max(c,b+e),
                B2_status="ok" if b<=2 else "infeasible",
                delta2=max(e,c-2) if b<=2 else None)


def witness(U, B, delta):
    return [[min(a,b+B,c+delta) for a,b,c in zip(*rows,strict=True)]
            for rows in zip(*U,strict=True)]


def prove_witness(z,S,W,B,delta,x):
    out=edge_check(z,x,S,W)
    assert B>=0 and delta>=0
    peak = excess = eye = ZERO
    for i,j in z.at():
        error=abs(x[i][j]-z.g[i])
        angle=abs(x[i][j]-z.h[i][j])
        assert error<=B and error<=z.r[j]+delta and angle<=A
        if i==0 or i==z.m-1:
            assert error==0
        peak=max(peak,error)
        excess=max(excess,error-z.r[j])
        eye=max(eye,angle)
    out.update(B=B,delta=delta,peak=peak,excess=excess,max_eye=eye,sha256=fingerprint(x))
    return out


def frontier(values):
    b,e,c=values["b"],values["e"],values["c"]
    pairs={"min_B":(b,max(e,c-b)),"min_delta":(max(b,c-e),e)}
    if values["B2_status"]=="ok":
        pairs["cap2"]=(Q(2),values["delta2"])
    return pairs


def analyse(z,S,W):
    S,W=Q(S),Q(W)
    assert min(S,W)>=0
    result=dict(S=S,W=W,room=z.room,status="ok")
    if not z.n:
        return dict(result,status="empty"),{}
    lo,hi=z.boxes()
    for i,j in z.at():
        if lo[0][i][j]>hi[0][i][j]:
            return dict(result,status="lock_conflict",vertex=[i,j]),{}
    if z.room<0:
        return dict(result,status="unresolved_condition"),{}
    if max(z.r)==0:
        x=[[v]*z.n for v in z.g]
        check=prove_witness(z,S,W,ZERO,ZERO,x)
        D={str(k)+str(l):ZERO for k,l in PAIRS}
        paths={name:[[0,0,"point"]] for name in D}
        for k,l in PAIRS:
            assert lo[l][0][0]==hi[k][0][0]==z.g[0]
        result.update(budget_values(D),identity=True,D=D,paths=paths,
                      witnesses={"min_B":check,"min_delta":check,
                                 "cap2":prove_witness(z,S,W,Q(2),ZERO,x)})
        return result,dict(identity=x)
    paths,D,U={},{},[]
    for k in range(3):
        labels=scan(z,hi[k],S,W)
        upper=[[v[0] for v in row] for row in labels]
        prove_envelope(z,upper,hi[k],S,W)
        U.append(upper)
        for l in range(3):
            a,b=max(z.at(),key=lambda ij:lo[l][ij[0]][ij[1]]-upper[ij[0]][ij[1]])
            key=str(k)+str(l)
            D[key]=lo[l][a][b]-upper[a][b]
            paths[key]=path_to(labels[a][b])
            assert path_bound(z,S,W,hi[k],lo[l],paths[key])==D[key]
    result.update(identity=False,D=D,paths=paths,upper_sha256=fingerprint(U))
    if D["00"]>0:
        return dict(result,status="hard_infeasible"),dict(U=U)
    values=budget_values(D)
    result.update(values)
    witnesses={}
    report={}
    for name,(B,delta) in frontier(values).items():
        x=witness(U,B,delta)
        report[name]=prove_witness(z,S,W,B,delta,x)
        witnesses[name]=x
    assert report["min_B"]["peak"]==values["b"]
    assert report["min_delta"]["excess"]==values["e"]
    if "cap2" in report:
        assert report["cap2"]["excess"]==values["delta2"]
    result["witnesses"]=report
    return result,dict(U=U,X=witnesses)
