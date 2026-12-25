"""Independent direct all-pairs elimination with a slope-sorted upper hull.
The verifier receives only original Fraction samples and k, not prefix nodes or support lines."""
from fractions import Fraction as Q
import math,itertools
def direct(g,h,k,limit=2):
    scale=math.lcm(10,*(x.denominator for x in h+g))*2
    tags=[(str(i),Q(i),Q(i)) for i in range(len(g))]
    tags.extend(('m'+str(j),Q(j+k),Q(j+k+1)) for j in range(len(h)-k-1))
    tags.sort(key=lambda t:t[1]+t[2])
    def evaluate(series,t):
        if t<=0:return series[0]
        if t>=len(series)-1:return series[-1]
        return (1-t+int(t))*series[int(t)]+(t-int(t))*series[int(t)+1]
    def integer(x):
        y=x*scale
        if y.denominator!=1:raise ValueError('bad exact scale')
        return int(y)
    points=[]
    for tag,a,b in tags:
        p=integer(evaluate(g,a)-evaluate(h,a-Q(k)));q=integer(evaluate(g,b)-evaluate(h,b-Q(k)-1))
        points.append((p,q,integer(a*Q(48,5)),integer(b*Q(48,5)),int(tag not in ('0',str(len(g)-1)))))
    L=Q(0);U=Q(1);J=L;K=U;lines={0:0};count=0
    def require(a,b,where):
        nonlocal L,U,J,K
        if a<=0 and b<=0:return
        if a>0 and b>0:
            if where==0:L=Q(1);U=Q(-1)
            J=Q(1);K=Q(-1)
        elif a>0:
            x=Q(a,a-b)
            if where==0:L=max(L,x)
            J=max(J,x)
        else:
            x=Q(a,a-b)
            if where==0:U=min(U,x)
            K=min(K,x)
    def process(a,b,c):
        nonlocal count
        count+=1
        if not c:require(a,b,0);return
        if c==2:
            assert a%2==b%2==0
            a//=2;b//=2
        if a<=0 and b<=0:return
        if a>limit*scale or b>limit*scale:require(a-limit*scale,b-limit*scale,1)
        m=b-a
        if m not in lines or a>lines[m]:lines[m]=a
    for j,(p,q,t,u,c) in enumerate(points):
        process(p-22*scale,q-22*scale,c);process(-p-22*scale,-q-22*scale,c)
        for a,b,x,y,f in points[:j]:
            process(p-a-t+x,q-b-u+y,c+f)
            process(a-p-t+x,b-q-u+y,c+f)
    hard=(L,U) if L<=U else None
    budget=(J,K) if J<=K else None
    hull=[]
    for m,p in sorted(lines.items()):
        while hull:
            start,a,b=hull[-1]
            u=Q(a-p,m-b)
            if start is None or start<u:break
            hull.pop()
        hull.append((u if hull else None,p,m))
    def trim(domain):
        if domain is None:return []
        a,b=domain
        if a==b:return [(a,b,max((p+m*a)/scale for m,p in lines.items()),None)]
        out=[]
        for i,(begin,x,m) in enumerate(hull):
            l=max(a,begin) if begin!=None else a
            r=min(b,hull[i+1][0]) if i<len(hull)-1 else b
            if r>l:out.append((l,r,Q(x,scale),Q(m,scale)))
        return out
    return hard,budget,trim(hard),trim(budget),count
def match(arcs,exact,scale):
    if len(arcs)!=len(exact):return False
    for (a,b,(x,m,_)),(l,r,Q0,Q1) in zip(arcs,exact):
        if (a,b)!=(l,r):return False
        if a==b:
            if (x+a*m)/scale!=Q0:return False
        elif (Q(x,scale),Q(m,scale))!=(Q0,Q1):return False
    return True
