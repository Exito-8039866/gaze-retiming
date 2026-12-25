"""Path construction and continuous segment certification, no numerical tolerance."""
from pointwise import *
def frame(nodes,D,v,u,r):
    x=u.numerator;y=u.denominator;s=D*y
    b=integer(r*s);arr=[];mapping=[];ids={}
    for tag,c,i,h,p,m in nodes:
        t=i*y+x*h;f=p*y+m*x
        if arr and t==arr[-1][0]:
            assert arr[-1][1]==f
            arr[-1]=(t,f,min(arr[-1][2],c))
        else:arr.append((t,f,c))
        ids[tag]=(f,c);mapping.append(len(arr)-1)
    assert arr[0][0]==0 and arr[-1][0]==25*y and arr[0][2]==arr[-1][2]==0
    assert all(x[0]<z[0] for x,z in itertools.pairwise(arr))
    return dict(nodes=arr,mapping=mapping,labels=ids,s=s,y=y,R=b,u=u,r=r,v=v,D=D)
def path(fr):
    s=fr['s'];R=fr['R'];v=fr['v']
    box=[]
    for t,f,c in fr['nodes']:
        a=max(-22*s,f-R*c);b=min(22*s,f+R*c)
        if box:
            h=v*(t-box[-1][0]);a=max(a,box[-1][2]-h);b=min(b,box[-1][3]+h)
        assert a<=b
        box.append((t,f,a,b))
    z=[]
    for t,f,a,b in reversed(box):
        if z:
            h=v*(z[-1][0]-t);a=max(a,z[-1][1]-h);b=min(b,z[-1][1]+h)
        assert a<=b
        z.append((t,max(a,min(b,f))))
    return [x for t,x in reversed(z)]
def validate(fr,z):
    s=fr['s'];R=fr['R'];v=fr['v']
    assert len(z)==len(fr['nodes'])
    peak=0;ang=0;low=None;active=0;locked=0
    for j,((t,f,c),x) in enumerate(zip(fr['nodes'],z)):
        assert abs(x)<=22*s and abs(x-f)<=R*c and abs(x-f)<=2*s
        if not c:assert x==f;locked+=1
        peak=max(peak,abs(x-f));ang=max(ang,abs(x))
        if abs(x-f)==R:active+=1
        if j:
            slack=v*(t-prev_t)-abs(x-z[j-1]);assert slack>=0
            low=slack if low is None else min(low,slack)
        prev_t=t
    assert locked==2 and peak==R
    return dict(peak=F(peak,s),angle=F(ang,s),min_travel_slack=F(low,s),tight_cost=active,locks=locked,distinct=len(z))
def support(fr,L):
    """Evaluate the tagged lower bound directly at the endpoint."""
    b,m,w=L;P=fr['labels'];x=fr['u'].numerator;y=fr['y']
    q=fr['R'];v=fr['v'];D=fr['D']
    assert q==b*y+m*x
    if w=='zero':assert q==0;return
    parts=w.split(':');sig=int(parts[-1])
    if parts[0]=='angle':
        f,c=P[parts[1]];assert c and sig*f-22*fr['s']==c*q
    else:
        j,i=parts[1:3];a,c=P[i];z,e=P[j];assert c+e
        ids=list(P);dt=fr['nodes'][fr['mapping'][ids.index(i)]][0]-fr['nodes'][fr['mapping'][ids.index(j)]][0]
        assert dt>=0 and sig*(a-z)-v*dt==(c+e)*q
