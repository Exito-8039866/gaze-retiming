"""Create frozen original numerical fixtures. No solver imported."""
from pathlib import Path
from random import Random
from decimal import Decimal
from fractions import Fraction as F
import json,hashlib
SEED=122344
def text(v):
    if isinstance(v,str):return v
    if isinstance(v,int):return str(v)
    return format(v,'f')
def signature(raw):
    rows=raw.strip().splitlines()[1:]
    z=[[str(F(x)) for x in line.split(',')] for line in rows]
    return hashlib.sha256(json.dumps(z,separators=(',',':')).encode()).hexdigest()
def make():
    cases=[]
    def add(name,rows,a,b,A,V,B,source='fixed',example=-1):
        csv='time_ms,head_deg,target_deg,pin\n'+''.join(','.join(map(text,row))+'\n' for row in rows)
        cfg=dict(zip(['a','b','A','V','B'],map(text,[a,b,A,V,B])))
        for v in [*cfg.values(),*[x for row in rows for x in row]]:
            assert 10**9%F(str(v)).denominator==0
        cases.append(dict(id=name,source=source,example=example,raw=csv,cfg=cfg,trajectory=signature(csv)))
    turn=[(0,0,0,1),(40,0,0,0),(80,'-2.4',0,0),(120,'-2.4','9.6',0),(160,'-2.4','19.2',0),(1000,'-2.4','19.2',1)]
    for label,budget in [('11','1.1'),('12','1.2'),('20','2'),('24','2.4')]:
        add('turn_'+label,turn,40,80,22,240,budget,'builtin',0)
    add('gap',[(0,0,0,0),(40,24,0,0),(80,0,0,1),(160,0,0,0)],0,80,22,720,2,'builtin',1)
    add('lock',[(0,-6,0,1),(80,-6,0,0),(160,2,0,0),(240,8,0,0),(360,8,0,1)],0,60,22,240,0,'builtin',2)
    add('irregular',[(0,'-0.3',0,0),('13.125',1,'0.7',0),('77.3125',-1,2,1),('157.50001',3,1,0)],'-9.375','27.125',10,'280.0123','1.75')
    add('negative',[(0,-3,0,1),(60,0,5,0),(105,4,7,1),(200,2,8,0)],'-91.25','-5.625',11,250,1)
    add('singleton',[(0,0,1,0),('12.7',1,4,0),('70.399',4,1,0)],'6.281','6.281',2,260,2)
    add('flat_speed',[(0,1,0,0),(50,1,8,0),(140,1,0,0)],-20,45,10,0,4)
    add('zero_range',[(0,-1,-1,1),(80,1,1,0),(100,2,2,1)],0,0,0,0,0)
    add('range_conflict',[(0,0,0,0),(50,5,0,0),(120,5,0,0)],0,60,0,200,6)
    add('slope_conflict',[(0,0,0,0),(60,9,0,0),(120,0,0,0)],0,5,50,40,40)
    add('inner_pin',[(0,3,0,0),(18,1,1,1),(57,-1,4,0),(96,-2,0,0)],-8,14,6,260,2)
    add('speed_pin',[(0,0,0,1),(51,0,8,1),(119,0,1,0)],0,100,22,10,100)
    add('angle_pin',[(0,0,4,1),(180,1,3,0)],0,0,3,100,100)
    add('offgrid',[(0,1,0,1),('31.0005',2,0,0),('92.109',-1,0,0),(212,2,0,1)],'7.000000001','18.115',20,240,0)
    add('left_extension',[(0,-1,0,0),(23,4,0,0),(75,7,2,1)],80,120,8,200,0)
    add('right_extension',[(0,-2,0,0),(30,6,1,0),(60,2,2,0)],-160,-75,5,100,0)
    add('mixed_extensions',[(0,2,1,0),(30,-1,1,0),(70,1,1,1)],-100,150,9,300,0)
    add('decimal_pin',[(0,'0.000000001',0,0),('15.7259032',2,1,1),('31.755',1,5,0)],'-2.222222222','4.135006573',9,350,'1.333333333')
    add('tight_speed',[(0,0,0,0),(13,2,3,0),(41,1,0,0)],'3.1','3.1',8,10,3)
    rng=Random(SEED)
    def scale(n):return format(Decimal(n)/Decimal(1000),'f')
    for k in range(96):
        mode=k%4;n=rng.randint(3,6);t=0;rows=[]
        head=[3000,14000,5000,1800][mode];target=[3500,12000,12000,4500][mode]
        for i in range(n):
            if i:t+=rng.randint(11001,83003)
            pin=int(rng.randrange(8)<[1,2,0,1][mode])
            rows.append((scale(t),scale(rng.randint(-head,head)),scale(rng.randint(-target,target)),pin))
        a=rng.randint(-66000,32000);b=a+(0 if k%12==0 else rng.randint(1001,89001))
        A=rng.choice([[7,12],[1,4,12],[4,12,16],[6,9]][mode])
        V=rng.choice([[350,600],[0,45,180],[80,160,400],[100,140,250]][mode])
        B=rng.choice([[0,1,3],[1,2,8],[1,4,12],[0,2,5]][mode])
        if k in (17,57):A=0
        add('r%03d'%(k+1),rows,scale(a),scale(b),A,V,B,'generated')
    assert len({c['id'] for c in cases})==len(cases)
    return dict(seed=SEED,generated=96,settings=len(cases),trajectories=len({c['trajectory'] for c in cases}),cases=cases)
if __name__=='__main__':
    a=make()
    with open('cases.json','x',encoding='utf8',newline='') as f:json.dump(a,f,sort_keys=True,indent=2);f.write('\n')
    print({k:v for k,v in a.items() if k!='cases'})
