"""Independent four-row checks before the measured set is mounted."""
from fractions import Fraction as F
from graph import solve,flow
from records import dump,seal
from pathlib import Path
def row(lo,hi,q):
    n=len(lo)
    return n,list(map(F,lo)),list(map(F,hi)),[],list(map(F,q)),[(i,i+1) for i in range(n-1)]
def main(path):
    a=row([0,0,2],[0,2,2],[0,0,2])
    b=row([0,0,0],[0,0,0],[1,1,1])
    c=row([0,0],[2,2],[0,2])
    d=row([0,2,2],[0,2,2],[0,2,2])
    joined=(6,a[1]+b[1],a[2]+b[2],[],a[4]+b[4],a[5]+[(3,4),(4,5)])
    output=[]
    for i,(models,e0,truth) in enumerate([([a],0,(2,1,1)),([joined],1,(1,1,1)),([c],0,(2,0,1)),([a,d],0,(2,2,0))],1):
        values,steps=flow(models,F(e0))
        assert values==truth
        output.append(dict(example=i,e0=e0,values=values,certificates=[[p for p,x in grp] for grp in steps]))
    # Pointwise algebra on the full pieces is in the accompanying note.
    for e in map(F,['0','1/4','1/2','3/4','1','3/2','2']):
        assert solve(a,'minimum',e)[0]['value']==max(2-e,1)
        assert solve(c,'minimum',e)[0]['value']==max(2-2*e,0)
    assert solve(a,'radius',F(1))[0]['value']==1
    assert solve(a,'radius',F(2))[0]['value']==0
    path.mkdir()
    dump(path/'cases.json',output);seal(path)
    print('Four exact checks passed', [z['values'] for z in output])
if __name__=='__main__':main(Path('../work/toy'))
