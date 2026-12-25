"""Compute minimum angular spread at fixed component-specific rates from the companion package."""
from pathlib import Path
import argparse,sys,csv,json,os
from spread import Grid, Q, solve, text, fingerprint
if not __debug__:raise RuntimeError('Assertions must be enabled')
def fixture():
 def r(x):return max(Q(0),min(Q(1),x))
 return Grid(range(6),[0,1],lambda t:4*t+r(t-3),lambda t,d:r(t-1-d)+r(t-3-d),lambda d:Q(0),1,V=4,delta=2)
def rates(path):
 out={}
 with path.open(newline='') as f:
  for r in csv.DictReader(f):
   if Q(r['delta'])!=0:continue
   idx=(r['key'],int(r['component']))
   assert idx not in out and r['exact_all']=='1'
   out[idx]=[Q(r['M']),Q(r['start']),Q(r['end']),Q(r['peak_R']),int(r['vertices']),int(r['seq'])]
 assert out
 return out
def csvfile(out,rows):
 with out.open('x',newline='') as h:
  w=csv.DictWriter(h,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def main():
 p=argparse.ArgumentParser(description=__doc__)
 p.add_argument('mode',choices=['ramp','public'])
 p.add_argument('--package',type=Path,help='Directory containing the companion reader and mesh modules')
 p.add_argument('--data',type=Path,help='The original public files')
 p.add_argument('--rates',type=Path,help='Full components.csv from the companion public command')
 p.add_argument('--out',required=True,type=Path,help='New directory')
 a=p.parse_args()
 if a.mode=='public' and not all([a.package,a.data,a.rates]):p.error('Required: --package, --data and --rates')
 if a.mode=='ramp' and any([a.package,a.data,a.rates]):p.error('The ramp requires only --out')
 a.out.mkdir(parents=True,exist_ok=False)
 if a.mode=='ramp':
  z=fixture();s,w=solve(z)
  from numeric import program
  nums=[program(z,pin=i)[0] for i in range(z.m)]
  joint=program(z)[0]
  assert all(q['ok'] for q in nums+[joint])
  assert abs(joint['objective']-float(s['W']))<=1e-7
  (a.out/'ramp.json').write_text(text(dict(proof=s,witnesses=w,individual=nums,joint=joint))+'\n')
  print('P',s['P'],'W',s['W']);return
 sys.path.insert(0,str(a.package.resolve()))
 import reader,mesh
 assert Path(reader.__file__).resolve().parent==a.package.resolve()
 assert Path(mesh.__file__).resolve().parent==a.package.resolve()
 S=rates(a.rates)
 _,_,_,selected,samples=reader.rebuild(a.data)
 rows=[];wins=[]
 with open(a.out/'paths.jsonl','x') as fh:
  for i,r in enumerate(selected):
   key=r['key'];g,h=samples[key]
   metadata,cc,_,_,_,_=reader.reconstruct((i,r,g,h))
   assert metadata['key']==key
   both=[]
   for j,segments in enumerate(cc):
    rate,start,end,peak,n,k=S.pop((key,j))
    problem=mesh.Problem(g,h,segments)
    z=Grid.public(problem,rate)
    assert i==k and z.d[0]==start and z.d[-1]==end and max(z.R)==peak and n==z.m*z.n
    summary,vectors=solve(z)
    W,P=summary['W'],summary['P'];both.append((W,P))
    rows.append(dict(key=key,component=j,start=start,end=end,S=rate,W=W,P=P,gap=W-P,row=summary['row'],time=summary['time'],solution=fingerprint(vectors['solution']),P_profile=fingerprint(vectors['rows'])))
    fh.write(text(dict(key=key,component=j,S=rate,cert=summary))+'\n')
   W=max(x for x,y in both);P=max(y for x,y in both)
   wins.append(dict(key=key,W=W,P=P,gap=W-P,any_gap=max(x-y for x,y in both),strict=int(W>P),above=int(W-P>Q(1,10000000))))
 assert not S and len(wins)==len(selected)
 csvfile(a.out/'components.csv',rows);csvfile(a.out/'windows.csv',wins)
 print('windows',len(wins),'components',len(rows),'positive difference',sum(v['strict'] for v in wins))
if __name__=='__main__':main()
