"""Read completed results only. This module is never imported by the experiment."""
from pathlib import Path
from fractions import Fraction as F
import argparse,csv,json,hashlib

def read(path):
    with open(path,encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def signature(rows,fields):
    items=sorted(tuple(r[k] for k in fields.split()) for r in rows)
    buf=json.dumps(items,separators=(',',':')).encode('ascii')
    return dict(rows=len(items),sha256=hashlib.sha256(buf).hexdigest())

def build(screen,fixed,cells,segs,columns,results,components):
    summary={}
    for name,rows,fields in [
        ('screen',screen,'key valid source_ok reasons'),
        ('fixed',fixed,'key A_fail D_feasible B2 C2'),
        ('domains',cells,'key k hard_type hard_a hard_b budget_type budget_a budget_b hard_pieces budget_pieces'),
        ('segments',segs,'key k domain n start end R0 R1 slope intercept_d path_a path_b'),
        ('columns',columns,'key d R shared angles_sha256'),
        ('selection_keys',results,'key delta'),
        ('window_optima',results,'key delta R_slope K M E_lo E_hi Ep_lo Ep_hi Ep_M_exact Ep_M_test E_M_exact E_M_test K_E_exact K_E_test M_slope_exact M_slope_test M_positive_exact M_positive_test'),
        ('component_optima',components,'key component start end delta K M R_slope E_lo E_hi Ep_lo Ep_hi')]:
        summary[name]=signature(rows,fields)
    for split,prefix in [('dev','D'),('holdout','H')]:
        w=[r for r in screen if r['key'].startswith(prefix)]
        f=[r for r in fixed if r['key'].startswith(prefix)]
        e=[r for r in results if r['key'].startswith(prefix) and F(r['delta'])==0]
        summary[split]=dict(complete=len(w),valid=sum(int(x['valid']) for x in w),
            eligible=sum(int(x['source_ok']) for x in w),fixed_scored=len(f),
            fails=sum(int(x['A_fail']) for x in f),
            repair=sum(x['A_fail']==x['B2']=='1' for x in f),
            selected=len(e),main_strict=sum(x['Ep_M_test']=='strict' for x in e),
            chosen_strict=sum(x['K_E_test']=='strict' for x in e))
    return summary

def main():
    p=argparse.ArgumentParser()
    p.add_argument('mode',choices=('ramps','public'));p.add_argument('out',type=Path)
    args=p.parse_args();d=args.out
    expected=json.loads(Path(__file__).with_name('expected.json').read_text())
    if args.mode=='ramps':
        got=[{k:v for k,v in r.items() if k in ('name','delta','M','E','R','added')} for r in read(d/'a_cases.csv')]
        target=expected['ramps']
    else:
        got=build(*(read(d/(f+'.csv')) for f in ['screen','fixed','cells','segments','columns','drift','components']))
        got['selected_order']=signature([dict(i=str(i),**r) for i,r in enumerate(read(d/'selection.csv'))],'i key rank')
        target=expected['public']
        if any(json.loads((d/'status.json').read_text())[k] for k in ('failed','missing_certificates','numerical_issues')):
            raise SystemExit('One or more checks were unresolved')
    print(json.dumps(got,indent=2))
    if got!=target:
        if isinstance(got,dict):print('Differences:',[k for k in set(got)|set(target) if got.get(k)!=target.get(k)])
        raise SystemExit('Results differ from the reference')
    print('MATCH',args.mode)
if __name__=='__main__':main()
