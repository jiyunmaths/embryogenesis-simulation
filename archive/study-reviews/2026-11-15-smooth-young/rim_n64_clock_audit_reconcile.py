"""Reconcile eight separately archived per-case audits with the final run."""
import argparse, hashlib, json
from pathlib import Path
import numpy as np

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def main():
 p=argparse.ArgumentParser();p.add_argument('--root',type=Path,required=True);p.add_argument('--audits',type=Path,nargs=8,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();r=json.loads((a.root/'result.json').read_text());cases={};pins={}
 for path in a.audits:
  z=json.loads(path.read_text());pins[str(path)]=sha(path)
  if not z['checks']['pins'] or not z['checks']['available_cases_audited'] or len(z['cases'])!=1:raise ValueError('invalid single-case audit '+str(path))
  name,row=next(iter(z['cases'].items()))
  if name in cases or not row['passed'] or not row['complete']:raise ValueError('duplicate/invalid case '+name)
  npz=a.root/(name+'.npz');entry=r['cases'][name]
  if sha(npz)!=entry['states_sha'] or len(entry['records'])!=row['steps'] or sorted(set(float(x['accepted_dt']) for x in entry['records']))!=row['accepted_dt_values']:raise ValueError('final artifact mismatch '+name)
  cases[name]=row
 shapes=('control','shape','volume','combined');dens=(4096,8192);checks={'all_eight':len(cases)==8 and all(f'{s}_n64_dt{d}' in cases for s in shapes for d in dens),'source_pins':all(sha(p)==h for p,h in r['pins'].items()),'upstream_producer_pins_unchanged':r['pins_unchanged'],'no_errors':not r['errors']};branches={}
 for sh in shapes:
  x,y=(cases[f'{sh}_n64_dt{d}'] for d in dens);branch=r['comparisons']['branches'][sh];aset=set(x['accepted_dt_values']);bset=set(y['accepted_dt_values']);distinct=aset=={1/4096} and bset=={1/8192} and not(aset&bset)
  area=abs(x['area_change']-y['area_change']);energy=abs(x['energy_loss']-y['energy_loss']);
  checks['branch_'+sh]=bool(distinct==branch['disjoint_full_step_passed'] and abs(area-branch['area_difference'])<=1e-12 and abs(energy-branch['energy_difference'])<=1e-12)
  branches[sh]=dict(distinct=distinct,area_difference=area,energy_difference=energy)
 effects={}
 for d in dens:
  y=[cases[f'{sh}_n64_dt{d}']['area_change'] for sh in shapes]
  effects[str(d)]={'shape':y[1]-y[0],'volume':y[2]-y[0],'combined':y[3]-y[0],'interaction':y[3]-y[1]-y[2]+y[0]}
 for k in effects['4096']:
  x,y=effects['4096'][k],effects['8192'][k];m=min(abs(x),abs(y));passed=m>1e-6 and x*y>0 and abs(x-y)<=.5*m;q=r['comparisons']['effect_pairs'][k];evaluable=all(v['distinct'] for v in branches.values())
  checks['effect_'+k]=bool(abs(x-q['a'])<1e-12 and abs(y-q['b'])<1e-12 and passed==q['passed'] and evaluable==q['clock_evaluable'] and (passed and evaluable)==q['qualified_passed'])
 out=dict(producer_sha256=sha(a.root/'result.json'),audit_sha256=sha(__file__),audit_hashes=pins,checks=checks,cases=cases,branches=branches,effects=effects)
 with a.output.open('x') as f:json.dump(out,f,indent=2,allow_nan=False);f.write('\n')
 print(json.dumps(checks),flush=True)
if __name__=='__main__':main()
