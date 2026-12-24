"""Reconcile nested-friction per-case audits and registered clock gate."""
import argparse, hashlib, json
from pathlib import Path
import numpy as np

PREV=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/rim-line-friction-moving-v2')
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def main():
 p=argparse.ArgumentParser();p.add_argument('--root',type=Path,required=True);p.add_argument('--audits',type=Path,nargs=4,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();r=json.loads((a.root/'result.json').read_text());prior=json.loads((PREV/'result.json').read_text());reports={};rows={}
 for path in a.audits:
  z=json.loads(path.read_text());reports[str(path)]=sha(path)
  if not z['checks']['pins'] or not z['checks']['available_cases_audited'] or len(z['cases'])!=1:raise ValueError('invalid audit '+str(path))
  name,row=next(iter(z['cases'].items()));c=r['cases'][name]
  if name in rows or not row['passed'] or not row['complete'] or row['input_sha']!=sha(a.root/(name+'.npz')) or row['input_sha']!=c['states_sha']:raise ValueError('invalid case '+name)
  rows[name]=row
 checks={'four_saved_paths':len(rows)==4,'pins':r['pins_before']==r['pins_after'] and all(sha(p)==h for p,h in r['pins_before'].items()),'no_errors':not r['errors']};results={}
 for sh in ('control','shape'):
  with np.load(a.root/f'static_{sh}.npz',allow_pickle=False) as s:
   for d in (512,1024):
    name=f'{sh}_nested_dt{d}';x=rows[name];c=r['cases'][name]
    with np.load(a.root/(name+'.npz'),allow_pickle=False) as z:matched=np.array_equal(s['vertices'],z['states'][0]) and all(np.array_equal(s[k],z[k]) for k in ('cell_faces_0','cell_faces_1','interface_faces','target_volumes'))
    full=x['accepted_dt_values']==[1/d] and x['complete'];checks['clock_reporting_'+name]=bool(full==c['gates']['clock_all'] and matched);results[name]=dict(area_change=x['area_change'],accepted_dt_values=x['accepted_dt_values'],clock_all=full,matched_static_start=matched)
  x,y=rows[f'{sh}_nested_dt512'],rows[f'{sh}_nested_dt1024'];results[sh+'_disjoint']=not bool(set(x['accepted_dt_values'])&set(y['accepted_dt_values']))
 c=prior['cases']['shape_n16_dt1024']['area_change_fraction']-prior['cases']['control_n16_dt1024']['area_change_fraction'];n=rows['shape_nested_dt1024']['area_change']-rows['control_nested_dt1024']['area_change'];fine=prior['cases']['shape_n32_dt1024']['area_change_fraction']-prior['cases']['control_n32_dt1024']['area_change_fraction'];total=fine-c
 qualified=all(c['gates']['clock_all'] for c in r['cases'].values());checks['failure_recorded']=bool((not qualified) and r['comparison']=={} and not r['complete']);desc=dict(coarse=c,nested=n,independent32=fine,total_difference=total,nested_minus_coarse=n-c,independent_minus_nested=fine-n,nested_fraction=abs(n-c)/abs(total),independent_fraction=abs(fine-n)/abs(total),qualified=False)
 out=dict(passed=bool(all(checks.values())),producer_sha256=sha(a.root/'result.json'),audit_sha256=sha(__file__),report_hashes=reports,checks=checks,paths=results,descriptive_only=desc)
 with a.output.open('x') as f:json.dump(out,f,indent=2,allow_nan=False);f.write('\n')
 print(json.dumps(checks),flush=True)
if __name__=='__main__':main()
