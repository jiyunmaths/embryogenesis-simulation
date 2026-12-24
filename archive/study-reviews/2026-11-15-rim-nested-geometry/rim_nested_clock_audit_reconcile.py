"""Reconcile the post-result nested-clock follow-up and preserved failure."""
import argparse, hashlib, json
from pathlib import Path
import numpy as np
PRIOR=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/rim-line-friction-nested-moving-v1')
BASE=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/rim-line-friction-moving-v2')
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def main():
 p=argparse.ArgumentParser();p.add_argument('--root',type=Path,required=True);p.add_argument('--audits',type=Path,nargs=2,required=True);p.add_argument('--old-audit',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();r=json.loads((a.root/'result.json').read_text());old=json.loads((PRIOR/'result.json').read_text());old_audit=json.loads(a.old_audit.read_text());base=json.loads((BASE/'result.json').read_text());rows={};reports={}
 for path in a.audits:
  z=json.loads(path.read_text());reports[str(path)]=sha(path)
  if not z['checks']['pins'] or not z['checks']['available_cases_audited'] or len(z['cases'])!=1:raise ValueError('invalid audit')
  name,row=next(iter(z['cases'].items()));case=r['cases'][name]
  if not row['passed'] or not row['complete'] or row['input_sha']!=sha(a.root/(name+'.npz')) or row['input_sha']!=case['states_sha']:raise ValueError('invalid case '+name)
  rows[name]=row
 checks={'two_new_cases':set(rows)=={'control_nested_dt2048','shape_nested_dt2048'},'pins':r['pins_before']==r['pins_after'] and all(sha(p)==h for p,h in r['pins_before'].items()),'old_failure_audited':old_audit['passed'] and old_audit['producer_sha256']==sha(PRIOR/'result.json') and not old['complete'],'no_errors':not r['errors']};cases={}
 for shape in ('control','shape'):
  oldname=f'{shape}_nested_dt1024';newname=f'{shape}_nested_dt2048';new=rows[newname];oldrow=old['cases'][oldname]
  with np.load(PRIOR/(oldname+'.npz'),allow_pickle=False) as x,np.load(a.root/(newname+'.npz'),allow_pickle=False) as y:
   same=np.array_equal(x['states'][0],y['states'][0]) and all(np.array_equal(x[k],y[k]) for k in ('cell_faces_0','cell_faces_1','interface_faces','target_volumes'))
  oldsteps=sorted(set(v['accepted_dt'] for v in oldrow['records']));newsteps=new['accepted_dt_values'];clocks=oldsteps==[1/1024] and newsteps==[1/2048];da=abs(oldrow['area_change_fraction']-new['area_change']);de=abs(oldrow['energy_loss_fraction']-new['energy_loss']);cases[shape]=dict(matched=same,clocks=clocks,old_steps=oldsteps,new_steps=newsteps,area_difference=da,energy_difference=de,branch_gate=da<=1e-5 and de<=1e-6)
  checks['matched_clock_'+shape]=bool(same and clocks and r['cases'][newname]['matched_initial'])
 nested1024=old['cases']['shape_nested_dt1024']['area_change_fraction']-old['cases']['control_nested_dt1024']['area_change_fraction'];nested2048=rows['shape_nested_dt2048']['area_change']-rows['control_nested_dt2048']['area_change'];coarse=base['cases']['shape_n16_dt1024']['area_change_fraction']-base['cases']['control_n16_dt1024']['area_change_fraction'];fine=base['cases']['shape_n32_dt1024']['area_change_fraction']-base['cases']['control_n32_dt1024']['area_change_fraction'];total=fine-coarse;smaller=min(abs(nested1024),abs(nested2048));effect=smaller>1e-6 and nested1024*nested2048>0 and abs(nested1024-nested2048)<=.5*smaller;numeric=effect and all(v['branch_gate'] for v in cases.values()) and min(abs(coarse),abs(fine),abs(nested1024),abs(nested2048))>1e-6 and abs(total)>=1e-6;producer=r['comparison']
 checks['outcome_reproduced']=bool(abs(producer['nested']['1024']-nested1024)<=1e-12 and abs(producer['nested']['2048']-nested2048)<=1e-12 and producer['time_effect']['passed']==effect and producer['passed']==numeric and r['passed']==numeric and all(abs(producer['time_branches'][s]['energy']-v['energy_difference'])<=1e-12 and abs(producer['time_branches'][s]['area']-v['area_difference'])<=1e-12 for s,v in cases.items()))
 desc=dict(coarse=coarse,nested1024=nested1024,nested2048=nested2048,independent32=fine,total_difference=total,nested_minus_coarse=nested2048-coarse,independent_minus_nested=fine-nested2048,nested_fraction=abs((nested2048-coarse)/total),independent_fraction=abs((fine-nested2048)/total),effect_gate=effect,scientific_gate=numeric)
 out=dict(passed=bool(all(checks.values())),producer_sha256=sha(a.root/'result.json'),audit_sha256=sha(__file__),report_hashes=reports,checks=checks,branches=cases,descriptive=desc)
 with a.output.open('x') as f:json.dump(out,f,indent=2,allow_nan=False);f.write('\n')
 print(json.dumps(checks),flush=True)
if __name__=='__main__':main()
