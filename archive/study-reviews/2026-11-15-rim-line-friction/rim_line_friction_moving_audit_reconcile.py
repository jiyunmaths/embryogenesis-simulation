"""Reconcile individual independent moving-friction audits and both panels."""
import argparse, hashlib, json
from pathlib import Path
import numpy as np

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def main():
 p=argparse.ArgumentParser();p.add_argument('--root',type=Path,required=True);p.add_argument('--audits',type=Path,nargs=12,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();src=json.loads((a.root/'result.json').read_text());rows={};reports={}
 for pth in a.audits:
  r=json.loads(pth.read_text());reports[str(pth)]=sha(pth)
  if not r['checks']['pins'] or not r['checks']['available_cases_audited'] or len(r['cases'])!=1:raise ValueError('invalid audit '+str(pth))
  name,row=next(iter(r['cases'].items()));case=src['cases'][name]
  if name in rows or not row['passed'] or not row['complete'] or row['input_sha']!=sha(a.root/(name+'.npz')) or row['input_sha']!=case['states_sha']:raise ValueError('invalid case '+name)
  rows[name]=row
 caps={16:(512,1024),32:(512,1024),64:(4096,8192)};checks={'all_12':len(rows)==12,'pins':src['pins_before']==src['pins_after'] and all(sha(p)==h for p,h in src['pins_before'].items()),'no_errors':not src['errors']};outcomes={}
 baseline_base=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
 for n,ds in caps.items():
  folder=baseline_base/('rim-n64-separated-clock-v1' if n==64 else 'rim-cap-shape-volume-v1')
  for shape in ('control','shape'):
   for d in ds:
    name=f'{shape}_n{n}_dt{d}'
    with np.load(a.root/(name+'.npz'),allow_pickle=False) as x, np.load(folder/(name+'.npz'),allow_pickle=False) as y:
     checks['matched_start_'+name]=bool(np.array_equal(x['states'][0],y['states'][0]) and all(np.array_equal(x[k],y[k]) for k in ('cell_faces_0','cell_faces_1','interface_faces','target_volumes')))
 for panel in ('comparison','baseline_comparison'):
  old=panel=='baseline_comparison';source=src['baseline_cases'] if old else src['cases']; producer=src[panel];branches={}; effects={}
  def get(shape,n,d):
   name=f'{shape}_n{n}_dt{d}'
   if old:
    c=source[name];return {'area':c['area_change_fraction'],'energy':c['energy_loss_fraction'],'steps':sorted(set(z['accepted_dt'] for z in c['records'])),'valid':all(c['gates'].values())}
   c=rows[name];return {'area':c['area_change'],'energy':c['energy_loss'],'steps':c['accepted_dt_values'],'valid':c['passed'] and c['complete']}
  for n,(coarse,fine) in caps.items():
   for d in (coarse,fine):effects[f'{n}_{d}']=get('shape',n,d)['area']-get('control',n,d)['area']
   for shape in ('control','shape'):
    x,y=get(shape,n,coarse),get(shape,n,fine);da=abs(x['area']-y['area']);de=abs(x['energy']-y['energy']);clock=x['valid'] and y['valid'] and x['steps']==[1/coarse] and y['steps']==[1/fine];branches[f'time_{shape}_{n}']={'clock':clock,'passed':clock and da<=1e-5 and de<=1e-6,'area':da,'energy':de}
  for n1,n2 in ((16,32),(32,64)):
   for i in (0,1):
    for shape in ('control','shape'):
     x,y=get(shape,n1,caps[n1][i]),get(shape,n2,caps[n2][i]);da=abs(x['area']-y['area']);de=abs(x['energy']-y['energy']);branches[f'mesh_{shape}_{n1}_{n2}_{i}']={'passed':x['valid'] and y['valid'] and da<=2e-4 and de<=1e-5,'area':da,'energy':de}
  allmatch=set(effects)==set(producer['effects']) and set(branches)==set(producer['branches'])
  allmatch &= all(abs(v-producer['effects'][k])<=1e-12 for k,v in effects.items())
  for k,v in branches.items():
   q=producer['branches'][k];allmatch &= bool(v['passed']==q['passed'] and abs(v['area']-q['area_difference'])<=1e-12 and abs(v['energy']-q['energy_difference'])<=1e-12)
   if 'clock' in v:allmatch &= v['clock']==q['clock_passed']
  pairs={}
  for k,q in producer['effect_pairs'].items():
   a1=k.split('_')
   if a1[0]=='time':n=int(a1[1]);x,y=(effects[f'{n}_{d}'] for d in caps[n]);meshes=[n]
   else:n1,n2,i=map(int,a1[1:]);x,y=effects[f'{n1}_{caps[n1][i]}'],effects[f'{n2}_{caps[n2][i]}'];meshes=[n1,n2]
   smaller=min(abs(x),abs(y));raw=smaller>1e-6 and x*y>0 and abs(x-y)<=.5*smaller;qualified=raw and all(branches[f'time_{sh}_{n}']['passed'] for n in meshes for sh in ('control','shape'));clock=all(branches[f'time_{sh}_{n}']['clock'] for n in meshes for sh in ('control','shape'))
   allmatch &= bool(abs(x-q['a'])<=1e-12 and abs(y-q['b'])<=1e-12 and raw==q['passed'] and qualified==q['qualified_passed'] and clock==q['clock_evaluable']);pairs[k]=dict(a=x,b=y,raw=raw,qualified=qualified,clock_evaluable=clock)
  aggregate=len(effects)==6 and len(pairs)==7 and len(branches)==14 and all(p['raw'] for p in pairs.values()) and all(b['passed'] for b in branches.values());allmatch &= aggregate==producer['passed'];checks[panel+'_reproduced']=bool(allmatch);outcomes[panel]=dict(effects=effects,branches=branches,pairs=pairs,aggregate=aggregate)
 out=dict(producer_sha256=sha(a.root/'result.json'),audit_sha256=sha(__file__),reports=reports,checks=checks,outcomes=outcomes)
 with a.output.open('x') as f:json.dump(out,f,indent=2,allow_nan=False);f.write('\n')
 print(json.dumps(checks),flush=True)
if __name__=='__main__':main()
