"""Saved-frame audit of moving contact-rim friction trajectories."""
import argparse, hashlib, json
from fractions import Fraction
from pathlib import Path
import numpy as np
from benchmarks.rim_young_independent_audit import calc
from benchmarks.rim_graded_subdivision import audit, quality
from embryo.vertex_doublet import signed_volume_gradient

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def area(x,f):
 t=x[f];return float(np.linalg.norm(np.cross(t[:,1]-t[:,0],t[:,2]-t[:,0]),axis=1).sum()/2)
def boundary(f):
 e=np.sort(np.concatenate([f[:,[0,1]],f[:,[1,2]],f[:,[2,0]]]),axis=1);u,c=np.unique(e,axis=0,return_counts=True)
 if np.any(c>2):raise ValueError('nonmanifold')
 return u[c==1]
def fields(x,cells,ii,gradient,ell):
 ikeys={tuple(sorted(map(int,f))) for f in ii};free=[np.asarray([f for f in c if tuple(sorted(map(int,f))) not in ikeys],int) for c in cells];physical=np.vstack((*free,ii));t=x[physical];areas=np.linalg.norm(np.cross(t[:,1]-t[:,0],t[:,2]-t[:,0]),axis=1)/2;mw=np.zeros(len(x));np.add.at(mw,physical.ravel(),np.repeat(areas/3,3));edges=boundary(ii);length=np.linalg.norm(x[edges[:,0]]-x[edges[:,1]],axis=1);line=np.zeros(len(x));np.add.at(line,edges.ravel(),np.repeat(length/2,2));metric=mw+ell*line;vg=np.array([signed_volume_gradient(x,f)[1] for f in cells]);inv=1/metric[:,None];p=np.linalg.solve(np.einsum('kij,lij->kl',vg,vg*inv[None,:,:]),np.einsum('kij,ij->k',vg,gradient*inv));force=-gradient+np.einsum('k,kij->ij',p,vg);vel=.05*force*inv;diss=metric*np.sum(vel**2,axis=1)/.05
 return dict(gradient=gradient,volume_gradients=vg,area_weights=mw,line_weights=line,metric_weights=metric,multipliers=p,constrained_force=force,velocity=vel,nodal_dissipation=diss)
def main():
 p=argparse.ArgumentParser();p.add_argument('--root',type=Path,required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--case');a=p.parse_args();final=a.root/'result.json';source=final if final.exists() else a.root/'progress.json';raw=source.read_bytes();src=json.loads(raw);checks={'pins':all(sha(p)==h for p,h in src['pins_before'].items())};rows={}
 for name,c in src['cases'].items():
  if a.case and name!=a.case:continue
  path=a.root/(name+'.npz')
  with np.load(path,allow_pickle=False) as z:v={k:z[k] for k in z.files}
  x=v['states'];cells=[v['cell_faces_0'],v['cell_faces_1']];ii=v['interface_faces'];target=v['target_volumes'];den=int(name.split('dt')[1]);clock=Fraction(0);first=calc(x[0],cells,ii,1.2,.05);curr=first;area0=area(x[0],ii);mesh0=audit(x[0],cells,ii);q0=min(np.min(quality(x[0],f)) for f in cells);diskq=float(np.min(quality(x[0],ii)))
  valid=bool(sha(path)==c['states_sha'] and len(x)==len(c['records'])+1 and mesh0['passed'] and diskq>=.5 and q0>=.15);maxvol=0.;minq=1.;maxe=0.;maxd=0.;maxfield=0.;maxbudget=0.;records=[]
  for i,state in enumerate(x):
   geometry=first if i==0 else calc(state,cells,ii,1.2,.05);f=fields(state,cells,ii,geometry['gradient'],.2);records.append((geometry,f));
   for key,values in f.items():maxfield=max(maxfield,float(np.max(np.abs(v[key][i]-values))))
   valid &= bool(np.max(np.abs(np.einsum('kij,ij->k',f['volume_gradients'],f['velocity'])))<=1e-10 and abs(np.sum(geometry['gradient']*f['velocity'])+sum(f['nodal_dissipation']))<=1e-10)
   if i==0:continue
   rec=c['records'][i-1];dt=float(rec['accepted_dt']);clock+=Fraction.from_float(dt);prev=records[-2];maxvol=max(maxvol,float(np.max(np.abs((geometry['volumes']-target)/target))));minq=min(minq,*(float(np.min(quality(state,ff))) for ff in cells));maxe=max(maxe,abs(prev[0]['energy']-rec['energy_before']),abs(geometry['energy']-rec['energy_after']));rate=float(sum(prev[1]['nodal_dissipation']));maxd=max(maxd,abs(rate-rec['dissipation_rate']));loss=prev[0]['energy']-geometry['energy'];pred=dt*rate;tol=.01*max(abs(loss),abs(pred))+128*np.finfo(float).eps*max(1.,abs(prev[0]['energy']));maxbudget=max(maxbudget,abs(loss-pred)-tol)
   saved_clock=Fraction(int(v['clock_numerators'][i]),int(v['clock_denominators'][i]));valid &= bool(0<dt<=1/den and saved_clock==clock and Fraction.from_float(float(v['times'][i]))==clock and geometry['energy']-prev[0]['energy']<=1e-11 and audit(state,cells,ii)['passed'])
  loss=(first['energy']-records[-1][0]['energy'])/first['energy'];change=(area(x[-1],ii)-area0)/area0;complete=clock==Fraction(1,128) and c['issue'] is None;valid &= bool(maxvol<=1e-10 and minq>=.15 and maxe<=1e-9 and maxd<=1e-9 and maxfield<=1e-9 and maxbudget<=1e-11 and abs(loss-c['energy_loss_fraction'])<=1e-12 and abs(change-c['area_change_fraction'])<=1e-12)
  j=json.loads((a.root/(name+'.journal.json')).read_text());valid &= bool(j['metadata']['pins']==src['pins_before'] and sha(a.root/j['checkpoint']['file'])==j['checkpoint']['sha256'] and ((j['status']=='completed')==all(c['gates'].values())))
  rows[name]=dict(passed=bool(valid),complete=bool(complete),steps=len(c['records']),clock=str(clock),accepted_dt_values=sorted(set(float(r['accepted_dt']) for r in c['records'])),max_volume_error=maxvol,min_quality=minq,max_energy_error=maxe,max_rate_error=maxd,max_force_field_error=maxfield,max_budget_excess=maxbudget,energy_loss=loss,area_change=change,input_sha=sha(path));print(name,'audit',valid,'complete',complete,flush=True)
 checks['available_cases_audited']=bool(rows) and all(v['passed'] for v in rows.values());checks['all_12_complete']=len(rows)==12 and all(v['complete'] for v in rows.values()) and not src['errors']
 out=dict(producer_sha256=hashlib.sha256(raw).hexdigest(),audit_sha256=sha(__file__),final_report_at_snapshot=source==final,checks=checks,cases=rows)
 with a.output.open('x') as f:json.dump(out,f,indent=2,allow_nan=False);f.write('\n')
 print(json.dumps(checks),flush=True)
if __name__=='__main__':main()
