"""Saved-state audit for genuinely separated 64-sector clock tests."""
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
def fields(x,cells,ii,gradient):
    ikeys={tuple(sorted(map(int,t))) for t in ii};free=[np.array([f for f in c if tuple(sorted(map(int,f))) not in ikeys],int) for c in cells]
    physical=np.vstack((*free,ii));t=x[physical];areas=np.linalg.norm(np.cross(t[:,1]-t[:,0],t[:,2]-t[:,0]),axis=1)/2
    weights=np.zeros(len(x));np.add.at(weights,physical.ravel(),np.repeat(areas/3,3));inv=1/weights[:,None]
    vgrad=np.array([signed_volume_gradient(x,f)[1] for f in cells]);gram=np.einsum('kij,lij->kl',vgrad,vgrad*inv[None,:,:]);load=np.einsum('kij,ij->k',vgrad,gradient*inv)
    force=-gradient+np.einsum('k,kij->ij',np.linalg.solve(gram,load),vgrad);return -gradient,force,.05*force*inv,weights

def main():
    p=argparse.ArgumentParser();p.add_argument('--root',type=Path,required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--case');a=p.parse_args()
    final=a.root/'result.json';source=final if final.exists() else a.root/'progress.json';raw=source.read_bytes();src=json.loads(raw);checks={'pins':all(sha(p)==h for p,h in src['pins'].items())};rows={};arrays={}
    for name,c in src['cases'].items():
        if a.case and name!=a.case:continue
        path=a.root/(name+'.npz');
        with np.load(path,allow_pickle=False) as z:v={k:z[k] for k in z.files}
        x=v['states'];cells=[v['cell_faces_0'],v['cell_faces_1']];ii=v['interface_faces'];target=v['target_volumes'];den=int(name.split('dt')[1]);clock=Fraction(0)
        current=calc(x[0],cells,ii,1.2,.05);initial=current;area0=area(x[0],ii);meshes=[audit(x[0],cells,ii)];q0=min(np.min(quality(x[0],f)) for f in cells);diskq=float(np.min(quality(x[0],ii)))
        old=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/rim-cap-shape-volume-v1')/(name.split('_')[0]+'_n64_dt1024.npz')
        with np.load(old,allow_pickle=False) as oldz:
            same=all(np.array_equal(v[k],oldz[k]) for k in ('cell_faces_0','cell_faces_1','interface_faces','target_volumes')) and np.array_equal(x[0],oldz['states'][0])
        valid=bool(same and sha(path)==c['states_sha'] and len(x)==len(c['records'])+1 and np.all(np.isfinite(x)) and current['closed'] and diskq>=.5 and q0>=.15 and np.allclose(current['volumes'],target,atol=1e-12,rtol=1e-12))
        maxvol=0.;minq=1.;maxe=0.;maxd=0.;maxbudget=0.;maxfield=0.;states_d=[initial]
        for i,rec in enumerate(c['records']):
            dt=float(rec['accepted_dt']);clock+=Fraction.from_float(dt);new=calc(x[i+1],cells,ii,1.2,.05);states_d.append(new);meshes.append(audit(x[i+1],cells,ii))
            minq=min(minq,*(float(np.min(quality(x[i+1],f))) for f in cells));maxvol=max(maxvol,float(np.max(np.abs((new['volumes']-target)/target))))
            maxe=max(maxe,abs(current['energy']-rec['energy_before']),abs(new['energy']-rec['energy_after']));maxd=max(maxd,abs(current['dissipation']-rec['dissipation_rate']))
            loss=current['energy']-new['energy'];pred=dt*current['dissipation'];tol=.01*max(abs(loss),abs(pred))+128*np.finfo(float).eps*max(1.,abs(current['energy']));maxbudget=max(maxbudget,abs(loss-pred)-tol)
            valid &= bool(0<dt<=1/den and Fraction.from_float(float(v['times'][i+1]))==clock and new['energy']-current['energy']<=1e-11 and new['max_volume_rate']<=1e-10 and meshes[-1]['passed']);current=new
        for i,state in enumerate(x):
            for label,got in zip(('energy_force','constrained_force','velocity','metric_weights'),fields(state,cells,ii,states_d[i]['gradient'])):
                maxfield=max(maxfield,float(np.max(np.abs(v[label][i]-got))))
        loss=(initial['energy']-current['energy'])/initial['energy'];change=(area(x[-1],ii)-area0)/area0;complete=clock==Fraction(1,128) and c['issue'] is None
        valid &= bool(meshes[0]['passed'] and maxvol<=1e-10 and minq>=.15 and maxe<=1e-9 and maxd<=1e-9 and maxbudget<=1e-11 and maxfield<=1e-9 and abs(loss-c['energy_loss_fraction'])<=1e-12 and abs(change-c['area_change_fraction'])<=1e-12)
        j=json.loads((a.root/(name+'.journal.json')).read_text());snap=a.root/j['checkpoint']['file'];valid &= bool(j['metadata']['pins']==src['pins'] and sha(snap)==j['checkpoint']['sha256'] and ((j['status']=='completed')==all(c['gates'].values())))
        rows[name]=dict(passed=bool(valid),complete=bool(complete),steps=len(c['records']),clock=str(clock),accepted_dt_values=sorted(set(float(r['accepted_dt']) for r in c['records'])),max_volume_error=maxvol,min_quality=minq,max_energy_error=maxe,max_rate_error=maxd,max_force_field_error=maxfield,max_budget_excess=maxbudget,energy_loss=loss,area_change=change);arrays[name]=v
        print(name,'audit',valid,'complete',complete,flush=True)
    checks['available_cases_audited']=all(v['passed'] for v in rows.values());checks['all_eight_complete']=len(rows)==8 and all(v['complete'] for v in rows.values()) and not src['errors']
    effects={}
    for d in (4096,8192):
        names=[f'{sh}_n64_dt{d}' for sh in ('control','shape','volume','combined')]
        if all(n in rows and rows[n]['passed'] and rows[n]['complete'] for n in names):
            y=[rows[n]['area_change'] for n in names];effects[str(d)]={'shape':y[1]-y[0],'volume':y[2]-y[0],'combined':y[3]-y[0],'interaction':y[3]-y[1]-y[2]+y[0]}
    comps=src.get('comparisons',{});expected=comps.get('effects',{});checks['effects_match']=all(d in expected and all(abs(expected[d][k]-v)<1e-12 for k,v in values.items()) for d,values in effects.items())
    for sh,branch in comps.get('branches',{}).items():
        if any(f'{sh}_n64_dt{d}' not in rows for d in (4096,8192)):continue
        x,y=(rows[f'{sh}_n64_dt{d}'] for d in (4096,8192));aset=set(x['accepted_dt_values']);bset=set(y['accepted_dt_values'])
        actual=not bool(aset&bset) and aset=={1/4096} and bset=={1/8192}
        checks['branch_'+sh]=bool(actual==branch['disjoint_full_step_passed'] and abs(abs(x['area_change']-y['area_change'])-branch['area_difference'])<=1e-12 and abs(abs(x['energy_loss']-y['energy_loss'])-branch['energy_difference'])<=1e-12)
    if len(effects)==2:
        for key,entry in comps.get('effect_pairs',{}).items():
            x,y=effects['4096'][key],effects['8192'][key];smaller=min(abs(x),abs(y));passed=smaller>1e-6 and x*y>0 and abs(x-y)<=.5*smaller
            checks['pair_'+key]=bool(entry['passed']==passed and abs(entry['a']-x)<1e-12 and abs(entry['b']-y)<1e-12)
    out=dict(producer_sha256=hashlib.sha256(raw).hexdigest(),audit_sha256=sha(__file__),final_report_at_snapshot=(source==final),checks=checks,cases=rows,effects=effects)
    with a.output.open('x') as f:json.dump(out,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps(checks),flush=True)
if __name__=='__main__':main()
