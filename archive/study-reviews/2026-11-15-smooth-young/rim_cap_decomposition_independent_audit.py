"""Independent saved-path and factorial-effect audit of cap decomposition."""
import argparse, hashlib, json
from fractions import Fraction
from pathlib import Path
import numpy as np
from benchmarks.rim_young_independent_audit import calc
from benchmarks.rim_graded_subdivision import audit, quality
from embryo.vertex_doublet import signed_volume_gradient

def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def area(x,f):
    t=x[f];return float(np.linalg.norm(np.cross(t[:,1]-t[:,0],t[:,2]-t[:,0]),axis=1).sum()/2)

def force_fingerprint(x,cells,ii,gradient):
    ikeys={tuple(sorted(map(int,t))) for t in ii}
    free=[np.array([f for f in cell if tuple(sorted(map(int,f))) not in ikeys],dtype=int) for cell in cells]
    physical=np.vstack((*free,ii));t=x[physical]
    areas=np.linalg.norm(np.cross(t[:,1]-t[:,0],t[:,2]-t[:,0]),axis=1)/2
    weights=np.zeros(len(x));np.add.at(weights,physical.ravel(),np.repeat(areas/3,3))
    volgrad=np.array([signed_volume_gradient(x,f)[1] for f in cells]);inv=1/weights[:,None]
    gram=np.einsum('kij,lij->kl',volgrad,volgrad*inv[None,:,:]);load=np.einsum('kij,ij->k',volgrad,gradient*inv)
    pressure=np.linalg.solve(gram,load);force=-gradient+np.einsum('k,kij->ij',pressure,volgrad)
    return dict(sha256=hashlib.sha256(np.ascontiguousarray(force).tobytes()).hexdigest(),max_norm=float(np.linalg.norm(force,axis=1).max()))

def main():
    p=argparse.ArgumentParser();p.add_argument('--root',type=Path,required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--prior',type=Path);a=p.parse_args()
    final=a.root/'result.json'; source=final if final.exists() else a.root/'progress.json'
    source_bytes=source.read_bytes();source_digest=hashlib.sha256(source_bytes).hexdigest()
    src=json.loads(source_bytes);checks={'pins':all(sha(p)==h for p,h in src['pins'].items())};rows={};arrays={}
    prior=json.loads(a.prior.read_text()) if a.prior else None
    if prior and (not prior['checks']['pins'] or not prior['checks']['all_available_paths_audited']): raise ValueError('prior audit is not sound')
    for name,c in src['cases'].items():
        path=a.root/(name+'.npz');
        with np.load(path,allow_pickle=False) as z:v={k:z[k] for k in z.files}
        x=v['states'];cells=[v['cell_faces_0'],v['cell_faces_1']];ii=v['interface_faces'];target=v['target_volumes'];den=int(name.split('dt')[1]);clock=Fraction(0)
        if prior and name in prior['cases']:
            old=prior['cases'][name]
            if not old['audit_passed'] or not old['complete'] or sha(path)!=c['states_sha'] or len(x)!=old['steps']+1:
                raise ValueError('prior audit cannot be reused for '+name)
            force_samples=[]
            for state in x:
                reconstructed=calc(state,cells,ii,1.2,.05)
                force_samples.append(force_fingerprint(state,cells,ii,reconstructed['gradient']))
            row=dict(old);row.update(reconstructed_constrained_force=force_samples,reused_prior_audit=True,current_states_sha256=sha(path))
            rows[name]=row;arrays[name]=v;print(name,'prior audit reused; forces reconstructed',flush=True);continue
        current=calc(x[0],cells,ii,1.2,.05);initial=current;area0=area(x[0],ii);diskq=float(np.min(quality(x[0],ii)));meshes=[audit(x[0],cells,ii)]
        valid=bool(sha(path)==c['states_sha'] and len(x)==len(c['records'])+1 and np.all(np.isfinite(x)) and current['closed'] and diskq>=.5 and np.allclose(current['volumes'],target,atol=1e-12,rtol=1e-12))
        maxvol=0.;minq=1.;maxe=0.;maxd=0.;maxbudget=0.;force_samples=[force_fingerprint(x[0],cells,ii,initial['gradient'])]
        for i,rec in enumerate(c['records']):
            dt=float(rec['accepted_dt']);clock+=Fraction.from_float(dt);new=calc(x[i+1],cells,ii,1.2,.05);meshes.append(audit(x[i+1],cells,ii))
            minq=min(minq,*(float(np.min(quality(x[i+1],f))) for f in cells));maxvol=max(maxvol,float(np.max(np.abs((new['volumes']-target)/target))))
            maxe=max(maxe,abs(current['energy']-rec['energy_before']),abs(new['energy']-rec['energy_after']));maxd=max(maxd,abs(current['dissipation']-rec['dissipation_rate']))
            loss=current['energy']-new['energy'];predict=dt*current['dissipation'];tol=.01*max(abs(loss),abs(predict))+128*np.finfo(float).eps*max(1.,abs(current['energy']));maxbudget=max(maxbudget,abs(loss-predict)-tol)
            force_samples.append(force_fingerprint(x[i+1],cells,ii,new['gradient']))
            valid &= bool(0<dt<=1/den and Fraction.from_float(float(v['times'][i+1]))==clock and new['energy']-current['energy']<=1e-11 and new['max_volume_rate']<=1e-10 and meshes[-1]['passed']);current=new
        initialq=min(np.min(quality(x[0],f)) for f in cells);endarea=area(x[-1],ii);loss=(initial['energy']-current['energy'])/initial['energy'];change=(endarea-area0)/area0
        complete=clock==Fraction(1,128) and c['issue'] is None
        valid &= bool(meshes[0]['passed'] and maxvol<=1e-10 and minq>=.15 and initialq>=.15 and maxe<=1e-9 and maxd<=1e-9 and maxbudget<=1e-11 and abs(loss-c['energy_loss_fraction'])<=1e-12 and abs(change-c['area_change_fraction'])<=1e-12)
        shape=name.split('_')[0];s=1.05;u=s**(1/3);factors={'control':[1,1,1],'shape':[1/u,1/u,s/u],'volume':[u,u,u],'combined':[1,1,s]}[shape];det=float(np.prod(factors))
        affine=bool(np.allclose(x[0],v['base_vertices']*factors,atol=1e-14,rtol=1e-14) and np.allclose(target/v['base_volumes'],det,atol=1e-12,rtol=1e-12) and np.allclose(v['factors'],factors,atol=1e-14,rtol=1e-14))
        valid &= affine
        journal=a.root/(name+'.journal.json');j=json.loads(journal.read_text());snap=a.root/j['checkpoint']['file'];manifest=bool(j['metadata']['pins']==src['pins'] and sha(snap)==j['checkpoint']['sha256'] and ((j['status']=='completed')==all(c['gates'].values())))
        valid &= manifest
        accepted=sorted(set(float(v['accepted_dt']) for v in c['records']))
        rows[name]=dict(audit_passed=bool(valid),complete=bool(complete),steps=len(c['records']),clock=str(clock),journal=manifest,initial_disk_quality=diskq,minimum_quality=minq,max_volume_error=maxvol,max_energy_report_error=maxe,max_dissipation_report_error=maxd,max_budget_excess=maxbudget,energy_loss=loss,area_change=change,affine_volume_check=affine,accepted_dt_values=accepted,reconstructed_constrained_force=force_samples,reused_prior_audit=False,current_states_sha256=sha(path))
        arrays[name]=v;print(name,'audit',valid,'complete',complete,flush=True)
    checks['all_available_paths_audited']=all(r['audit_passed'] for r in rows.values());checks['all_24_complete']=len(rows)==24 and all(r['complete'] for r in rows.values()) and not src['errors']
    for n in (16,32,64):
        names=[f'{sh}_n{n}_dt{d}' for sh in ('control','shape','volume','combined') for d in (512,1024)]
        if all(name in arrays for name in names):
            base=arrays[names[0]];checks[f'matched_mesh_{n}']=all(np.array_equal(arrays[name][key],base[key]) for name in names for key in ('base_vertices','cell_faces_0','cell_faces_1','interface_faces'))
            checks[f'matched_starts_{n}']=all(np.array_equal(arrays[f'{sh}_n{n}_dt512']['states'][0],arrays[f'{sh}_n{n}_dt1024']['states'][0]) for sh in ('control','shape','volume','combined'))
    effects={}
    for n in (16,32,64):
        for d in (512,1024):
            names=[f'{sh}_n{n}_dt{d}' for sh in ('control','shape','volume','combined')]
            if all(name in rows and rows[name]['complete'] and rows[name]['audit_passed'] for name in names):
                y=[rows[name]['area_change'] for name in names]
                effects[f'n{n}_dt{d}']={'shape':y[1]-y[0],'volume':y[2]-y[0],'combined':y[3]-y[0],'interaction':y[3]-y[1]-y[2]+y[0]}
    comp=src['comparisons']['effects'];checks['reported_effects_match']=set(comp)==set(effects) and all(abs(comp[k][e]-v)<1e-12 for k,d in effects.items() for e,v in d.items())
    # Check every producer pair against our reconstructed values, retaining
    # its failed or unresolved result rather than replacing the criterion.
    checks['reported_pair_gates_match']=True
    for label,rec in src['comparisons']['effect_pairs'].items():
        expected=bool(min(abs(rec['a']),abs(rec['b']))>1e-6 and rec['a']*rec['b']>0 and abs(rec['a']-rec['b'])<=.5*min(abs(rec['a']),abs(rec['b'])))
        checks['reported_pair_gates_match'] &= bool(expected==rec['passed'])
        if label.startswith('effect_time_'):
            _,_,effect,n=label.split('_'); actual=(effects[f'n{n}_dt512'][effect],effects[f'n{n}_dt1024'][effect])
        elif label.startswith('effect_mesh_'):
            _,_,effect,n1,n2,den=label.split('_');actual=(effects[f'n{n1}_dt{den}'][effect],effects[f'n{n2}_dt{den}'][effect])
        else:
            _,_,_,effect,n1,n2,den=label.split('_');actual=(effects[f'n{n1}_dt{den}'][effect],effects[f'n{n2}_dt{den}'][effect])
        checks['reported_pair_gates_match'] &= bool(abs(rec['a']-actual[0])<=1e-12 and abs(rec['b']-actual[1])<=1e-12)
    checks['absolute_comparison_gates_match']=True
    for label,rec in src['comparisons']['absolute_comparisons'].items():
        parts=label.split('_')
        if parts[1]=='time':
            _,_,shape,n=parts;a1,b1=(rows[f'{shape}_n{n}_dt{d}'] for d in (512,1024));etol,atol=1e-6,1e-5
        else:
            _,_,shape,n1,n2,den=parts;a1,b1=(rows[f'{shape}_n{n}_dt{den}'] for n in (n1,n2));etol,atol=1e-5,2e-4
        de=abs(a1['energy_loss']-b1['energy_loss']);da=abs(a1['area_change']-b1['area_change'])
        checks['absolute_comparison_gates_match'] &= bool(abs(de-rec['energy_difference'])<=1e-12 and abs(da-rec['area_difference'])<=1e-12 and (de<=etol and da<=atol)==rec['passed'])
    accepted_time_overlap={}
    for shape in ('control','shape','volume','combined'):
        for n in (16,32,64):
            a1,b1=f'{shape}_n{n}_dt512',f'{shape}_n{n}_dt1024'
            if a1 in arrays and b1 in arrays:
                x,y=set(rows[a1]['accepted_dt_values']),set(rows[b1]['accepted_dt_values'])
                accepted_time_overlap[f'{shape}_{n}']=dict(overlap=sorted(x&y),same_clock_sequence=bool(np.array_equal(arrays[a1]['times'],arrays[b1]['times'])),disjoint=bool(not (x&y)))
    out=dict(producer_sha256=source_digest,audit_sha256=sha(__file__),prior_audit_sha256=(sha(a.prior) if a.prior else None),final_report_at_snapshot=(source==final),source_case_count=len(src['cases']),errors=src['errors'],checks=checks,cases=rows,effects=effects,accepted_time_overlap=accepted_time_overlap)
    with a.output.open('x') as f:json.dump(out,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps(checks),flush=True)
if __name__=='__main__':main()
