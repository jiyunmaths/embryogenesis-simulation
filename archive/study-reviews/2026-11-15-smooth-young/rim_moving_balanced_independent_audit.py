"""Independent saved-frame audit of moving shape-regular balanced doublets."""
import argparse, hashlib, json
from fractions import Fraction
from pathlib import Path
import numpy as np
from benchmarks.rim_young_independent_audit import calc
from benchmarks.rim_graded_subdivision import audit, quality

def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def area(x,f):
    t=x[f]; return float(np.linalg.norm(np.cross(t[:,1]-t[:,0],t[:,2]-t[:,0]),axis=1).sum()/2)

def main():
    p=argparse.ArgumentParser();p.add_argument('--root',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    src=json.loads((a.root/'result.json').read_text());checks={'pins':all(sha(p)==h for p,h in src['pins'].items())};rows={}; arrays={}
    for name,c in src['cases'].items():
        path=a.root/(name+'.npz')
        with np.load(path,allow_pickle=False) as z: v={k:z[k] for k in z.files}
        x=v['states'];cells=[v['cell_faces_0'],v['cell_faces_1']];ii=v['interface_faces'];target=v['target_volumes'];dtden=int(name.split('dt')[1]);clock=Fraction(0)
        current=calc(x[0],cells,ii,1.2,.05);initial=current;area0=area(x[0],ii); diskq=float(np.min(quality(x[0],ii))); assessments=[audit(x[0],cells,ii)];
        valid=bool(sha(path)==c['states_sha'] and len(x)==len(c['records'])+1 and np.all(np.isfinite(x)) and current['closed'] and diskq>=.5 and np.allclose(current['volumes'],target,atol=1e-12,rtol=1e-12))
        max_v=0.;min_q=1.;max_error_E=0.;max_error_D=0.;max_budget=0.
        for i,record in enumerate(c['records']):
            dt=float(record['accepted_dt']);clock+=Fraction.from_float(dt);new=calc(x[i+1],cells,ii,1.2,.05);assessments.append(audit(x[i+1],cells,ii))
            q=min(np.min(quality(x[i+1],f)) for f in cells);min_q=min(min_q,float(q));max_v=max(max_v,float(np.max(np.abs((new['volumes']-target)/target))))
            max_error_E=max(max_error_E,abs(current['energy']-record['energy_before']),abs(new['energy']-record['energy_after']));max_error_D=max(max_error_D,abs(current['dissipation']-record['dissipation_rate']))
            loss=current['energy']-new['energy'];pred=dt*current['dissipation'];tol=.01*max(abs(loss),abs(pred))+128*np.finfo(float).eps*max(1.,abs(current['energy']))
            max_budget=max(max_budget,abs(loss-pred)-tol)
            valid &= bool(0<dt<=1/dtden and Fraction.from_float(float(v['times'][i+1]))==clock and new['energy']-current['energy']<=1e-11 and new['max_volume_rate']<=1e-10 and assessments[-1]['passed'])
            current=new
        initial_q=min(np.min(quality(x[0],f)) for f in cells); af=area(x[-1],ii); loss=(initial['energy']-current['energy'])/initial['energy']; change=(af-area0)/area0
        valid &= bool(assessments[0]['passed'] and clock==Fraction(1,128) and max_v<=1e-10 and min_q>=.15 and initial_q>=.15 and max_error_E<=1e-9 and max_error_D<=1e-9 and max_budget<=1e-11 and abs(loss-c['energy_loss_fraction'])<=1e-12 and abs(change-c['area_change_fraction'])<=1e-12)
        rows[name]=dict(passed=bool(valid),steps=len(c['records']),clock=str(clock),initial_disk_quality=diskq,minimum_quality=min_q,max_volume_error=max_v,max_energy_report_error=max_error_E,max_dissipation_report_error=max_error_D,max_budget_excess=max_budget,energy_loss=loss,area_change=change,initial_volume=target.tolist());arrays[name]=v
        print(name,'audit',valid,flush=True)
    checks['all_saved_frames']=len(rows)==8 and all(v['passed'] for v in rows.values())
    for n in (16,32):
        for shape in ('control','stretch'):
            x=arrays[f'{shape}_n{n}_dt512'];y=arrays[f'{shape}_n{n}_dt1024']
            checks[f'identical_timestep_start_{shape}_{n}']=all(np.array_equal(x[k],y[k]) for k in ('states','cell_faces_0','cell_faces_1','interface_faces') if k!='states') and np.array_equal(x['states'][0],y['states'][0])
        control=arrays[f'control_n{n}_dt1024'];stretch=arrays[f'stretch_n{n}_dt1024']; expected=control['states'][0].copy();expected[:,2]*=1.05
        checks[f'shape_plus_volume_stretch_{n}']=bool(np.array_equal(expected,stretch['states'][0]) and all(np.array_equal(control[k],stretch[k]) for k in ('cell_faces_0','cell_faces_1','interface_faces')) and np.allclose(stretch['target_volumes'],1.05*control['target_volumes'],rtol=1e-12,atol=1e-12))
    effects={(n,d):rows[f'stretch_n{n}_dt{d}']['area_change']-rows[f'control_n{n}_dt{d}']['area_change'] for n in (16,32) for d in (512,1024)}
    recomputed={'paths':checks['all_saved_frames'],'pins':checks['pins'],'response_floor':all(abs(x)>1e-6 for x in effects.values())}
    for shape in ('control','stretch'):
        for n in (16,32):
            x,y=[rows[f'{shape}_n{n}_dt{d}'] for d in (512,1024)]
            recomputed[f'time_{shape}_{n}']=abs(x['energy_loss']-y['energy_loss'])<=1e-6 and abs(x['area_change']-y['area_change'])<=1e-5
        for d in (512,1024):
            x,y=[rows[f'{shape}_n{n}_dt{d}'] for n in (16,32)]
            recomputed[f'mesh_{shape}_{d}']=abs(x['energy_loss']-y['energy_loss'])<=1e-5 and abs(x['area_change']-y['area_change'])<=2e-4
    ratios={}
    for n in (16,32):
        x,y=effects[n,512],effects[n,1024];ratios[f'time_{n}']=abs(x-y)/min(abs(x),abs(y));recomputed[f'effect_time_{n}']=ratios[f'time_{n}']<=.5
    for d in (512,1024):
        x,y=effects[16,d],effects[32,d];ratios[f'mesh_{d}']=abs(x-y)/min(abs(x),abs(y));recomputed[f'effect_mesh_{d}']=ratios[f'mesh_{d}']<=.5
    checks['registered_gates_match']=recomputed==src['gates']
    out=dict(producer_sha256=sha(a.root/'result.json'),audit_sha256=sha(__file__),checks=checks,cases=rows,reconstructed_gates=recomputed,effects={f'{n}_{d}':v for (n,d),v in effects.items()},effect_discrepancy_fractions=ratios)
    with a.output.open('x') as f:json.dump(out,f,indent=2,allow_nan=False);f.write('\n')
    print('checks',checks,'gates',recomputed,'ratios',ratios,flush=True)

if __name__=='__main__':main()
