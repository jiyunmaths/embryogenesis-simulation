"""Read-only refinement audit; no producer imports and no new integrations."""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import time
import numpy as np
from benchmarks.stage_response.progenitor_transport_crossover_audit import (
    sha,bounds,drift,ligand_rhs,bands,outcomes,
)

def audit(root):
    started=time.perf_counter();root=Path(root);load=lambda p:json.loads(Path(p).read_text())
    cfg=load(root/'registration.json');result=load(root/'result.json');prior=Path(cfg['prior_study']['root'])
    initial=dict(np.load(root/'initial.npz',allow_pickle=False));data=dict(np.load(root/'arrays.npz',allow_pickle=False))
    old=dict(np.load(prior/'arrays.npz',allow_pickle=False));B=bounds(cfg['parameters']);lim=cfg['limits'];checks=[]
    def check(name,value,limit=0.):checks.append(dict(name=name,value=float(value),limit=float(limit),passed=bool(np.isfinite(value) and value<=limit)))
    check('registration_hash',sha(root/'registration.json')!=result['protocol_sha256'])
    for name,pin in cfg['prior_study']['hashes'].items():check('prior/'+name,sha(prior/name)!=pin)
    for name,pin in result['artifact_hashes'].items():check('artifact/'+name,sha(root/name)!=pin)
    repo=Path(__file__).resolve().parents[2]
    for name,pin in load(root/'sources.json').items():
        check('snapshot/'+name,sha(root/'source'/name)!=pin);check('live/'+name,sha(repo/name)!=pin)
    check('exact_initial_bytes',sha(root/'initial.npz')!=cfg['prior_study']['hashes']['initial.npz'])
    prior_cfg=load(prior/'registration.json')
    for key in ['parameters','ligand_parameters','cells','populations','contexts','duration','readout_times','readout_window','sample_interval','limits','edge_conductance','initial_ligand','references']:
        # Reference scope is prose describing reuse; tolerances/methods/IDs unchanged.
        a,b=cfg[key],prior_cfg[key]
        if key=='references':a={k:v for k,v in a.items() if k!='scope'};b={k:v for k,v in b.items() if k!='scope'}
        check('unchanged/'+key,a!=b)
    check('registered_steps',cfg['fine_step']!=.000625 or cfg['coarse_factor']!=2)
    formation=Path(cfg['parent']['root']);original=dict(np.load(formation/'arrays.npz',allow_pickle=False))
    ix=(0,99,0,2,0)
    for key,name in [('x','state'),('F','ligand'),('production','production'),('degradation','degradation')]:check('formation_source/'+key,not np.array_equal(initial[key],original[name][ix]))
    check('formation_source/donor_window',not np.array_equal(initial['donor_GN'],original['window_GN'][0,1,0,2,0]))
    check('formation_source/ids',not np.array_equal(initial['ids'],original['ids']))
    check('all24_source_ids',not np.array_equal(initial['ids'],np.arange(24)))
    check('initial_total',abs(initial['initial_total']-cfg['cells']*cfg['initial_ligand']).max())
    del original
    expected_dt=np.array([cfg['fine_step'],2*cfg['fine_step']])
    check('timesteps',not np.array_equal(data['dt'],expected_dt))
    check('steps',not np.array_equal(data['steps'],np.round(cfg['duration']/expected_dt).astype(int)))
    check('times',not np.array_equal(data['times'],np.arange(1,101,dtype=float)))
    check('shape',data['state'].shape!=(2,100,3,24,16,4))
    replay_names=['state','ligand','block_GN','window_GN','production','degradation']
    for name in replay_names:check('old_fine_bitwise_replay/'+name,not np.array_equal(data[name][1],old[name][0]))
    indexes=np.array([round(t/cfg['sample_interval'])-1 for t in cfg['readout_times']])
    dt=data['dt'][:,None,None,None,None,None]
    cellnew=data['old_state']+dt*drift(cfg['parameters'],data['old_state'],data['old_ligand'])
    check('sampled_cell_update',abs(cellnew-data['state'][:,indexes]).max(),lim['independent_update'])
    Fnew=data['old_ligand']+dt[...,0]*ligand_rhs(cfg,data['old_state'],data['old_ligand'])
    check('sampled_ligand_update',abs(Fnew-data['ligand'][:,indexes]).max(),lim['independent_update'])
    for ti,end in enumerate(indexes+1):check('window/'+str(ti),abs(data['window_GN'][:,ti]-data['block_GN'][:,end-10:end].mean(1)).max(),lim['window_reconstruction'])
    origin=np.broadcast_to(initial['initial_total'],data['production'].shape)
    budget=abs(data['ligand'].sum(-1)-origin-data['production']+data['degradation'])/np.maximum.reduce([origin,abs(data['production']),abs(data['degradation'])])
    check('sampled_ligand_budget',budget.max(),lim['relative_ligand_budget'])
    ib=abs(initial['F'].sum(-1)-initial['initial_total']-initial['production']+initial['degradation'])
    scale=np.maximum.reduce([initial['initial_total'],abs(initial['production']),abs(initial['degradation'])])
    check('inherited_budget',(ib/scale).max(),lim['relative_ligand_budget'])
    check('physical_saved',not(np.isfinite(data['state']).all() and np.isfinite(data['ligand']).all() and (data['state']>=0).all() and (data['ligand']>=0).all() and (data['state'][...,3]<=1).all()))
    check('physical_allstep_record',not data['all_physical'].all())
    for name,key in [('max_budget','relative_ligand_budget'),('max_transport','transport_sum'),('max_shared','shared_spread')]:check(name,data[name].max(),lim[key])
    check('zero_projection',abs(data['correction']).max(),0.)
    check('source_uniform_ligand',np.ptp(initial['F'],axis=-1).max(),0.)
    computed=outcomes(cfg,initial,data)
    for name,key in [('codes','codes'),('donor_codes','donor_codes'),('retained','retained'),('opposing','opposing')]:check('reported/'+name,not np.array_equal(result[name],computed[key]))
    for name,key in [('gn_to_shared','shared_rms'),('gn_from_donor','donor_rms')]:check('reported/'+name,abs(np.asarray(result[name])-computed[key]).max(),1e-12)
    check('source_opposing',result['source_opposing_count']!=int(computed['donor_opposing'].sum()))
    decisions=[]
    for ci,row in enumerate(result['rows']):
        check('context/'+str(ci),row['context']!=cfg['contexts'][ci])
        d=[]
        for ri,step in enumerate(row['steps']):
            check(f'retained/{ci}/{ri}',step['retained_count']!=int(computed['retained'][ri,ci].sum()))
            check(f'opposing/{ci}/{ri}',not np.array_equal(step['opposing_counts'],computed['opposing'][ri,:,ci].sum(-1)))
            check(f'transitions/{ci}/{ri}',not np.array_equal(step['transitions'],computed['transitions'][ri,ci]))
            flags=[]
            for ti,effect in enumerate(step['context_effect']):
                v=computed['shared_rms'][ri,ti,ci];mean=v.mean();se=v.std(ddof=1)/np.sqrt(len(v));flag=mean>=.03 and mean>2*se
                check(f'effect/{ci}/{ri}/{ti}',max(abs(effect['mean']-mean),abs(effect['standard_error']-se),float(effect['resolved']!=flag)),1e-12);flags.append(flag)
            d.append(flags)
        decisions.append(d)
    check('outcome_bands_steps',np.count_nonzero(computed['codes'][0]!=computed['codes'][1]))
    check('outcome_retention_steps',np.count_nonzero(computed['retained'][0]!=computed['retained'][1]))
    check('outcome_effect_steps',np.count_nonzero(np.asarray(decisions)[:,0]!=np.asarray(decisions)[:,1]))
    fc=max(abs((data['state'][0]-data['state'][1])/B).max(),abs((data['ligand'][0]-data['ligand'][1])/cfg['initial_ligand']).max())
    check('fine_coarse_state',fc,lim['fine_coarse_state']);check('fine_coarse_windows',abs((data['window_GN'][0]-data['window_GN'][1])/B[:2]).max(),lim['fine_coarse_window'])
    names={f'reference-{pi}-{c}-{m}.json' for pi in range(24) for c in cfg['contexts'] for m in ['BDF','Radau']}
    check('reference_registration_coverage',set(cfg['reference_hashes'])!=names)
    check('reference_file_coverage',{p.name for p in prior.glob('reference-*.json')}!=names)
    refs={};errs=np.zeros(2);werr=np.zeros(2);solver=0.;refbudget=0.;n=cfg['cells']
    scales=np.r_[np.tile(B,n),np.full(n,cfg['initial_ligand'])]
    for name in sorted(names):
        try:
            path=prior/name;check('reference_hash/'+name,sha(path)!=cfg['reference_hashes'].get(name));row=load(path);a=np.asarray(row['state'])
            pi=row['population_id'];ci=cfg['contexts'].index(row['context']);method=row['method']
            check('reference_key/'+name,name!=f'reference-{pi}-{row["context"]}-{method}.json')
            valid=a.shape==(101,7*n+2) and np.isfinite(a).all() and bool(row['success']) and np.array_equal(row['times'],np.r_[0.,data['times']])
            check('reference_valid/'+name,not valid)
            if not valid:continue
            refs[(pi,ci,method)]=a
            initial_aug=np.r_[initial['x'][pi].ravel(),initial['F'][pi],np.zeros(2*n),initial['production'][pi],initial['degradation'][pi]]
            check('reference_initial/'+name,abs(a[0]-initial_aug).max())
            check('reference_physical/'+name,not((a[:,:5*n]>=0).all() and (a[:,3:4*n:4]<=1).all()))
            for ri in range(2):
                y=np.concatenate([data['state'][ri,:,ci,pi].reshape(100,4*n),data['ligand'][ri,:,ci,pi]],-1)
                errs[ri]=max(errs[ri],float(abs((y-a[1:,:5*n])/scales).max()))
            for ti,t in enumerate(cfg['readout_times']):
                end=round(t);start=round(t-cfg['readout_window'])
                mean=((a[end,5*n:7*n]-a[start,5*n:7*n])/cfg['readout_window']).reshape(n,2)
                for ri in range(2):
                    werr[ri]=max(werr[ri],float(abs((data['window_GN'][ri,ti,ci,pi]-mean)/B[:2]).max()))
                    check(f'reference_bands/{name}/{ri}/{ti}',np.count_nonzero(computed['codes'][ri,ti,ci,pi]!=bands(mean,B)))
            P,D=a[:,-2],a[:,-1];origin=initial['initial_total'][pi]
            refbudget=max(refbudget,float((abs(a[:,4*n:5*n].sum(-1)-origin-P+D)/np.maximum.reduce([np.full(len(P),origin),abs(P),abs(D)])).max()))
        except (OSError,KeyError,ValueError,TypeError) as exc:check('reference_read/'+name,1.)
    check('reference_count',len(refs)!=144)
    for pi in range(24):
        for ci in range(3):
            a,b=refs.get((pi,ci,'BDF')),refs.get((pi,ci,'Radau'))
            if a is None or b is None:continue
            augmented=np.r_[scales,np.tile(B[:2],n)*cfg['duration']]
            solver=max(solver,float(abs((a[:,:7*n]-b[:,:7*n])/augmented).max()))
    check('reference_paths',errs.max(),lim['reference_state']);check('reference_windows',werr.max(),lim['reference_window'])
    check('solver_agreement',solver,lim['reference_solver_difference']);check('reference_budget',refbudget,lim['reference_budget'])
    check('reported_reference_error',abs(np.asarray(result['reference_path_error_by_step'])-errs).max(),1e-12)
    check('reported_reference_window_error',abs(np.asarray(result['reference_window_error_by_step'])-werr).max(),1e-12)
    check('producer_checks_all_pass',not all(c['passed'] for c in result['checks']))
    check('producer_numerical_pass',not result['numerical_pass'])
    passed=all(c['passed'] for c in checks)
    return dict(version='progenitor-crossover-accuracy-audit-v1',passed=passed,qualified=passed,numerical_pass=passed,checks=checks,result_sha256=sha(root/'result.json'),elapsed_seconds=time.perf_counter()-started,
        limitations='Read-only saved updates and windows; prior adaptive paths reused with pins. Unsaved all-step extrema remain producer records. No biological identity validation.')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('root');a=p.parse_args();r=audit(a.root)
    (Path(a.root)/'independent_audit.json').write_text(json.dumps(r,indent=2,allow_nan=False)+'\n')
    print(json.dumps(dict(passed=r['passed'],checks=len(r['checks']),failed=[c for c in r['checks'] if not c['passed']])))
    raise SystemExit(0 if r['passed'] else 1)
