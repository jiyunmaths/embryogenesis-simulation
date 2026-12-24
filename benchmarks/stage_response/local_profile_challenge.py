"""Run one bounded single-target instruction-withdrawal assay on local endpoints."""
from __future__ import annotations
import argparse,hashlib,json,platform,shutil,time
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor,as_completed
from multiprocessing import get_context
import numpy as np
import scipy
from benchmarks.stage_response.source_snapshot import snapshot_sources
from embryo.local_profile_challenge import validate,extract_initial,reception,Equations,solve_case,readouts,response_rows,ARMS
from embryo.progenitor_formation import production_bounds
from embryo.noise_formation import ligand_production
REPO=Path(__file__).resolve().parents[2]
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def write(p,v):
    p=Path(p);tmp=p.with_suffix(p.suffix+'.tmp');tmp.write_text(json.dumps(v,indent=2,allow_nan=False)+'\n');tmp.replace(p)
def plan(cfg):return [dict(source_clock=ci,pi=pi,arm=a,solver=s,key=f'c{ci}-{pi:02d}-{a}-{s}') for ci in range(len(cfg['source']['timestep_indices'])) for pi in range(cfg['populations']) for a in ARMS for s in cfg['solvers']]
def worker(cfg,root,task):
    root=Path(root);started=time.perf_counter();initial=dict(np.load(root/'initial.npz',allow_pickle=False));d,counts=solve_case(cfg,initial,task['source_clock'],task['pi'],task['arm'],task['solver']);p=root/'cases'/(task['key']+'.npz');np.savez_compressed(p,**d);return dict(task,success=True,seconds=time.perf_counter()-started,segments=counts,sha256=sha(p))

class CaseStore:
    """Bounded-memory reader; accepted paths are loaded only for one preparation."""
    def __init__(self,root):self.root=Path(root)
    def path(self,key):
        ci,pi,arm,solver=key;return self.root/'cases'/f'c{ci}-{pi:02d}-{arm}-{solver}.npz'
    def __getitem__(self,key):
        with np.load(self.path(key),allow_pickle=False) as z:return dict(z)
    def readout_case(self,key):
        with np.load(self.path(key),allow_pickle=False) as z:return {k:z[k] for k in ['window_GN','state','signal']}

def summarize(cfg,initial,cache):
    B=production_bounds(cfg['parameters']);n=cfg['cells'];V=initial['capacities'];lim=cfg['limits'];eq=Equations(cfg,V);bounds=np.maximum(B,initial['x'].max((0,1,2)));bounds[3]=1.;Fbound=max(float(initial['F'].max()),float(ligand_production(cfg['ligand_parameters'],bounds[1])/cfg['ligand_parameters']['kdf']));physical=np.r_[np.tile(bounds,n),np.full(n,Fbound)];scales=np.r_[np.tile(B,n),np.full(n,cfg['initial_ligand'])];checks=[]
    def check(name,value,limit=0.):checks.append(dict(name=name,value=float(value),limit=float(limit),passed=bool(np.isfinite(value) and value<=limit)))
    maxima={k:0. for k in ['source_equality','physical_box','relative_budget','window_reconstruction','boundary_continuity','intervention_locality','prefix_equality','internal_prefix_equality','solver_path','solver_window','rhs_reconstruction','signal_reconstruction','transport_sum','ineligible_sham_equality']};times=np.arange(round(cfg['duration']/cfg['sample_interval'])+1)*cfg['sample_interval']
    for ci in range(len(initial['source_dt'])):
        for pi in range(cfg['populations']):
            group={(arm,solver):cache[(ci,pi,arm,solver)] for arm in ARMS for solver in cfg['solvers']}
            for (arm,solver),d in group.items():
                y=d['state'];z=d['internal_state'];direction=0 if arm.startswith('low') else 1 if arm.startswith('high') else -1;target=int(initial['targets'][direction,pi]) if direction>=0 else -1;expected=np.r_[initial['x'][ci,pi].ravel(),initial['F'][ci,pi],np.zeros(2*n),initial['production'][ci,pi],initial['degradation'][ci,pi]];suffix=f'{ci}/{pi}/{arm}/{solver}'
                maxima['source_equality']=max(maxima['source_equality'],float(not np.array_equal(y[0],expected)),float(not np.array_equal(d['initial'],expected)));check('times/'+suffix,not np.array_equal(times,d['times']));check('finite/'+suffix,not(np.isfinite(y).all() and np.isfinite(z).all()));check('internal_clock/'+suffix,not(np.isfinite(d['internal_times']).all() and(d['internal_times'][0]==0) and(d['internal_times'][-1]==cfg['duration']) and(np.diff(d['internal_times'])>0).all()))
                check('target/'+suffix,int(d['target'])!=target)
                for values in [y,z]:
                    maxima['physical_box']=max(maxima['physical_box'],float((-values[:,:5*n]/physical).max()),float((values[:,:5*n]/physical-1).max()));P,D=values[:,-2],values[:,-1];origin=initial['initial_total'][pi];scale=np.maximum.reduce([np.full(len(P),origin),abs(P),abs(D)]);Q=values[:,4*n:5*n]@V;maxima['relative_budget']=max(maxima['relative_budget'],float((abs(Q-origin-P+D)/scale).max()))
                maxima['boundary_continuity']=max(maxima['boundary_continuity'],float(abs(d['boundary_before']-d['boundary_after']).max()))
                for ti,t in enumerate(cfg['readout_times']):
                    hi=round(t/cfg['sample_interval']);lo=round((t-cfg['readout_window'])/cfg['sample_interval']);avg=((y[hi,5*n:7*n]-y[lo,5*n:7*n])/cfg['readout_window']).reshape(n,2);maxima['window_reconstruction']=max(maxima['window_reconstruction'],float(abs(avg-d['window_GN'][ti]).max()))
                for j,t in enumerate(times):
                    gain,offset=reception(cfg,arm,t,target);maxima['rhs_reconstruction']=max(maxima['rhs_reconstruction'],float(abs(eq.rhs(y[j],gain,offset)-d['rhs'][j]).max()));maxima['signal_reconstruction']=max(maxima['signal_reconstruction'],float(abs(gain*y[j,4*n:5*n]+offset-d['signal'][j]).max()))
                flow=y[:,4*n:5*n]@eq.L.T;maxima['transport_sum']=max(maxima['transport_sum'],float((abs(flow@V)/np.maximum(1.,abs(flow)@V)).max()));diff=d['rhs'][0]-group[('sham',solver)]['rhs'][0];allowed=np.zeros(len(diff),bool)
                if target>=0:allowed[4*target+3]=True
                maxima['intervention_locality']=max(maxima['intervention_locality'],float(abs(diff[~allowed]).max()))
                if target<0:
                    sham=group[('sham',solver)];maxima['ineligible_sham_equality']=max(maxima['ineligible_sham_equality'],float(not np.array_equal(y,sham['state'])),float(not np.array_equal(z,sham['internal_state'])))
                if arm.endswith('_withdraw'):
                    held=group[(arm.replace('_withdraw','_hold'),solver)];mask=times<=cfg['pulse_end'];mask1=d['internal_times']<=cfg['pulse_end'];mask2=held['internal_times']<=cfg['pulse_end'];maxima['prefix_equality']=max(maxima['prefix_equality'],float(not np.array_equal(y[mask],held['state'][mask])));maxima['internal_prefix_equality']=max(maxima['internal_prefix_equality'],float(not(np.array_equal(d['internal_times'][mask1],held['internal_times'][mask2]) and np.array_equal(z[mask1],held['internal_state'][mask2]))))
                if solver=='BDF':
                    other=group[(arm,'Radau')];maxima['solver_path']=max(maxima['solver_path'],float(abs((y[:,:5*n]-other['state'][:,:5*n])/scales).max()));maxima['solver_window']=max(maxima['solver_window'],float(abs((d['window_GN']-other['window_GN'])/B[:2]).max()))
    limits={'source_equality':lim['source_equality'],'physical_box':lim['physical_box'],'relative_budget':lim['relative_budget'],'window_reconstruction':lim['independent_window'],'boundary_continuity':0.,'intervention_locality':0.,'prefix_equality':lim['prefix_equality'],'internal_prefix_equality':lim['prefix_equality'],'solver_path':lim['normalized_solver_path'],'solver_window':lim['solver_window'],'rhs_reconstruction':lim['independent_rhs'],'signal_reconstruction':0.,'transport_sum':lim['transport_sum'],'ineligible_sham_equality':0.}
    for key,value in maxima.items():check(key,value,limits[key])
    out=readouts(cfg,initial,cache);flags=['codes','effective','held_effective','held_sustained','sham_stable','sham_unstable','recovered','persisted','coexpressed','other','unresolved','ineffective','ineligible'];disagreements=sum(np.count_nonzero(np.asarray(out[k])[:,0]!=np.asarray(out[k])[:,1]) for k in flags);check('solver_decision_disagreements',disagreements,lim['solver_decision_disagreements']);rows,robust=response_rows(cfg,out)
    return dict(version=cfg['version'],complete=True,numerical_pass=all(c['passed'] for c in checks),numerical_checks=checks,readouts=out,rows=rows,robust_rows=robust,endogenous_ligand_bound=Fbound,trajectory_count=2*cfg['populations']*len(ARMS)*len(cfg['solvers']),solver_segments=4*cfg['populations']*len(ARMS)*len(cfg['solvers']),new_developmental_histories=0,cue_effectiveness_is_numerical_gate=False,source_clock_sensitivity_is_numerical_gate=False,scope=cfg['scope'])

def run(protocol,output):
    cfg=json.loads(Path(protocol).read_text());validate(cfg);parent=Path(cfg['parent']['root'])
    for name,pin in cfg['parent']['hashes'].items():
        if sha(parent/name)!=pin:raise ValueError('Changed parent '+name)
    for spec in cfg.get('provenance',{}).values():
        for name,pin in spec['hashes'].items():
            if sha(Path(spec['root'])/name)!=pin:raise ValueError('Changed provenance '+name)
    if not(json.loads((parent/'result.json').read_text())['numerical_pass'] and json.loads((parent/'independent_audit.json').read_text())['qualified']):raise ValueError('Unqualified parent')
    oldcfg=json.loads((parent/'registration.json').read_text())
    for key in ['parameters','ligand_parameters','diffusivity','populations','initial_ligand']:
        if cfg[key]!=oldcfg[key]:raise ValueError('Changed inherited '+key)
    preflight=json.loads((REPO/'docs/local_profile_challenge_preflight.json').read_text())
    if not preflight['passed']:raise ValueError('Source preflight failed')
    for path,pin in preflight['input_hashes'].items():
        if sha(REPO/path)!=pin:raise ValueError('Changed source preflight input '+path)
    tasks=plan(cfg)
    if len(tasks)!=cfg['maximum_integrations'] or 2*len(tasks)!=cfg['maximum_segments']:raise ValueError('Changed bounded task count')
    parent_arrays=dict(np.load(parent/'arrays.npz',allow_pickle=False));parent_initial=dict(np.load(parent/'initial.npz',allow_pickle=False));initial=extract_initial(cfg,parent_arrays,parent_initial);del parent_arrays,parent_initial
    if not np.array_equal(initial['targets'],preflight['targets']) or not np.array_equal(initial['source_dt'],preflight['source_clocks']):raise ValueError('Source preparation disagrees with preflight')
    if not np.array_equal(initial['capacities'],cfg['capacities']):raise ValueError('Changed physical capacities')
    root=Path(output);root.mkdir(parents=True,exist_ok=False);(root/'cases').mkdir();shutil.copyfile(protocol,root/'registration.json')
    names=['embryo/local_profile_challenge.py','benchmarks/stage_response/local_profile_challenge.py','benchmarks/stage_response/local_profile_challenge_audit.py','tests/test_local_profile_challenge.py','tests/test_local_profile_challenge_audit.py','docs/local_profile_challenge_protocol.json','docs/local_profile_challenge.md','benchmarks/stage_response/local_challenge_preflight.py','docs/local_profile_challenge_preflight.json','benchmarks/stage_response/local_profile_challenge_plot.py','embryo/growing_local_transport.py','embryo/noise_formation.py','embryo/progenitor_formation.py','embryo/tristable.py','embryo/identity_state_map.py','benchmarks/stage_response/source_snapshot.py','benchmarks/stage_response/growing_local_formation_audit.py']
    pins=snapshot_sources([REPO/p for p in names],REPO,root/'source');write(root/'sources.json',pins);np.savez_compressed(root/'initial.npz',**initial);shutil.copyfile(REPO/'docs/local_profile_challenge_preflight.json',root/'source_preflight.json')
    write(root/'launch.json',dict(tasks=tasks,protocol_sha256=sha(root/'registration.json'),python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,workers=cfg['workers'],threads_per_worker=1));started=time.perf_counter();records=[]
    with ProcessPoolExecutor(max_workers=cfg['workers'],mp_context=get_context('spawn')) as pool:
        futures={pool.submit(worker,cfg,str(root),t):t for t in tasks}
        for job in as_completed(futures):
            try:records.append(job.result())
            except Exception as e:
                write(root/'failure.json',dict(task=futures[job],error=repr(e),completed=len(records)))
                for pending in futures:pending.cancel()
                raise
            write(root/'progress.json',dict(phase='integrating',complete=False,completed=len(records),total=len(tasks),elapsed_seconds=time.perf_counter()-started))
    write(root/'progress.json',dict(phase='summarizing',complete=False,completed=len(records),total=len(tasks),elapsed_seconds=time.perf_counter()-started))
    result=summarize(cfg,initial,CaseStore(root))
    if any(sha(REPO/p)!=pin for p,pin in pins.items()):raise ValueError('Source changed during run')
    records.sort(key=lambda r:r['key']);result.update(cases=records,elapsed_seconds=time.perf_counter()-started,protocol_sha256=sha(root/'registration.json'),artifact_hashes={p.name:sha(p) for p in root.iterdir() if p.suffix in ['.json','.npz'] and p.name!='progress.json'});write(root/'result.json',result);write(root/'progress.json',dict(phase='complete_audit_pending',complete=False,elapsed_seconds=result['elapsed_seconds']));return result

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--protocol',default='docs/local_profile_challenge_protocol.json');p.add_argument('--output',required=True);a=p.parse_args();r=run(a.protocol,a.output);print(json.dumps(dict(numerical_pass=r['numerical_pass'],elapsed_seconds=r['elapsed_seconds'])))
