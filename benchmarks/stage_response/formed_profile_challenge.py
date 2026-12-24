"""Run the bounded formed-profile instruction/withdrawal assay."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor,as_completed
from multiprocessing import get_context
import hashlib
import json
from pathlib import Path
import platform
import shutil
import time

import numpy as np
import scipy

from benchmarks.stage_response.source_snapshot import snapshot_sources
from embryo.formed_profile_challenge import Equations,extract_initial,readouts,response_rows,solve_case
from embryo.progenitor_formation import production_bounds

REPO=Path(__file__).resolve().parents[2]


def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def write(p,v):
    p=Path(p);tmp=p.with_suffix(p.suffix+'.tmp');tmp.write_text(json.dumps(v,indent=2,allow_nan=False)+'\n');tmp.replace(p)


def plan(cfg):
    return [dict(pi=pi,arm=a,solver=s,key=f'{pi:02d}-{a}-{s}') for pi in range(cfg['populations']) for a in cfg['arms'] for s in cfg['solvers']]


def worker(cfg,root,task):
    root=Path(root);started=time.perf_counter()
    with np.load(root/'initial.npz',allow_pickle=False) as z:initial=dict(z)
    d,counts=solve_case(cfg,initial,task['pi'],task['arm'],task['solver'])
    path=root/'cases'/(task['key']+'.npz');np.savez_compressed(path,**d)
    return dict(task,success=True,seconds=time.perf_counter()-started,segments=counts,sha256=sha(path))


def summarize(cfg,initial,cache):
    B=production_bounds(cfg['parameters']);n=cfg['cells'];lim=cfg['limits'];model=Equations(cfg).model
    Fbound=max(model.Fmax,float(initial['F'].max()));physical=np.r_[np.tile(B,n),np.full(n,Fbound)]
    scales=np.r_[np.tile(B,n),np.full(n,cfg['initial_ligand'])];checks=[]
    def check(name,value,limit):checks.append(dict(name=name,value=float(value),limit=float(limit),passed=bool(np.isfinite(value) and value<=limit)))
    maxima={k:0. for k in ['source_equality','physical_box','relative_budget','shared_spread','window_reconstruction','boundary_continuity','intervention_locality','prefix_equality','internal_prefix_equality','solver_path','solver_window']}
    times=np.arange(round(cfg['duration']/cfg['sample_interval'])+1)*cfg['sample_interval']
    for (pi,arm,solver),d in cache.items():
        y=d['state'];z=d['internal_state'];expected=np.r_[initial['x'][pi].ravel(),initial['F'][pi],np.zeros(2*n),initial['production'][pi],initial['degradation'][pi]]
        maxima['source_equality']=max(maxima['source_equality'],float(not np.array_equal(y[0],expected)),float(not np.array_equal(d['initial'],expected)))
        check(f'times/{pi}/{arm}/{solver}',float(not np.array_equal(times,d['times'])),0)
        check(f'finite/{pi}/{arm}/{solver}',float(not(np.isfinite(y).all() and np.isfinite(z).all())),0)
        for values in [y,z]:
            maxima['physical_box']=max(maxima['physical_box'],float((-values[:,:5*n]/physical).max()),float((values[:,:5*n]/physical-1).max()))
            P,D=values[:,-2],values[:,-1];origin=initial['initial_total'][pi]
            scale=np.maximum.reduce([np.full(len(P),origin),abs(P),abs(D)])
            maxima['relative_budget']=max(maxima['relative_budget'],float((abs(values[:,4*n:5*n].sum(-1)-origin-P+D)/scale).max()))
            maxima['shared_spread']=max(maxima['shared_spread'],float(np.ptp(values[:,4*n:5*n],axis=-1).max()))
        maxima['boundary_continuity']=max(maxima['boundary_continuity'],float(abs(d['boundary_before']-d['boundary_after']).max()))
        for ti,t in enumerate(cfg['readout_times']):
            hi=round(t/cfg['sample_interval']);lo=round((t-cfg['readout_window'])/cfg['sample_interval'])
            avg=(y[hi,5*n:7*n]-y[lo,5*n:7*n]).reshape(n,2)/cfg['readout_window']
            maxima['window_reconstruction']=max(maxima['window_reconstruction'],float(abs(avg-d['window_GN'][ti]).max()))
        diff=d['rhs'][0]-cache[(pi,'sham',solver)]['rhs'][0];allowed=np.zeros(len(diff),bool);allowed[3:4*n:4]=True
        maxima['intervention_locality']=max(maxima['intervention_locality'],float(abs(diff[~allowed]).max()))
        if arm.endswith('_withdraw'):
            hold=cache[(pi,arm.replace('_withdraw','_hold'),solver)];mask=times<=cfg['pulse_end']
            maxima['prefix_equality']=max(maxima['prefix_equality'],float(not np.array_equal(y[mask],hold['state'][mask])))
            mask1=d['internal_times']<=cfg['pulse_end'];mask2=hold['internal_times']<=cfg['pulse_end']
            maxima['internal_prefix_equality']=max(maxima['internal_prefix_equality'],float(not(np.array_equal(d['internal_times'][mask1],hold['internal_times'][mask2]) and np.array_equal(z[mask1],hold['internal_state'][mask2]))))
        if solver=='BDF':
            other=cache[(pi,arm,'Radau')]
            maxima['solver_path']=max(maxima['solver_path'],float(abs((y[:,:5*n]-other['state'][:,:5*n])/scales).max()))
            maxima['solver_window']=max(maxima['solver_window'],float(abs((d['window_GN']-other['window_GN'])/B[:2]).max()))
    for name,limit in [('source_equality',lim['source_equality']),('physical_box',lim['physical_box']),('relative_budget',lim['relative_budget']),('shared_spread',lim['shared_spread']),('window_reconstruction',lim['independent_window']),('boundary_continuity',0),('intervention_locality',0),('prefix_equality',0),('internal_prefix_equality',0),('solver_path',lim['normalized_solver_path']),('solver_window',lim['solver_window'])]:check(name,maxima[name],limit)
    result=readouts(cfg,initial,cache)
    disagreements=sum(np.count_nonzero(np.array(result[k])[0]!=np.array(result[k])[1]) for k in ['codes','effective','held_effective','held_sustained','recovered','persisted','unresolved','ineffective'])
    check('solver_decision_disagreements',disagreements,lim['solver_decision_disagreements'])
    check('source_ligand_uniform',np.ptp(initial['F'],axis=-1).max(),lim['shared_spread'])
    check('low_input_below_branch_ends',cfg['low_gain']*Fbound,min(cfg['fold_rationale']['G_lower_fold'],cfg['fold_rationale']['coactive_lower_fold']))
    check('high_input_above_N_branch_end',cfg['fold_rationale']['N_upper_fold'],cfg['high_offset'])
    return dict(version=cfg['version'],complete=True,numerical_pass=all(c['passed'] for c in checks),
        numerical_checks=checks,readouts=result,rows=response_rows(cfg,result),endogenous_ligand_bound=Fbound,
        new_developmental_histories=0,populations=cfg['populations'],trajectory_count=len(cache),solver_segments=2*len(cache),
        scope=cfg['scope'],cue_effectiveness_is_numerical_gate=False)


def run(protocol,output,accuracy_root):
    cfg=json.loads(Path(protocol).read_text());parent=Path(cfg['parent']['root']);accuracy=Path(accuracy_root)
    ar=json.loads((accuracy/'result.json').read_text());aa=json.loads((accuracy/'independent_audit.json').read_text())
    if not(ar.get('numerical_pass') and aa.get('qualified')):raise ValueError('Accuracy prerequisite not qualified')
    for f,pin in cfg['parent']['hashes'].items():
        if sha(parent/f)!=pin:raise ValueError('Changed parent '+f)
    tasks=plan(cfg)
    if len(tasks)!=cfg['maximum_integrations']:raise ValueError('Changed bounded task count')
    root=Path(output);root.mkdir(parents=True,exist_ok=False);(root/'cases').mkdir();shutil.copyfile(protocol,root/'registration.json')
    paths=[REPO/p for p in ['embryo/formed_profile_challenge.py','embryo/identity_state_map.py','embryo/progenitor_formation.py','embryo/noise_formation.py','embryo/tristable.py','benchmarks/stage_response/formed_profile_challenge.py','benchmarks/stage_response/formed_profile_challenge_audit.py','benchmarks/stage_response/source_snapshot.py','tests/test_formed_profile_challenge.py','tests/test_formed_profile_challenge_audit.py']]
    pins=snapshot_sources(paths,REPO,root/'source');write(root/'sources.json',pins)
    write(root/'launch.json',dict(tasks=tasks,protocol_sha256=sha(root/'registration.json'),accuracy_root=str(accuracy),
        accuracy_hashes={f:sha(accuracy/f) for f in ['registration.json','result.json','independent_audit.json']},
        python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,workers=cfg['workers'],threads_per_worker=1))
    with np.load(parent/'arrays.npz',allow_pickle=False) as z:initial=extract_initial(cfg,z)
    np.savez_compressed(root/'initial.npz',**initial);started=time.perf_counter();records=[]
    with ProcessPoolExecutor(max_workers=cfg['workers'],mp_context=get_context('spawn')) as pool:
        futures={pool.submit(worker,cfg,str(root),t):t for t in tasks}
        for future in as_completed(futures):
            try:records.append(future.result())
            except Exception as error:
                write(root/'failure.json',dict(task=futures[future],error=repr(error),completed=len(records)))
                for pending in futures:pending.cancel()
                raise
            write(root/'progress.json',dict(phase='integrating',complete=False,completed=len(records),total=len(tasks),elapsed_seconds=time.perf_counter()-started))
    cache={}
    for t in tasks:
        with np.load(root/'cases'/(t['key']+'.npz'),allow_pickle=False) as z:cache[(t['pi'],t['arm'],t['solver'])]=dict(z)
    result=summarize(cfg,initial,cache)
    if any(sha(REPO/p)!=pin for p,pin in pins.items()):raise ValueError('Source changed during execution')
    records.sort(key=lambda t:t['key'])
    result.update(cases=records,elapsed_seconds=time.perf_counter()-started,protocol_sha256=sha(root/'registration.json'),
        artifact_hashes={p.name:sha(p) for p in root.iterdir() if p.suffix in ['.json','.npz'] and p.name!='progress.json'})
    write(root/'result.json',result);write(root/'progress.json',dict(phase='complete_audit_pending',complete=False,elapsed_seconds=result['elapsed_seconds']))
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--protocol',default='docs/formed_profile_challenge_protocol.json');p.add_argument('--output',required=True);p.add_argument('--accuracy-root',required=True)
    args=p.parse_args();r=run(args.protocol,args.output,args.accuracy_root)
    print(json.dumps(dict(numerical_pass=r['numerical_pass'],elapsed_seconds=r['elapsed_seconds'])))
