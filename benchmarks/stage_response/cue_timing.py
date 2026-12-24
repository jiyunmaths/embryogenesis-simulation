"""Matched finite reception pulses before/after uniform preconditioning."""
from __future__ import annotations
import argparse,copy,json,multiprocessing,os,shutil,time
from concurrent.futures import ProcessPoolExecutor,as_completed
from datetime import datetime,timezone
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from embryo.formation_assay import VectorReception,cue_vector,observation,plan,population_summary,trajectory
from embryo.network_formation import REPO,case,cell_fields,digest,initial,make_model,read,require,write_new


def configurations(spec,base):
    require(spec['version']=='cue-timing-v1' and spec['start_times']==dict(early=0.,delayed=100.),'Changed timing design')
    require(spec['cells']==16 and spec['amplitudes']==[.03,.1] and spec['seeds']==list(range(11001,11013)),'Changed bounded matrix')
    require(spec['pulse_duration']==10. and spec['post_pulse_duration']==90. and spec['late_window']==20. and spec['workers']==2,'Changed exposure or replication')
    for k in ['cells','amplitudes','seeds']:require(base[k]==spec[k],'Changed paired parent '+k)
    require(base['cue']['end']==10. and base['duration']==100. and base['late_window']==20. and base['epsilon']==0. and base['capacity_per_cell']==1.,'Changed preparation')
    early=copy.deepcopy(base);delayed=copy.deepcopy(base)
    expected={v:dict(method=v,rtol=1e-13,atol=1e-16) for v in ['BDF','Radau']}
    require(spec['new_variants']==expected,'Changed predeclared new-run accuracy')
    delayed['variants']=copy.deepcopy(spec['new_variants'])
    for c in [early,delayed]:
        require(len(plan(c,'prefix'))==len(plan(c,'suffix'))==100,'Unexpected matrix size')
        for seed in spec['seeds']:
            for a in spec['amplitudes']:cue_vector(c,seed,a)
    return dict(early=early,delayed=delayed)


def prep_key(task):return f"{task['context']}-a0000-szero-{task['variant']}-suffix"


def segment_start(task,cfg,root):
    root=Path(root)
    if task['stage']=='prefix':return case(root/'early',prep_key(task))['state'][-1].copy()
    return case(root/'delayed',task['parent'])['state'][-1].copy()


def solve_delayed(task,cfg,root):
    root=Path(root);started=time.perf_counter();w,raw,z=cue_vector(cfg,task['seed'],task['sigma']);active=w if task['stage']=='prefix' else np.ones(cfg['cells']);m=VectorReception(cfg,task['context'],active);variant=cfg['variants'][task['variant']]
    y0=segment_start(task,cfg,root);begin,end=(100.,110.) if task['stage']=='prefix' else (110.,200.)
    sol=solve_ivp(m.rhs,(begin,end),y0,method=variant['method'],rtol=variant['rtol'],atol=variant['atol'],max_step=cfg['max_step'],jac=m.jacobian,dense_output=True)
    require(sol.success and sol.t[-1]==end,task['key']+': '+sol.message);times=np.linspace(begin,end,round((end-begin)/cfg['max_step'])+1);y=sol.sol(times).T;y[0]=sol.y[:,0];y[-1]=sol.y[:,-1]
    require(np.isfinite(y).all() and np.isfinite(sol.y).all(),'Nonfinite path');path=root/'delayed'/'cases'/f"{task['key']}.npz";require(not path.exists(),'Preserve saved path')
    np.savez_compressed(path,times=times,state=y,internal_times=sol.t,internal_state=sol.y.T,initial=y0,weights=w,active_weights=active,raw_draw=raw,centered_draw=z)
    record=dict(task,solver=variant,success=True,nfev=sol.nfev,njev=sol.njev,nlu=sol.nlu,seconds=time.perf_counter()-started,sha256=digest(path));write_new(path.with_suffix('.json'),record);return record


def summarize_branch(root,cfg,timing,offset,records):
    root=Path(root);sub=root/timing;tasks=plan(cfg,'suffix');cache={t['key']:trajectory(sub,t) for t in tasks};checks=[];outcomes=[];n=cfg['cells'];L=cfg['limits'];primary=cfg['primary_variant']
    def gate(name,value,limit):checks.append(dict(name=name,value=float(value),limit=limit,passed=bool(np.isfinite(value) and value<=limit)))
    for task in tasks:
        key=task['key'];d=cache[key];p,q=case(sub,task['parent']),case(sub,key);w,raw,z=cue_vector(cfg,task['seed'],task['sigma']);model=VectorReception(cfg,task['context'],w);size=model.n_variables
        wanted=initial(cfg,task['context'],'uniform') if timing=='early' else case(root/'early',prep_key(task))['state'][-1]
        gate(key+':initial',float(not all(np.array_equal(wanted,x) for x in [p['initial'],p['state'][0],p['internal_state'][0]])),0.)
        gate(key+':fork',float(not all(np.array_equal(p['state'][-1],x) for x in [q['initial'],q['state'][0],q['internal_state'][0]])),0.)
        gate(key+':switch',max(abs(p['internal_times'][-1]-(offset+10)),abs(q['internal_times'][0]-(offset+10))),0.)
        gate(key+':grid',float(not np.array_equal(d['times'],np.linspace(offset,offset+100,401))),0.)
        gate(key+':internal-order',float(not np.all(np.diff(d['internal_times'])>0)),0.)
        gate(key+':step',max(0.,float(np.diff(d['internal_times']).max()-.25-1e-12)),0.)
        for label,y in [('internal',d['internal_state']),('sampled',d['state'])]:
            gate(key+':box-'+label,max(0.,float(np.max(-y[:,:size]/model.upper_bounds)),float(np.max(y[:,:size]/model.upper_bounds-1))),L['physical_box'])
            amount=y[:,4*n:5*n].sum(1) if task['context']=='local' else n*y[:,4*n];origin=n*cfg['initial_ligand_concentration'];P,D=y[:,-2],y[:,-1]
            gate(key+':budget-'+label,np.max(abs(amount-origin-P+D)/np.maximum.reduce([np.full(len(y),origin),abs(P),abs(D)])),L['budget'])
        for stage,data in [('prefix',p),('suffix',q)]:
            wanted_cue=dict(weights=w,raw_draw=raw,centered_draw=z,active_weights=w if stage=='prefix' else np.ones(n))
            gate(key+':cue-'+stage,float(not all(np.array_equal(data[k],v) for k,v in wanted_cue.items())),0.)
        other_context='well_mixed' if task['context']=='local' else 'local';other_key=key.replace(task['context']+'-',other_context+'-',1);other_task=next(t for t in tasks if t['key']==other_key)
        gate(key+':paired-cue',float(not np.array_equal(w,case(sub,other_task['parent'])['weights'])),0.)
        gate(key+':matched-timing-cue',float(not np.array_equal(w,case(root/('delayed' if timing=='early' else 'early'),task['parent'])['weights'])),0.)
        if task['variant']!=primary:
            primary_key=key.replace('-'+task['variant']+'-','-'+primary+'-');other=cache[primary_key]['state'][:,:size]
            gate(key+':path',np.max(abs(d['state'][:,:size]-other)/model.upper_bounds),L['normalized_path']);eligible=(d['state'][:,:size]>L['log_floor']*model.upper_bounds)&(other>L['log_floor']*model.upper_bounds)
            gate(key+':positive-log',np.max(abs(np.log(d['state'][:,:size][eligible])-np.log(other[eligible])),initial=0.),L['positive_log_path'])
        if task['seed'] is None:
            B=make_model(cfg,'well_mixed',1).upper_bounds;fields=cell_fields(d['state'],task['context'],n)
            gate(key+':uniformity',np.max(np.ptp(fields/B,axis=1)),L['uniformity']);gate(key+':common-reference',np.max(abs(fields-cell_fields(cache[other_key]['state'],other_context,n))/B),L['uniform_reference'])
        relative=dict(times=d['times']-offset,state=d['state']);o=observation(relative,task['context'],cfg)
        outcomes.append(dict(timing=timing,**{k:task[k] for k in ['key','context','variant','sigma','seed']},**o,weights=w.tolist(),realized_gain_sd=float(w.std()),minimum_gain=float(w.min()),maximum_gain=float(w.max())))
        if task['variant']!=primary:
            ref=observation(dict(times=cache[primary_key]['times']-offset,state=cache[primary_key]['state']),task['context'],cfg)
            gate(key+':formation-agreement',float(o['formed']!=ref['formed']),0.)
            gate(key+':band-agreement',float(any(o[k]!=ref[k] for k in ['final_band_codes','late_minimum_band_counts','late_maximum_band_counts','late_band_stable_cells'])),0.)
    rows,paired=population_summary(outcomes,cfg)
    return dict(complete=True,numerical_checks_passed=all(c['passed'] for c in checks),checks=checks,failed_checks=[c for c in checks if not c['passed']],outcomes=outcomes,population_summary=rows,paired_transport=paired,cases=records,evaluated_segments=len(records),represented_trajectories=len(tasks),start_time=offset,late_interval=[offset+80,offset+100])


def timing_pairs(results,spec):
    rows=[]
    for variant in ['BDF','Radau']:
        for sigma in spec['amplitudes']:
            for context in ['local','well_mixed']:
                pairs=[]
                for seed in spec['seeds']:
                    early,late=[next(o for o in results[t]['outcomes'] if (o['variant'],o['sigma'],o['context'],o['seed'])==(variant,sigma,context,seed)) for t in ['early','delayed']]
                    pairs.append(dict(seed=seed,early_formed=early['formed'],delayed_formed=late['formed'],formation_difference=int(late['formed'])-int(early['formed']),band_fraction_difference=((np.array(late['final_band_counts'])-np.array(early['final_band_counts']))/spec['cells']).tolist()))
                rows.append(dict(variant=variant,sigma=sigma,context=context,seed_pairs=pairs,both=sum(v['early_formed'] and v['delayed_formed'] for v in pairs),early_only=sum(v['early_formed'] and not v['delayed_formed'] for v in pairs),delayed_only=sum(v['delayed_formed'] and not v['early_formed'] for v in pairs),neither=sum(not v['early_formed'] and not v['delayed_formed'] for v in pairs),mean_formation_difference=float(np.mean([v['formation_difference'] for v in pairs])),mean_band_fraction_difference=np.mean([v['band_fraction_difference'] for v in pairs],axis=0).tolist()))
    return rows


def run(protocol,root):
    protocol=Path(protocol).resolve();spec=read(protocol);root=Path(root);require(not root.exists(),'Preserve previous output')
    for path,pin in spec['parent_pins'].items():require(digest(path)==pin,'Changed parent '+path)
    parent=Path(spec['parent_root']);old=read(parent/'result.json');parentreg=read(parent/'registration.json');base=parentreg['protocol']
    require(old['complete'] and old['numerical_checks_passed'] and read(parent/'independent_audit.json')['passed'],'Unqualified early parent')
    for p,h in parentreg['sources_sha256'].items():require(digest(p)==h,'Changed fixed producer '+p)
    configs=configurations(spec,base);tasks={s:plan(base,s) for s in ['prefix','suffix']};all_tasks=tasks['prefix']+tasks['suffix']
    paths=[protocol,Path(__file__).resolve(),REPO/'docs/cue_timing.md',REPO/'tests/test_cue_timing.py',REPO/'embryo/formation_assay.py',REPO/'embryo/ligand_pulse.py',REPO/'embryo/network_formation.py',REPO/'embryo/spatial_ligand.py',REPO/'embryo/tristable.py',REPO/'benchmarks/stage_response/cue_timing_audit.py',REPO/'benchmarks/stage_response/cue_timing_report.py',REPO/'benchmarks/stage_response/cue_timing_execute.py']
    pins={str(p):digest(p) for p in paths};root.mkdir(parents=True);(root/'source').mkdir()
    for i,p in enumerate(paths):shutil.copyfile(p,root/'source'/f'{i:02d}-{p.name}')
    for name in configs:(root/name/'cases').mkdir(parents=True)
    write_new(root/'registration.json',dict(registered_at_utc=datetime.now(timezone.utc).isoformat(),protocol=spec,configurations=configs,sources_sha256=pins,tasks=all_tasks,preparations={f'{ctx}-{v}':prep_key(dict(context=ctx,variant=v)) for ctx in base['contexts'] for v in base['variants']}))
    records=dict(early=[],delayed=[])
    for task in all_tasks:
        record=next(o for o in old['cases'] if o['key']==task['key']);require(record['solver']==base['variants'][task['variant']],'Unexpected early precision override');require(digest(parent/'cases'/f"{task['key']}.npz")==record['sha256'],'Changed early path');require(read(parent/'cases'/f"{task['key']}.json")==record,'Changed early record')
        for ext in ['.npz','.json']:(root/'early'/'cases'/(task['key']+ext)).symlink_to((parent/'cases'/(task['key']+ext)).resolve())
        records['early'].append(record)
    for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS']:os.environ[k]='1'
    started=time.perf_counter()
    with ProcessPoolExecutor(max_workers=2,mp_context=multiprocessing.get_context('spawn')) as pool:
        for stage in ['prefix','suffix']:
            futures={pool.submit(solve_delayed,t,configs['delayed'],str(root)):t for t in tasks[stage]}
            for future in as_completed(futures):
                try:records['delayed'].append(future.result())
                except Exception as e:
                    write_new(root/'failure.json',dict(task=futures[future],error=repr(e),completed=len(records['delayed'])))
                    for pending in futures:pending.cancel()
                    raise
                progress=dict(completed=len(records['delayed']),total=200,reused_segments=200,stage=stage,elapsed_seconds=time.perf_counter()-started,last=records['delayed'][-1]['key']);tmp=root/'progress.tmp';tmp.write_text(json.dumps(progress,indent=2)+'\n');tmp.replace(root/'progress.json')
                if len(records['delayed'])%20==0:print(json.dumps(progress),flush=True)
    require(all(digest(p)==h for p,h in pins.items()),'Source changed during run');results={name:summarize_branch(root,c,name,spec['start_times'][name],records[name]) for name,c in configs.items()}
    for name,result in results.items():write_new(root/name/'result.json',result)
    summary=dict(complete=True,numerical_checks_passed=all(r['numerical_checks_passed'] for r in results.values()),failed_checks=[dict(timing=name,**c) for name,r in results.items() for c in r['failed_checks']],numerical_gate_count=sum(len(r['checks']) for r in results.values()),population_summary=[dict(timing=name,**v) for name,r in results.items() for v in r['population_summary']],paired_timing=timing_pairs(results,spec),new_segments=200,reused_segments=200,evaluated_segments=400,represented_trajectories=200,root_calls=0,fits=0,new_developmental_histories=0,experimental_comparison_performed=False,elapsed_seconds=time.perf_counter()-started,child_hashes={name:digest(root/name/'result.json') for name in configs})
    write_new(root/'result.json',summary);write_new(root/'completion.json',dict(result_sha256=digest(root/'result.json'),registration_sha256=digest(root/'registration.json')));print(json.dumps({k:summary[k] for k in ['complete','numerical_checks_passed','failed_checks','elapsed_seconds']},indent=2),flush=True);return summary

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--protocol',type=Path,required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--execute',action='store_true');args=p.parse_args();require(args.execute,'Read protocol and pass --execute');run(args.protocol,args.output)
