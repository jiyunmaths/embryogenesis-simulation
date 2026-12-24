"""Fresh formation followed by all-cell common-garden and division tests."""
from __future__ import annotations

import argparse
import hashlib
import json
import platform
import shutil
import time
from concurrent.futures import ProcessPoolExecutor,as_completed
from multiprocessing import get_context
from pathlib import Path

import numpy as np
import scipy

from benchmarks.stage_response.source_snapshot import snapshot_sources
from embryo.fresh_identity_formation import simulate,validate as validate_formation
from embryo.identity_common_garden import (Equations,divide,initialize,invariant_bounds,
    physical_scales,signal,solve_case,validate as validate_garden)
from embryo.noise_formation import activity_bands
from embryo.progenitor_formation import production_bounds

REPO=Path(__file__).resolve().parents[2]


def clean(value):
    if isinstance(value,np.ndarray):return clean(value.tolist())
    if isinstance(value,np.generic):return clean(value.item())
    if isinstance(value,dict):return {key:clean(item) for key,item in value.items()}
    if isinstance(value,(list,tuple)):return [clean(item) for item in value]
    if isinstance(value,float) and not np.isfinite(value):return None
    return value


def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda:stream.read(8*1024*1024),b''):h.update(block)
    return h.hexdigest()


def write(path,value):
    path=Path(path);temporary=path.with_suffix(path.suffix+'.tmp')
    temporary.write_text(json.dumps(clean(value),indent=2,allow_nan=False)+'\n');temporary.replace(path)


def stage_config(cfg,stage):
    return dict(cfg[stage],parameters=cfg['parameters'],ligand_parameters=cfg['ligand_parameters'],
                initial_cell=cfg['initial_cell'],common_signal=cfg['common_signal'])


def source_names(cfg):
    return ['embryo/fresh_identity_formation.py','embryo/identity_common_garden.py',
        'benchmarks/stage_response/fresh_identity.py','benchmarks/stage_response/fresh_identity_readouts.py',
        'benchmarks/stage_response/fresh_identity_audit.py','benchmarks/stage_response/fresh_identity_precheck.py',
        'benchmarks/stage_response/fresh_identity_plot.py','tests/test_fresh_identity_formation.py',
        'tests/test_identity_common_garden.py','tests/test_fresh_identity_audit.py',
        'tests/test_fresh_identity_readouts.py','tests/test_fresh_identity_runner.py',
        'docs/fresh_identity_protocol.json','docs/fresh_identity.md','docs/fresh_identity_precheck.json',
        'embryo/noise_formation.py','embryo/tristable.py','embryo/progenitor_formation.py',
        'embryo/formation_feedback_control.py','embryo/identity_state_map.py',
        'benchmarks/stage_response/source_snapshot.py']


def plan(cfg):
    g=cfg['garden']
    tasks=[dict(source_clock=ci,pi=pi,context=context,count=count,solver=solver,naive=False,
        key=f'c{ci}-{pi:02d}-{context}-{count}-{solver}')
        for ci in range(2) for pi in range(g['populations']) for context in g['contexts']
        for count in g['counts'] for solver in g['solvers']]
    tasks.extend(dict(source_clock=0,pi=0,context=context,count=count,solver=solver,naive=True,
        key=f'naive-{context}-{count}-{solver}') for context in g['contexts']
        for count in g['counts'] for solver in g['solvers'])
    return tasks


def formation_worker(cfg,root,bi):
    root=Path(root);f=stage_config(cfg,'formation');started=time.perf_counter()
    def progress(t):write(root/f'formation-batch-{bi}-progress.json',dict(time=t,complete=False,elapsed_seconds=time.perf_counter()-started))
    data=simulate(f,f['batches'][bi],progress)
    path=root/f'formation-batch-{bi}.npz';np.savez_compressed(path,**data)
    write(root/f'formation-batch-{bi}-progress.json',dict(time=f['duration'],complete=True,elapsed_seconds=time.perf_counter()-started))
    return dict(batch_index=bi,ids=f['batches'][bi]['ids'],seconds=time.perf_counter()-started,sha256=sha(path))


def merge_formation(root,cfg):
    axes={name:3 for name in ['state','ligand','block_GN','integral_GN','production','degradation','window_GN','old_state','old_ligand']}
    axes.update(last_xi=2,last_bridge=1,hits=2,correction=2,upper_hits=2,initial_total=1,
        final_state=2,final_ligand=2,final_production=2,final_degradation=2,ids=0)
    result={}
    for bi in range(len(cfg['formation']['batches'])):
        with np.load(Path(root)/f'formation-batch-{bi}.npz',allow_pickle=False) as data:
            values=dict(data)
        if not result:result=values;continue
        for name,value in values.items():
            if name in axes:result[name]=np.concatenate([result[name],value],axis=axes[name])
            elif name.startswith('max_'):result[name]=np.maximum(result[name],value)
            elif name=='all_physical':result[name]=result[name]&value
            elif not np.array_equal(result[name],value):raise ValueError('Inconsistent formation batch metadata '+name)
    expected=np.arange(cfg['formation']['populations'])
    if not np.array_equal(result['ids'],expected):raise ValueError('Formation batch IDs must cover every registered preparation exactly once in order')
    return result


def formation_checks(cfg,data):
    f=stage_config(cfg,'formation');lim=cfg['formation_limits'];B=production_bounds(cfg['parameters']);n=f['cells'];checks=[]
    def check(name,value,limit=0.):checks.append(dict(name=name,value=float(value),limit=float(limit),passed=bool(np.isfinite(value) and value<=limit)))
    check('initial_cells',not np.array_equal(data['state'][:,0],np.broadcast_to(cfg['initial_cell'],data['state'][:,0].shape)),lim['initial_equality'])
    check('initial_ligand',not np.array_equal(data['ligand'][:,0],np.full_like(data['ligand'][:,0],f['initial_ligand'])),lim['initial_equality'])
    for key in ['production','degradation','integral_GN','block_GN']:check('initial_zero/'+key,abs(data[key][:,0]).max(),lim['initial_equality'])
    check('physical_all_steps',not np.asarray(data['all_physical']).all())
    for key in ['state','ligand','production','degradation','integral_GN','block_GN','window_GN']:check('finite/'+key,not np.isfinite(data[key]).all())
    x,F=data['state'],data['ligand'];check('physical_sampled',max(0.,float(-x.min()),float((x[...,3]-1).max()),float(-F.min())))
    check('all_step_ligand_budget',data['max_budget'].max(),lim['relative_ligand_budget'])
    Q=F.sum(-1);P,D=data['production'],data['degradation'];origin=np.broadcast_to(data['initial_total'][None,None],Q.shape)
    denominator=np.maximum.reduce([origin,abs(P),abs(D)])
    check('sampled_ligand_budget',(abs(Q-origin-P+D)/denominator).max(),lim['relative_ligand_budget'])
    check('shared_ligand',data['max_shared'].max(),lim['shared_spread'])
    check('noiseoff_root_motion',data['max_noiseoff_root_motion'].max(),lim['noiseoff_root_motion'])
    for key in ['max_noiseoff_cell_spread','max_noiseoff_preparation_spread']:check(key,data[key].max(),lim['shared_spread'])
    for ri in range(2):
        check(f'projection_hits/{ri}',(data['hits'][ri]/(data['steps'][ri]*n)).max(),lim['projection_hit_fraction'])
        check(f'projection_rate/{ri}',(data['correction'][ri]/(n*f['duration']*B)).max(),lim['normalized_projection_rate'])
        check(f'noiseoff_projection/{ri}',data['hits'][ri,1].max())
    windows=data['window_GN'];codes=activity_bands(windows[...,0],windows[...,1],B[:2])
    fractions=np.stack([(codes==code).mean((-2,-1)) for code in range(4)],-1)
    means=(windows/B[:2]).mean((-3,-2))
    check('paired_band_fraction',abs(fractions[0]-fractions[1]).max(),lim['fine_coarse_band_fraction'])
    check('paired_mean_GN',abs(means[0]-means[1]).max(),lim['fine_coarse_mean_GN'])
    opposing=((codes==0).sum(-1)>=2)&((codes==1).sum(-1)>=2);retained=opposing.all(1)
    check('paired_retained_fraction',abs(retained[0].mean(-1)-retained[1].mean(-1)).max(),lim['retained_fraction_step_difference'])
    decisions=retained.sum(-1)>=6
    check('condition_decision_disagreements',np.count_nonzero(decisions[0]!=decisions[1]),lim['condition_decision_disagreements'])
    for wi,time in enumerate(f['readout_times']):
        hi=round(time/f['sample_interval']);lo=round((time-f['readout_window'])/f['sample_interval'])
        block=data['block_GN'][:,lo+1:hi+1].mean(1)
        quad=(data['integral_GN'][:,hi]-data['integral_GN'][:,lo])/f['readout_window']
        check(f'window_from_blocks/{wi}',abs(block-windows[:,wi]).max(),lim['window_reconstruction'])
        check(f'window_from_primitive/{wi}',abs(quad-windows[:,wi]).max(),lim['window_reconstruction'])
    return checks


def naive_initial(cfg):
    n=cfg['garden']['cells']
    return dict(x=np.broadcast_to(np.asarray(cfg['initial_cell']),(1,1,n,4)).copy(),
        F=np.full((1,1,n),cfg['common_signal']),capacities=np.ones(n))


def garden_worker(cfg,root,task):
    root=Path(root);started=time.perf_counter()
    filename='naive_initial.npz' if task['naive'] else'initial.npz'
    with np.load(root/filename,allow_pickle=False) as data:initial=dict(data)
    fields=['source_clock','pi','context','count','solver']
    case,diagnostics=solve_case(stage_config(cfg,'garden'),initial,*[task[name] for name in fields])
    path=root/'cases'/(task['key']+'.npz');np.savez_compressed(path,**case)
    return dict(task,success=True,seconds=time.perf_counter()-started,**diagnostics,sha256=sha(path))


def _case(root,key):
    with np.load(Path(root)/'cases'/(key+'.npz'),allow_pickle=False) as data:return dict(data)


def garden_checks(cfg,initial,naive,root):
    g=stage_config(cfg,'garden');lim=cfg['garden_limits'];checks=[]
    maxima={key:0. for key in ['source','physical_box','gene_budget','ligand_budget','rhs','signal',
        'event_mapping','event_conservation','boundary','prefix','solver_path','solver_window','window']}
    def update(key,value):maxima[key]=max(maxima[key],float(value))
    def check(name,value,limit=0.):checks.append(dict(name=name,value=float(value),limit=float(limit),passed=bool(np.isfinite(value) and value<=limit)))
    source_groups=[(False,ci,pi,initial) for ci in range(2) for pi in range(g['populations'])]
    source_groups.append((True,0,0,naive))
    for is_naive,ci,pi,source in source_groups:
      for context in g['contexts']:
        key=lambda count,solver:f'naive-{context}-{count}-{solver}' if is_naive else f'c{ci}-{pi:02d}-{context}-{count}-{solver}'
        group={(count,solver):_case(root,key(count,solver)) for count in g['counts'] for solver in g['solvers']}
        for (count,solver),case in group.items():
            suffix=key(count,solver);y0,meta0=initialize(source['x'][ci,pi],source['F'][ci,pi],source['capacities'])
            update('source',not np.array_equal(case['phase0_state'][0],y0))
            update('source',not np.array_equal(case['source_GNRE'],source['x'][ci,pi]))
            update('source',not np.array_equal(case['source_F'],source['F'][ci,pi]))
            last_y=None;last_meta=None
            for phase,(start,end) in enumerate(zip(g['segments'][:-1],g['segments'][1:])):
                pre=f'phase{phase}_';y=case[pre+'state'];z=case[pre+'internal_state'];times=case[pre+'times'];it=case[pre+'internal_times']
                if phase:
                    birth=count=='divided' and start in g['division_times']
                    expected,meta=divide(g,last_y,last_meta) if birth else(last_y.copy(),{name:value.copy() for name,value in last_meta.items()})
                    boundary=f'boundary{phase-1}_'
                    update('event_mapping',not np.array_equal(expected,y[0]))
                    update('event_mapping',not np.array_equal(case[boundary+'state_before'],last_y))
                    update('event_mapping',not np.array_equal(case[boundary+'state_after'],expected))
                    for name,value in last_meta.items():update('event_mapping',not np.array_equal(case[boundary+name+'_before'],value))
                    for name,value in meta.items():update('event_mapping',not np.array_equal(case[boundary+name+'_after'],value))
                    if birth:
                        n0=len(last_meta['capacities']);n1=len(meta['capacities']);a=last_meta['capacities'][:,None]*last_y[:4*n0].reshape(n0,4)[:,:3]
                        b=(meta['capacities'][:,None]*expected[:4*n1].reshape(n1,4)[:,:3]).reshape(n0,2,3).sum(1)
                        f0=last_meta['capacities']*last_y[4*n0:5*n0];f1=(meta['capacities']*expected[4*n1:5*n1]).reshape(n0,2).sum(1)
                        update('event_conservation',max(abs(a-b).max(),abs(f0-f1).max(),abs(last_meta['capacities'].sum()-meta['capacities'].sum())))
                    else:update('boundary',abs(expected-last_y).max())
                else:meta=meta0
                for name,value in meta.items():update('source',not np.array_equal(case[pre+name],value))
                eq=Equations(g,meta);n=eq.n;S=signal(g,context,(start+end)/2)
                expected_times=np.arange(round(start/g['sample_interval']),round(end/g['sample_interval'])+1)*g['sample_interval']
                check('sample_clock/'+suffix+'/'+str(phase),not np.array_equal(times,expected_times))
                check('finite/'+suffix+'/'+str(phase),not(np.isfinite(y).all() and np.isfinite(z).all()))
                check('adaptive_clock/'+suffix+'/'+str(phase),not(np.isfinite(it).all() and it[0]==start and it[-1]==end and(np.diff(it)>0).all()))
                upper=invariant_bounds(eq,y[0]);update('source',not np.array_equal(case[pre+'physical_upper'],upper))
                update('source',not np.array_equal(case[pre+'initial'],y[0]))
                for values in [y,z]:
                    update('physical_box',max(0.,(-values[:,:5*n]/upper).max(),(values[:,:5*n]/upper-1).max()))
                    x=values[:,:4*n].reshape(len(values),n,4)
                    P=values[:,7*n:10*n].reshape(len(values),n,3);D=values[:,10*n:13*n].reshape(len(values),n,3)
                    origin=meta['GNR_origin'];denominator=np.maximum.reduce([np.broadcast_to(origin,P.shape),abs(P),abs(D)])
                    update('gene_budget',(abs(meta['capacities'][None,:,None]*x[:,:,:3]-origin-P+D)/denominator).max())
                    FP,FD=values[:,13*n:14*n],values[:,14*n:15*n];originF=meta['F_origin'];denominator=np.maximum.reduce([np.broadcast_to(originF,FP.shape),abs(FP),abs(FD)])
                    update('ligand_budget',(abs(meta['capacities']*values[:,4*n:5*n]-originF-FP+FD)/denominator).max())
                update('rhs',abs(np.stack([eq.rhs(t,row,S) for t,row in zip(times,y)])-case[pre+'rhs']).max())
                update('signal',abs(case[pre+'signal']-S).max())
                if solver=='BDF':
                    other=group[(count,'Radau')]
                    update('solver_path',abs((y[:,:5*n]-other[pre+'state'][:,:5*n])/physical_scales(eq)).max())
                last_y=y[-1].copy();last_meta=meta
            base=group[('undivided',solver)]
            for field in ['times','state','internal_times','internal_state']:update('prefix',not np.array_equal(case['phase0_'+field],base['phase0_'+field]))
            for wi,time in enumerate(g['readout_times']):
                phase=int(np.searchsorted(g['segments'][1:],time,side='left'));pre=f'phase{phase}_';n=len(case[pre+'capacities'])
                hi=round((time-g['segments'][phase])/g['sample_interval']);lo=round((time-g['readout_window']-g['segments'][phase])/g['sample_interval'])
                y=case[pre+'state'];GN=((y[hi,5*n:7*n]-y[lo,5*n:7*n])/g['readout_window']).reshape(n,2)
                update('window',abs(GN-case[f'w{wi}_GN']).max())
                update('window',abs(y[hi,:4*n].reshape(n,4)-case[f'w{wi}_GNRE']).max())
                update('window',abs(y[hi,4*n:5*n]-case[f'w{wi}_F']).max())
                update('event_mapping',not np.array_equal(y[hi],case[f'w{wi}_state']))
                for name in meta0:
                    update('event_mapping',not np.array_equal(case[pre+name],case[f'w{wi}_'+name]))
                if solver=='BDF':update('solver_window',abs((case[f'w{wi}_GN']-group[(count,'Radau')][f'w{wi}_GN'])/eq.B[:2]).max())
    limits=dict(source=0.,physical_box=lim['physical_box'],gene_budget=lim['relative_gene_budget'],ligand_budget=lim['relative_ligand_budget'],
        rhs=lim['independent_rhs'],signal=0.,event_mapping=lim['event_mapping'],event_conservation=lim['event_conservation'],boundary=0.,prefix=lim['prefix_equality'],
        solver_path=lim['solver_path'],solver_window=lim['solver_window'],window=lim['independent_window'])
    for key,value in maxima.items():check(key,value,limits[key])
    return checks


def run(protocol,output):
    from benchmarks.stage_response.fresh_identity_readouts import extract_initial,formation_readouts,garden_readouts
    from benchmarks.stage_response.fresh_identity_audit import audit_formation
    cfg=json.loads(Path(protocol).read_text());validate_formation(stage_config(cfg,'formation'));validate_garden(stage_config(cfg,'garden'))
    tasks=plan(cfg)
    if len(tasks)!=cfg['maximum_case_paths'] or 4*len(tasks)!=cfg['maximum_garden_segments']:raise ValueError('Changed bounded matrix')
    receipt=REPO/'docs/fresh_identity_precheck.json';precheck=json.loads(receipt.read_text())
    if not precheck.get('passed',precheck.get('qualified',False)):raise ValueError('Failed source-only precheck')
    if precheck['protocol_sha256']!=sha(protocol):raise ValueError('Precheck belongs to a different protocol')
    if precheck['generator_sha256']!=sha(REPO/'benchmarks/stage_response/fresh_identity_precheck.py'):
        raise ValueError('Changed source-only precheck generator')
    for name,pin in precheck.get('input_hashes',{}).items():
        if sha(REPO/name)!=pin:raise ValueError('Changed precheck input '+name)
    for label,spec in cfg['references'].items():
        for name,pin in spec['hashes'].items():
            if sha(Path(spec['root'])/name)!=pin:raise ValueError('Changed pinned '+label+'/'+name)
    root=Path(output);root.mkdir(parents=True,exist_ok=False);(root/'cases').mkdir()
    shutil.copyfile(protocol,root/'registration.json');shutil.copyfile(receipt,root/'precheck.json')
    pins=snapshot_sources([REPO/name for name in source_names(cfg)],REPO,root/'source');write(root/'sources.json',pins)
    write(root/'launch.json',dict(tasks=tasks,formation_batches=cfg['formation']['batches'],protocol_sha256=sha(root/'registration.json'),
        python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,workers=cfg['formation']['workers'],threads_per_worker=1))
    started=time.perf_counter();stage_times={};batch_records=[]
    write(root/'progress.json',dict(phase='formation',complete=False,completed=0,total=len(cfg['formation']['batches'])))
    with ProcessPoolExecutor(max_workers=cfg['formation']['workers'],mp_context=get_context('spawn')) as pool:
        futures={pool.submit(formation_worker,cfg,str(root),bi):bi for bi in range(len(cfg['formation']['batches']))}
        for future in as_completed(futures):
            try:batch_records.append(future.result())
            except Exception as error:
                write(root/'failure.json',dict(stage='formation',batch=futures[future],error=repr(error)))
                for pending in futures:pending.cancel()
                raise
            write(root/'progress.json',dict(phase='formation',complete=False,completed=len(batch_records),total=len(futures),elapsed_seconds=time.perf_counter()-started))
    formation=merge_formation(root,cfg);np.savez_compressed(root/'formation.npz',**formation)
    fchecks=formation_checks(cfg,formation);fresult=dict(complete=True,numerical_pass=all(c['passed'] for c in fchecks),checks=fchecks,classification=formation_readouts(cfg,formation))
    stage_times['formation']=time.perf_counter()-started;fresult.update(elapsed_seconds=stage_times['formation'],batches=sorted(batch_records,key=lambda r:r['batch_index']))
    write(root/'formation-result.json',fresult)
    independent=[]
    def check(name,value,limit=0.):independent.append(dict(name=name,value=float(value),limit=float(limit),passed=bool(np.isfinite(value) and value<=limit)))
    if fresult['numerical_pass']:audit_formation(cfg,formation,check)
    independent_pass=bool(independent) and all(c['passed'] for c in independent)
    write(root/'formation-independent-audit.json',dict(complete=True,qualified=independent_pass,checks=independent,
        formation_sha256=sha(root/'formation.npz'),new_integrations=0))
    if not(fresult['numerical_pass'] and independent_pass):
        result=dict(version=cfg['version'],complete=False,numerical_pass=False,formation=fresult,
            checks=fchecks,cases=[],trajectory_count=0,segments=0,solver_segments=0,elapsed_seconds=time.perf_counter()-started)
        write(root/'result.json',result);write(root/'failure.json',dict(stage='formation_qualification',producer_pass=fresult['numerical_pass'],independent_pass=independent_pass))
        write(root/'progress.json',dict(phase='formation_failed',complete=False,elapsed_seconds=result['elapsed_seconds']))
        return result
    initial=extract_initial(cfg,formation);naive=naive_initial(cfg)
    np.savez_compressed(root/'initial.npz',**initial);np.savez_compressed(root/'naive_initial.npz',**naive)
    del formation
    garden_started=time.perf_counter();records=[]
    write(root/'progress.json',dict(phase='gardens',complete=False,completed=0,total=len(tasks),elapsed_seconds=time.perf_counter()-started))
    with ProcessPoolExecutor(max_workers=cfg['garden']['workers'],mp_context=get_context('spawn')) as pool:
        futures={pool.submit(garden_worker,cfg,str(root),task):task for task in tasks}
        for future in as_completed(futures):
            try:records.append(future.result())
            except Exception as error:
                write(root/'failure.json',dict(stage='gardens',task=futures[future],error=repr(error),completed=len(records)))
                for pending in futures:pending.cancel()
                raise
            write(root/'progress.json',dict(phase='gardens',complete=False,completed=len(records),total=len(tasks),elapsed_seconds=time.perf_counter()-started))
    stage_times['gardens']=time.perf_counter()-garden_started
    write(root/'progress.json',dict(phase='summarizing',complete=False,completed=len(records),total=len(tasks),elapsed_seconds=time.perf_counter()-started))
    summary_started=time.perf_counter();gchecks=garden_checks(cfg,initial,naive,root);classified=garden_readouts(cfg,initial,root,precheck)
    disagreements=classified['solver_decision_disagreements'];limit=cfg['garden_limits']['solver_decision_disagreements']
    gchecks.append(dict(name='solver_decision_disagreements',value=disagreements,limit=limit,passed=disagreements<=limit))
    checks=[dict(c,name='formation/'+c['name']) for c in fchecks]+[dict(c,name='garden/'+c['name']) for c in gchecks]
    if any(sha(REPO/name)!=pin for name,pin in pins.items()):raise ValueError('Frozen scientific source changed during execution')
    records.sort(key=lambda r:r['key']);stage_times['summary']=time.perf_counter()-summary_started
    result=dict(version=cfg['version'],complete=True,numerical_pass=all(c['passed'] for c in checks),
        checks=checks,numerical_checks=checks,formation_checks=fchecks,garden_checks=gchecks,
        formation=fresult,formation_independent_check_count=len(independent),cases=records,
        trajectory_count=len(tasks),segments=4*len(tasks),solver_segments=4*len(tasks),
        elapsed_seconds=time.perf_counter()-started,stage_elapsed_seconds=stage_times,
        new_chemical_preparations=cfg['formation']['populations'],new_developmental_histories=0,
        protocol_sha256=sha(root/'registration.json'))
    result.update(classified)
    result['artifact_hashes']={p.name:sha(p) for p in root.iterdir() if p.suffix in ['.json','.npz'] and p.name not in ['progress.json','result.json']}
    write(root/'result.json',result);write(root/'progress.json',dict(phase='complete_audit_pending',complete=False,elapsed_seconds=result['elapsed_seconds']))
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--protocol',default='docs/fresh_identity_protocol.json');parser.add_argument('--output',required=True)
    args=parser.parse_args();result=run(args.protocol,args.output)
    print(json.dumps(dict(complete=result['complete'],numerical_pass=result['numerical_pass'],elapsed_seconds=result['elapsed_seconds'])))
    raise SystemExit(0 if result['numerical_pass'] else 1)
