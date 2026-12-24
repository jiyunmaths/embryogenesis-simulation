"""Run the registered eight-arm division-memory cube with bounded case storage."""
from __future__ import annotations

import argparse
import hashlib
import json
import platform
import shutil
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from multiprocessing import get_context
from pathlib import Path

import numpy as np
import scipy

from benchmarks.stage_response.source_snapshot import snapshot_sources
from embryo.division_memory import (Equations, clean, event_map, extract_initial,
    initial_state, invariant_bounds, metadata, physical_scales, readouts, solve_case,
    validate)

REPO=Path(__file__).resolve().parents[2]


def sha(path):
    digest=hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda:stream.read(8*1024*1024),b''):digest.update(block)
    return digest.hexdigest()


def write(path,value):
    path=Path(path);temporary=path.with_suffix(path.suffix+'.tmp')
    temporary.write_text(json.dumps(clean(value),indent=2,allow_nan=False)+'\n');temporary.replace(path)


def source_names(cfg):
    return ['embryo/division_memory.py','benchmarks/stage_response/division_memory.py',
        'benchmarks/stage_response/division_memory_audit.py',
        'benchmarks/stage_response/division_memory_precheck.py',
        'benchmarks/stage_response/division_memory_plot.py',
        'tests/test_division_memory.py','tests/test_division_memory_audit.py',
        'docs/division_memory_protocol.json','docs/division_memory.md',
        'docs/division_memory_precheck.json','embryo/tristable.py',
        'embryo/noise_formation.py','embryo/growing_local_transport.py',
        'benchmarks/stage_response/source_snapshot.py']


def plan(cfg):
    return [dict(source_clock=ci,pi=pi,context=context,count=count,arm=arm,solver=solver,
        key=f'c{ci}-{pi:02d}-{context}-{count}-{arm}-{solver}')
        for ci in range(2) for pi in range(cfg['populations'])
        for context in cfg['contexts'] for count in cfg['counts']
        for arm in cfg['interventions'] for solver in cfg['solvers']]


class CaseStore:
    def __init__(self,root):self.root=Path(root)
    def path(self,key):
        ci,pi,context,count,arm,solver=key
        return self.root/'cases'/f'c{ci}-{pi:02d}-{context}-{count}-{arm}-{solver}.npz'
    def __getitem__(self,key):
        with np.load(self.path(key),allow_pickle=False) as data:return dict(data)
    def readout_case(self,key):
        names=['post_capacities','post_target_indices','post_target_profiles','post_origin_amount',
            'post_state','post_signal','window_GN','root_distance','root_qualified']
        with np.load(self.path(key),allow_pickle=False) as data:
            return {name:data[name] for name in names if name in data}


def load_certificates(cfg):
    """Copy already qualified four-dimensional certificates, without new root fits."""
    root=Path(cfg['memory_reference']['root']);P=cfg['populations']
    shapes=dict(root_state=(4,),root_secondary_state=(4,),root_rhs=(4,),
        root_jacobian=(4,4),root_eigenvalues=(4,2),root_qualified=())
    out={key:np.empty((2,P,2)+shape,dtype=bool if key=='root_qualified' else float)
         for key,shape in shapes.items()}
    hashes=np.empty((2,P,2),dtype='U64')
    manifest=json.loads((root/'manifest.json').read_text())['files']
    for ci in range(2):
      for pi in range(P):
       for fi,profile in enumerate(cfg['profiles']):
        filename=f'cases/c{ci}-{pi:02d}-{profile}-common-native-Radau.npz'
        path=root/filename
        if sha(path)!=manifest[filename]:raise ValueError('Changed root certificate '+filename)
        with np.load(path,allow_pickle=False) as data:
            if not bool(data['root_qualified']):raise ValueError('Unqualified source root')
            out['root_state'][ci,pi,fi]=data['root_state'][:4]
            out['root_secondary_state'][ci,pi,fi]=data['root_secondary_state'][:4]
            out['root_rhs'][ci,pi,fi]=data['root_rhs'][:4]
            J=data['root_jacobian'][:4,:4];out['root_jacobian'][ci,pi,fi]=J
            eig=np.linalg.eigvals(J);out['root_eigenvalues'][ci,pi,fi]=np.c_[eig.real,eig.imag]
            out['root_qualified'][ci,pi,fi]=bool(data['root_qualified']) and eig.real.max()<=-1e-6
        hashes[ci,pi,fi]=sha(path)
    out['case_sha256']=hashes
    return out


def worker(cfg,root,task):
    root=Path(root);started=time.perf_counter()
    with np.load(root/'initial.npz',allow_pickle=False) as source:initial=dict(source)
    fields=['source_clock','pi','context','count','arm','solver']
    case,diagnostics=solve_case(cfg,initial,*[task[key] for key in fields])
    path=root/'cases'/(task['key']+'.npz');np.savez_compressed(path,**case)
    return dict(task,success=True,seconds=time.perf_counter()-started,
                **diagnostics,sha256=sha(path))


FLAG_KEYS=['band_retention','daughter_retention','family_retention','paired_retention',
    'daughter_recovery','family_recovery','paired_recovery','turnover','pulse_effective',
    'pulse_resolved','memory_with_response','sham_stability','daughter_inheritance',
    'family_inheritance','paired_inheritance','common_memory_with_response',
    'root_settled_daughters','root_settled_families']


def summary_rows(cfg,out):
    rows=[];robust=[]
    for ci in range(2):
      for mi,solver in enumerate(cfg['solvers']):
       for hi,context in enumerate(cfg['contexts']):
        for ki,count in enumerate(cfg['counts']):
            entry=dict(source_clock=ci,source_dt=out['source_dt'][ci],solver=solver,
                context=context,count=count,preparations=cfg['populations'])
            for key in ['paired_retention','paired_inheritance','paired_recovery']:
                entry[key+'_counts']=np.asarray(out[key])[ci,mi,hi,ki].sum(-1)
            entry['pulse_resolved_count']=int(np.asarray(out['pulse_resolved'])[ci,mi,hi,ki].sum())
            entry['memory_with_response_count']=int(np.asarray(out['memory_with_response'])[ci,mi,hi,ki].sum())
            if context=='common':entry['certified_memory_with_response_count']=int(np.asarray(out['common_memory_with_response'])[ci,mi,ki].sum())
            entry['family_retention_counts']=np.asarray(out['family_retention'])[ci,mi,hi,ki].sum(1)
            entry['family_recovery_counts']=np.asarray(out['family_recovery'])[ci,mi,hi,ki].sum(1)
            rows.append(entry)
    for mi,solver in enumerate(cfg['solvers']):
      for hi,context in enumerate(cfg['contexts']):
       for ki,count in enumerate(cfg['counts']):
        entry=dict(solver=solver,context=context,count=count,all_preparations=cfg['populations'])
        for key in ['paired_retention','paired_inheritance','paired_recovery']:
            entry[key+'_both_counts']=np.asarray(out['robust'][key])[mi,hi,ki].sum(-1)
        entry['pulse_resolved_both_count']=int(np.asarray(out['robust']['pulse_resolved'])[mi,hi,ki].sum())
        entry['memory_with_response_both_count']=int(np.asarray(out['robust']['memory_with_response'])[mi,hi,ki].sum())
        if context=='common':entry['certified_memory_with_response_both_count']=int(np.asarray(out['robust']['common_memory_with_response'])[mi,ki].sum())
        robust.append(entry)
    return clean(rows),clean(robust)


def summarize(cfg,initial,cache):
    checks=[];lim=cfg['limits']
    maxima={key:0. for key in ['source_equality','physical_box','gene_budget','ligand_budget',
        'window_reconstruction','event_mapping','event_conservation','boundary_continuity',
        'count_prefix_equality','pulse_prefix_equality','solver_path','solver_window',
        'rhs_reconstruction','signal_reconstruction','root_reconstruction']}
    def update(key,value):maxima[key]=max(maxima[key],float(value))
    def check(name,value,limit=0.):checks.append(dict(name=name,value=float(value),limit=float(limit),passed=bool(np.isfinite(value) and value<=limit)))
    for ci in range(2):
      for pi in range(cfg['populations']):
       for context in cfg['contexts']:
        # Only eight trajectories are resident while checking this preparation.
        group={(count,arm,solver):cache[(ci,pi,context,count,arm,solver)]
               for count in cfg['counts'] for arm in cfg['interventions'] for solver in cfg['solvers']}
        for (count,arm,solver),case in group.items():
            suffix=f'{ci}/{pi}/{context}/{count}/{arm}/{solver}'
            meta0=metadata(cfg,initial,pi,count);meta1=metadata(cfg,initial,pi,count,True)
            expected=initial_state(cfg,initial,ci,pi)
            update('source_equality',not np.array_equal(expected,case['prefix_state'][0]))
            for prefix,meta in [('prefix',meta0),('post',meta1)]:
                eq=Equations(cfg,context,meta);n,m=eq.n,eq.m
                y,z=case[prefix+'_state'],case[prefix+'_internal_state'];t=case[prefix+'_times'];it=case[prefix+'_internal_times']
                start,end=(0.,cfg['division_time']) if prefix=='prefix' else (cfg['division_time'],cfg['duration'])
                expected_t=np.arange(round(start/cfg['sample_interval']),round(end/cfg['sample_interval'])+1)*cfg['sample_interval']
                check('times/'+prefix+'/'+suffix,not np.array_equal(t,expected_t))
                check('finite/'+prefix+'/'+suffix,not(np.isfinite(y).all() and np.isfinite(z).all()))
                check('adaptive_clock/'+prefix+'/'+suffix,not(np.isfinite(it).all() and it[0]==start and it[-1]==end and(np.diff(it)>0).all()))
                for key,value in meta.items():update('source_equality',not np.array_equal(case[prefix+'_'+key],value))
                origin=eq.V[eq.targets,None]*y[0,:4*n].reshape(n,4)[eq.targets]
                update('source_equality',not np.array_equal(origin,case[prefix+'_origin_amount']))
                update('source_equality',not np.array_equal(case[prefix+'_initial'],y[0]))
                upper=invariant_bounds(eq,y[0]);update('source_equality',not np.array_equal(upper,case[prefix+'_physical_upper']))
                for values in [y,z]:
                    physical=values[:,:5*n]
                    update('physical_box',max(0.,(-physical/upper).max(),(physical/upper-1).max()))
                    targets=values[:,:4*n].reshape(len(values),n,4)[:,eq.targets]
                    P=values[:,eq.Pslice].reshape(len(values),m,4);D=values[:,eq.Dslice].reshape(len(values),m,4)
                    denominator=np.maximum.reduce([np.broadcast_to(origin,P.shape),abs(P),abs(D)])
                    update('gene_budget',np.max(abs(eq.V[eq.targets,None]*(targets-targets[0])-P+D)/denominator))
                    Q=values[:,4*n:5*n]@eq.V;PF,DF=values[:,-2],values[:,-1]
                    denominator=np.maximum.reduce([np.full(len(values),initial['initial_total'][pi]),abs(PF),abs(DF)])
                    update('ligand_budget',np.max(abs(Q-initial['initial_total'][pi]-PF+DF)/denominator))
                # Every sampled RHS is independently recomputable; no Jacobian in this loop.
                rr=np.stack([eq.rhs(time,row,arm) for time,row in zip(t,y)])
                ss=np.stack([eq.reception(row,time,arm)[0] for time,row in zip(t,y)])
                update('rhs_reconstruction',abs(rr-case[prefix+'_rhs']).max())
                update('signal_reconstruction',abs(ss-case[prefix+'_signal']).max())
                if solver=='BDF':
                    other=group[(count,arm,'Radau')]
                    update('solver_path',abs((y[:,:5*n]-other[prefix+'_state'][:,:5*n])/physical_scales(eq)).max())
            mapped=event_map(cfg,case['prefix_state'][-1],meta0,meta1,count)
            update('event_mapping',not np.array_equal(mapped,case['post_state'][0]))
            update('event_mapping',not np.array_equal(case['event_before'],case['prefix_state'][-1]))
            update('event_mapping',not np.array_equal(case['event_after'],mapped))
            n0,n1=len(meta0['capacities']),len(meta1['capacities'])
            x0=case['event_before'][:4*n0].reshape(n0,4);x1=mapped[:4*n1].reshape(n1,4)
            F0=case['event_before'][4*n0:5*n0];F1=mapped[4*n1:5*n1]
            if count=='divided':
                a0=meta0['capacities'][:,None]*x0[:,:3]
                a1=(meta1['capacities'][:,None]*x1[:,:3]).reshape(n0,2,3).sum(1)
                f0=meta0['capacities']*F0;f1=(meta1['capacities']*F1).reshape(n0,2).sum(1)
                update('event_conservation',max(abs(a0-a1).max(),abs(f0-f1).max(),abs(meta0['capacities'].sum()-meta1['capacities'].sum())))
            update('boundary_continuity',abs(case['boundary_before']-case['boundary_after']).max())
            for ti,time in enumerate(cfg['readout_times']):
                a,b=[round((v-cfg['division_time'])/cfg['sample_interval']) for v in [time,time-cfg['readout_window']]]
                GN=(case['post_state'][a,5*n1:7*n1]-case['post_state'][b,5*n1:7*n1])/cfg['readout_window']
                update('window_reconstruction',abs(GN.reshape(n1,2)-case['window_GN'][ti]).max())
            if solver=='BDF':
                update('solver_window',abs((case['window_GN']-group[(count,arm,'Radau')]['window_GN'])/eq.B[:2]).max())
            base=group[('undivided',arm,solver)]
            for name in ['times','state','internal_times','internal_state']:
                update('count_prefix_equality',not np.array_equal(case['prefix_'+name],base['prefix_'+name]))
            if arm=='pulse':
                sham=group[(count,'sham',solver)]
                for prefix in ['prefix','post']:
                    for label,clock in [('state','times'),('internal_state','internal_times')]:
                        a=case[prefix+'_'+clock]<=cfg['pulse']['start'];b=sham[prefix+'_'+clock]<=cfg['pulse']['start']
                        update('pulse_prefix_equality',not(np.array_equal(case[prefix+'_'+clock][a],sham[prefix+'_'+clock][b]) and np.array_equal(case[prefix+'_'+label][a],sham[prefix+'_'+label][b])))
            if context=='common':
                for key in ['state','secondary_state','rhs','jacobian','eigenvalues','qualified']:
                    reference=initial['reference_root_'+key][ci,pi,meta1['target_profiles']]
                    update('root_reconstruction',not np.array_equal(case['root_'+key],reference))
    limits=dict(source_equality=lim['source_equality'],physical_box=lim['physical_box'],gene_budget=lim['relative_budget'],ligand_budget=lim['relative_budget'],
        window_reconstruction=lim['independent_window'],event_mapping=0.,event_conservation=lim['conservation'],boundary_continuity=0.,
        count_prefix_equality=lim['prefix_equality'],pulse_prefix_equality=lim['prefix_equality'],solver_path=lim['normalized_solver_path'],
        solver_window=lim['solver_window'],rhs_reconstruction=lim['independent_rhs'],signal_reconstruction=0.,root_reconstruction=0.)
    for key,value in maxima.items():check(key,value,limits[key])
    out=readouts(cfg,initial,cache)
    disagreements=sum(np.count_nonzero(np.asarray(out[key])[:,0]!=np.asarray(out[key])[:,1]) for key in FLAG_KEYS)
    disagreements+=np.count_nonzero(np.asarray(out['codes'])[:,0]!=np.asarray(out['codes'])[:,1])
    check('solver_decision_disagreements',disagreements,lim['solver_decision_disagreements'])
    rows,robust=summary_rows(cfg,out)
    return dict(version=cfg['version'],complete=True,numerical_pass=all(c['passed'] for c in checks),
        numerical_checks=checks,readouts=out,rows=rows,robust_rows=robust,
        trajectory_count=len(plan(cfg)),solver_segments=4*len(plan(cfg)),new_developmental_histories=0,
        source_clock_sensitivity_is_numerical_gate=False,scope=cfg['scope'])


def run(protocol,output):
    cfg=json.loads(Path(protocol).read_text());validate(cfg)
    for key in ['source','memory_reference']:
        spec=cfg[key]
        for name,pin in spec['hashes'].items():
            if sha(Path(spec['root'])/name)!=pin:raise ValueError('Changed pinned '+key+'/'+name)
        root=Path(spec['root'])
        if not(json.loads((root/'result.json').read_text())['numerical_pass'] and json.loads((root/'independent_audit.json').read_text())['qualified']):
            raise ValueError('Unqualified '+key)
        source_cfg=json.loads((root/'registration.json').read_text())
        for name in ['parameters','ligand_parameters','populations']:
            if cfg[name]!=source_cfg[name]:raise ValueError('Changed fixed source '+name)
    with np.load(Path(cfg['source']['root'])/'initial.npz',allow_pickle=False) as data:source=dict(data)
    initial=extract_initial(cfg,source,load_certificates(cfg))
    receipt=REPO/'docs/division_memory_precheck.json';precheck=json.loads(receipt.read_text())
    if not precheck['passed']:raise ValueError('Failed source-only precheck')
    for name,pin in precheck['input_hashes'].items():
        if sha(REPO/name)!=pin:raise ValueError('Changed precheck input '+name)
    tasks=plan(cfg)
    if len(tasks)!=cfg['maximum_integrations'] or 4*len(tasks)!=cfg['maximum_segments']:raise ValueError('Changed bounded matrix')
    root=Path(output);root.mkdir(parents=True,exist_ok=False);(root/'cases').mkdir()
    shutil.copyfile(protocol,root/'registration.json');shutil.copyfile(receipt,root/'precheck.json')
    pins=snapshot_sources([REPO/name for name in source_names(cfg)],REPO,root/'source')
    write(root/'sources.json',pins);np.savez_compressed(root/'initial.npz',**initial)
    write(root/'launch.json',dict(tasks=tasks,protocol_sha256=sha(root/'registration.json'),
        python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,workers=cfg['workers'],threads_per_worker=1))
    started=time.perf_counter();records=[]
    with ProcessPoolExecutor(max_workers=cfg['workers'],mp_context=get_context('spawn')) as pool:
        futures={pool.submit(worker,cfg,str(root),task):task for task in tasks}
        for future in as_completed(futures):
            try:records.append(future.result())
            except Exception as error:
                write(root/'failure.json',dict(task=futures[future],error=repr(error),completed=len(records)))
                for pending in futures:pending.cancel()
                raise
            write(root/'progress.json',dict(phase='integrating',complete=False,completed=len(records),total=len(tasks),elapsed_seconds=time.perf_counter()-started))
    write(root/'progress.json',dict(phase='summarizing',complete=False,completed=len(records),total=len(tasks),elapsed_seconds=time.perf_counter()-started))
    result=summarize(cfg,initial,CaseStore(root))
    if any(sha(REPO/name)!=pin for name,pin in pins.items()):raise ValueError('Source changed during scientific run')
    records.sort(key=lambda row:row['key'])
    result.update(cases=records,elapsed_seconds=time.perf_counter()-started,protocol_sha256=sha(root/'registration.json'),
        artifact_hashes={path.name:sha(path) for path in root.iterdir() if path.suffix in ['.json','.npz'] and path.name!='progress.json'})
    write(root/'result.json',result);write(root/'progress.json',dict(phase='complete_audit_pending',complete=False,elapsed_seconds=result['elapsed_seconds']))
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--protocol',default='docs/division_memory_protocol.json');parser.add_argument('--output',required=True)
    args=parser.parse_args();result=run(args.protocol,args.output)
    print(json.dumps(dict(numerical_pass=result['numerical_pass'],elapsed_seconds=result['elapsed_seconds'])))
