"""Regulatory-model adapter for the parameterized frozen population assays."""
from concurrent.futures import ProcessPoolExecutor,as_completed
from datetime import datetime,timezone
import json
import multiprocessing
from pathlib import Path
import shutil
import time

import numpy as np
import scipy
from scipy.integrate import solve_ivp

from .frozen_assays import digest,write
from .population_assays import conductance,intervene,choose_pairs
from .regulation import RegulatoryNetwork,reception
from .extracellular import ExtracellularNetwork


def make_model(graph,mode,config,signal=None):
    if config.get('model')=='extracellular':
        return ExtracellularNetwork(conductance(graph['delta'],graph['volumes']),
                    np.asarray(graph['volumes'])*config['extracellular_volume_fraction'],
                    0. if mode=='self' else config['length_squared_by_mode'][mode],
                    **{k:config[k] for k in ['alpha','K','tau_g','tau_f']},signal=signal)
    w=reception(conductance(graph['delta'],graph['volumes']),mode,config['self_weight'])
    return RegulatoryNetwork(w,**{k:config[k] for k in ['alpha','K','tau_g','tau_f']},signal=signal)


def change_population(graph,state,selected=(),operation='sham',extracellular_fraction=None):
    """Reuse registered graph surgery; carry all three new variables by ID."""
    ids=np.asarray(graph['ids']);v=np.asarray(graph['volumes']);y=np.asarray(state).reshape(3,len(ids))
    out=intervene(graph['delta'],v,y[:2],ids,selected,operation)
    indices=np.array([np.flatnonzero(ids==i)[0] for i in out['origin_ids']],int)
    out['initial']=y[:,indices].ravel()
    s=np.array([np.flatnonzero(ids==i)[0] for i in selected],int)
    expected=np.zeros(3) if operation=='sham' else (1 if operation=='add' else -1)*(y[:,s]@v[s])
    actual=out['initial'].reshape(3,-1)@out['volumes']-y@v
    scales=np.ones(3)
    if extracellular_fraction is not None:
        if not np.isfinite(extracellular_fraction) or extracellular_fraction<=0:
            raise ValueError('Positive extracellular volume fraction required')
        scales[-1]=extracellular_fraction
        expected*=scales;actual*=scales
        out['extracellular_volumes']=extracellular_fraction*out['volumes']
    error=float(np.max(abs(actual-expected))/max(1.,np.max(abs((y@v)*scales)),np.max(abs(expected))))
    if error>1e-12:raise ValueError('Three-variable intervention accounting failed')
    out.update(amount_change=actual,expected_amount_change=expected,amount_error=error)
    return out


def solve(graph,mode,config,duration,interval,signal=None):
    model=make_model(graph,mode,config,signal)
    times=np.linspace(0,duration,int(round(duration/interval))+1)
    paths,end={},{}
    for method in ['Radau','BDF']:
        solution=solve_ivp(lambda t,y:model.rhs(y),(0,duration),graph['initial'],
                           method=method,jac=lambda t,y:model.jacobian(y),t_eval=times,
                           rtol=config['rtol'],atol=config['atol'])
        if not solution.success or not np.isfinite(solution.y).all() or np.any(solution.y<=0):
            raise RuntimeError('Invalid regulatory path: '+solution.message)
        paths[method]=solution.y.T;end[method]=model.endpoint(solution.y[:,-1])
    error=float(np.max(abs(np.log(paths['Radau']/paths['BDF']))))
    return dict(times=times,paths=paths,endpoints=end,solver_log=error,model=model)


def stable(endpoint,config):
    return endpoint['residual']<config['limits']['residual'] and endpoint['growth']<config['limits']['growth']


def band_key(band):return ':'.join(f'{v:g}' for v in band)


def allocation_outcome(path,times,endpoint,model,graph,source_ids,sham_final,stage_state,config,band):
    source_model=RegulatoryNetwork(np.eye(len(source_ids)),alpha=config['alpha'],K=config['K'],
                                    tau_g=config['tau_g'],tau_f=config['tau_f'])
    reference=source_model.classify(sham_final,band)
    mapping=np.array([list(source_ids).index(i) for i in graph['origin_ids']])
    null=reference[mapping];roles=model.classify(path,band)
    p0=float(np.mean(reference==1));pn=float(np.mean(null==1));pf=float(np.mean(roles[-1]==1))
    e0,ef=abs(pn-p0),abs(pf-p0);n=len(null)
    best=float(np.min(abs(np.arange(n+1)/n-p0)))
    late=times>=times[-1]-config['late_window']-1e-9
    settled=bool(stable(endpoint,config) and np.all(roles[late]!=0) and
                 np.all(roles[late]==roles[-1]) and np.all(reference!=0))
    if not settled:label='unresolved'
    elif e0<=best+1e-12:label='preserved' if ef<=best+1e-12 else 'drifted'
    elif ef<=best+1e-12:label='restored'
    elif ef<e0-1e-12:label='partially_improved'
    elif ef>e0+1e-12:label='worsened'
    else:label='unchanged'
    original=~graph['added'];changed=roles[-1]!=null
    progenitor=source_model.progenitors(stage_state)[mapping]
    counts={}
    for name,mask in [('original_progenitors',original&progenitor),('other_originals',original&~progenitor),('added',graph['added'])]:
        counts[name+'_changed_vs_sham']=int(np.sum(changed&mask))
        counts[name+'_N_to_G']=int(np.sum(mask&(null==1)&(roles[-1]==-1)))
        counts[name+'_G_to_N']=int(np.sum(mask&(null==-1)&(roles[-1]==1)))
    return dict(classification=label,settled=settled,sham_fraction=p0,null_fraction=pn,final_fraction=pf,
                immediate_fraction=float(np.mean(roles[0]==1)),initial_error=e0,final_error=ef,
                recovery_fraction=(e0-ef)/e0 if e0>1e-12 else None,best_attainable_error=best,
                final_N=int(sum(roles[-1]==1)),final_G=int(sum(roles[-1]==-1)),
                final_intermediate=int(sum(roles[-1]==0)),final_labels=roles[-1].tolist(),
                sham_labels=reference.tolist(),counterfactual_labels=null.tolist(),**counts)


def save_path(folder,name,graph,solution,metadata):
    model=solution['model'];extra={}
    if isinstance(model,ExtracellularNetwork):
        extra=dict(extracellular_delta=model.delta,extracellular_capacities=model.capacities,
                   length_squared=model.length_squared,tau_g=model.tau_g,tau_f=model.tau_f)
    np.savez_compressed(folder/(name+'.npz'),**graph,**solution['paths'],times=solution['times'],
                        weights=solution['model'].w,
                        fixed_signal=np.array([]) if solution['model'].signal is None else solution['model'].signal,**extra)
    record=dict(**metadata,endpoints=solution['endpoints'],solver_log=solution['solver_log'],
                arrays_sha256=digest(folder/(name+'.npz')))
    write(folder/(name+'.json'),record)
    return record


def compare_pair(left,right,config,signatures=None):
    error=float(np.max(abs(np.log(left['paths']['Radau']/right['paths']['Radau']))))
    solver=max(left['solver_log'],right['solver_log'])
    outcomes=True if signatures is None else len(set(signatures))==1
    return dict(clock_log=error,solver_log_max=solver,outcomes_agree=outcomes,
                passed=bool(error<config['limits']['clock_log'] and solver<config['limits']['solver_log'] and outcomes))


def worker(task):
    root,job,config=task;folder=Path(root)/job['key'];folder.mkdir();start=time.monotonic()
    config=dict(config,**job.get('overrides',{}))
    def change(graph,state,selected=(),operation='sham'):
        return change_population(graph,state,selected,operation,config.get('extracellular_volume_fraction'))
    mode=job['mode'];ids=job['sources']['fine']['ids'];n=len(ids)
    rng=np.random.default_rng(config['seed']+job['history']);noise=rng.normal(size=n);noise-=noise.mean()
    N=config['initial_N']*np.exp(config['initial_noise']*noise)
    initial=np.r_[N,N/(1+N*N),N]
    formation={};controls={};graphs={};records=[];gates=[]
    for clock,row in job['sources'].items():
        graph=change(row,initial);graphs[clock]=graph
        model=make_model(graph,mode,config)
        if isinstance(model,ExtracellularNetwork):
            write(folder/('linear_stability_'+clock+'.json'),model.linear_stability())
        if not np.all(model.progenitors(initial)):raise ValueError('All initial cells must be progenitor-like')
        s=solve(graph,mode,config,config['formation_duration'],config['formation_interval'])
        formation[clock]=s
        spectrum=np.linalg.eigvals(model.jacobian(model.uniform()))
        save_path(folder,'formation_'+clock,graph,s,dict(uniform_max_growth=float(spectrum.real.max()),
                      uniform_eigenvalues=[[float(z.real),float(z.imag)] for z in spectrum]))
        control=solve(graph,'self',config,config['formation_duration'],config['formation_interval']);controls[clock]=control
        save_path(folder,'autocrine_'+clock,graph,control,dict(final_labels=control['model'].classify(control['paths']['Radau'][-1]).tolist()))
    signatures=[tuple(s['model'].classify(s['paths'][m][-1])) for s in formation.values() for m in ['Radau','BDF']]
    formation_gate=compare_pair(formation['coarse'],formation['fine'],config,signatures);gates.append(formation_gate)
    gates.append(compare_pair(controls['coarse'],controls['fine'],config,
                [tuple(s['model'].classify(s['paths'][m][-1])) for s in controls.values() for m in ['Radau','BDF']]))
    fine=formation['fine'];roles=fine['model'].classify(fine['paths']['Radau'])
    progenitor=np.array([fine['model'].progenitors(y) for y in fine['paths']['Radau']])
    eligible=np.flatnonzero((np.sum(roles==1,axis=1)>=2)&(np.sum(roles==-1,axis=1)>=2)&(progenitor.sum(1)>=2))
    stages={'early':int(eligible[0]) if len(eligible) else None,'mature':len(roles)-1}
    stage_records={}
    for stage,index in stages.items():
        if index is None:
            stage_records[stage]=dict(eligible=False,reason='no_early_window');continue
        stage_time=float(fine['times'][index]);r=roles[index]
        labels_agree=all(np.array_equal(s['model'].classify(s['paths'][m][index]),r)
                         for s in formation.values() for m in ['Radau','BDF'])
        prerequisite=formation_gate['passed'] and labels_agree and np.sum(r==1)>=2 and np.sum(r==-1)>=2
        if stage=='mature':
            prerequisite &= bool(np.all(r!=0) and all(stable(e,config) for s in formation.values() for e in s['endpoints'].values()))
        if not prerequisite:
            stage_records[stage]=dict(eligible=False,time=stage_time,reason='stage_prerequisite_unresolved');continue
        target_folder=folder/stage;target_folder.mkdir()
        states={clock:s['paths']['Radau'][index] for clock,s in formation.items()}
        sham={clock:solve(change(graphs[clock],state),mode,config,config['duration'],config['interval'])
              for clock,state in states.items()}
        sham_gate=compare_pair(sham['coarse'],sham['fine'],config,
                    [tuple(s['model'].classify(s['paths'][m][-1])) for s in sham.values() for m in ['Radau','BDF']])
        gates.append(sham_gate)
        reference_ok=sham_gate['passed'] and all(stable(s['endpoints'][m],config) and np.all(s['model'].classify(s['paths'][m][-1])!=0)
                                                for s in sham.values() for m in ['Radau','BDF'])
        pairs=choose_pairs(ids,r,config['pairs_per_class'],config['seed']+job['history'])
        write(target_folder/'selection.json',dict(stage_time=stage_time,labels=r.tolist(),
                      progenitor_ids=np.array(ids)[progenitor[index]].tolist(),pairs=pairs,reference_qualified=bool(reference_ok)))
        for clock,s in sham.items():
            save_path(target_folder,'sham_'+clock,change(graphs[clock],states[clock]),s,dict(stage=stage,time=stage_time))
        if not reference_ok:
            stage_records[stage]=dict(eligible=False,time=stage_time,reason='matched_sham_unresolved');continue
        cases=[dict(operation='sham',pair_class='sham',selected=[])]
        cases += [dict(operation=op,**pair) for pair in pairs for op in ['remove','add']]
        stage_records[stage]=dict(eligible=True,time=stage_time,progenitors=int(progenitor[index].sum()),cases=len(cases)*2)
        for case_index,case in enumerate(cases):
            solved={};case_records={};signature=[]
            for clock in ['coarse','fine']:
                graph=change(graphs[clock],states[clock],case['selected'],case['operation'])
                s=sham[clock] if case['operation']=='sham' else solve(graph,mode,config,config['duration'],config['interval'])
                outcomes={method:{band_key(band):allocation_outcome(s['paths'][method],s['times'],s['endpoints'][method],s['model'],
                           graph,ids,sham['fine']['paths']['Radau'][-1],states[clock],config,band) for band in config['thresholds']}
                           for method in ['Radau','BDF']}
                for method in ['Radau','BDF']:
                    o=outcomes[method][band_key(config['primary'])]
                    signature.append((o['classification'],tuple(o['final_labels'])))
                name=f'{case_index:02d}_{clock}'
                record=save_path(target_folder,name,graph,s,dict(case=name,stage=stage,time=stage_time,
                            history=job['history'],mode=mode,clock=clock,**case,outcomes=outcomes))
                solved[clock]=s;case_records[clock]=record
            pair_gate=compare_pair(solved['coarse'],solved['fine'],config,signature);gates.append(pair_gate)
            for record in case_records.values():
                record['numerical_gate']=pair_gate;write(target_folder/(record['case']+'.json'),record);records.append(record)
            write(folder/'progress.json',dict(stage=stage,completed_cases=len(records),seconds=time.monotonic()-start))
    challenge={}
    if stage_records['mature']['eligible'] and config.get('challenge_enabled',True):
        challenge_paths={};signature=[]
        for clock,s0 in formation.items():
            state=s0['paths']['Radau'][-1];model=s0['model'];r=model.classify(state)
            mean=float(np.mean(model.w@state[2*n:]));signal=mean*np.where(r==1,2.,.5)
            graph=change(graphs[clock],state)
            s=solve(graph,mode,config,config['challenge_duration'],config['interval'],signal)
            outcome={}
            for method in ['Radau','BDF']:
                rr=model.classify(s['paths'][method]);late=s['times']>=config['challenge_duration']-config['challenge_late_window']
                o=dict(retained=int(np.sum((rr[-1]==r)&(rr[-1]!=0))),switched=int(np.sum(rr[-1]==-r)),
                       intermediate=int(np.sum(rr[-1]==0)),final_labels=rr[-1].tolist(),
                       settled=bool(stable(s['endpoints'][method],config) and np.all(rr[late]==rr[-1])))
                outcome[method]=o;signature.append((o['settled'],tuple(o['final_labels'])))
            challenge[clock]=save_path(folder,'challenge_'+clock,graph,s,dict(outcomes=outcome))
            challenge_paths[clock]=s
        gate=compare_pair(challenge_paths['coarse'],challenge_paths['fine'],config,signature);gates.append(gate);challenge['numerical_gate']=gate
    result=dict(key=job['key'],history=job['history'],mode=mode,overrides=job.get('overrides',{}),formation_gate=formation_gate,
                stages=stage_records,cases=records,challenge=challenge,gates=gates,
                passed=all(g['passed'] for g in gates),seconds=time.monotonic()-start)
    write(folder/'result.json',result);return result


def prepare(config_path,root):
    root=Path(root)
    if root.exists():raise FileExistsError(root)
    config=json.loads(Path(config_path).read_text());parent=Path(config['parent'])
    assessment=json.loads(Path(config['assessment']).read_text())
    if not assessment['scoped_numerical_acceptance']:raise ValueError('Accepted prior assay required')
    if digest(parent/'protocol.json')!=assessment['protocol_sha256'] or digest(parent/'summary.json')!=assessment['summary_sha256']:
        raise ValueError('Changed prior protocol or result')
    if digest(assessment['review_path'])!=assessment['review_sha256']:raise ValueError('Changed prior review')
    prior=json.loads((parent/'protocol.json').read_text());sources={}
    for h in config['histories']:
        rows=[j for j in prior['jobs'] if j['history']==h and j['rho']==0]
        if len(rows)!=1:raise ValueError('Unique source required')
        sources[h]=rows[0]['sources']
    edges=[]
    for source in sources.values():
        r=source['fine'];g=conductance(r['delta'],r['volumes']);edges.extend(g[np.triu(g>0,1)].tolist())
    config['self_weight']=float(np.median(edges))
    if config.get('model')=='extracellular':
        eigenvalues=[]
        for source in sources.values():
            r=source['fine'];g=conductance(r['delta'],r['volumes'])
            e=np.array(r['volumes'])*config['extracellular_volume_fraction']
            ev=np.linalg.eigvalsh((np.diag(g.sum(1))-g)/np.sqrt(e[:,None]*e[None,:]))
            if ev[1]<=1e-10:raise ValueError('Connected calibration graph required')
            eigenvalues.extend(ev[1:].tolist())
        config['reference_eigenvalue']=float(np.median(eigenvalues))
        config['length_squared_by_mode']={m:q/config['reference_eigenvalue'] for m,q in config['transport_scales'].items()}
    variants=config.get('variants',[dict(name='',overrides={})])
    jobs=[dict(key=f'h{h}_{mode}'+('_'+v['name'] if v['name'] else ''),history=h,mode=mode,
               overrides=v['overrides'],sources=sources[h]) for h in config['histories'] for mode in config['modes'] for v in variants]
    files=[Path('embryo/regulation.py'),Path(__file__),Path('embryo/population_assays.py'),Path('embryo/frozen_assays.py'),
           Path('embryo/frozen_network.py'),Path('embryo/kinetics.py'),Path('embryo/continuation.py'),
           Path('embryo/extracellular.py'),Path('tests/test_regulation.py'),Path(config['design']),Path(config_path)]
    if config.get('model')=='extracellular':files.append(Path('tests/test_extracellular.py'))
    inputs=[parent/'protocol.json',parent/'summary.json',Path(config['assessment']),Path(assessment['review_path'])]
    protocol=dict(created_utc=datetime.now(timezone.utc).isoformat(),config=config,jobs=jobs,
                  independent_histories=config['histories'],new_histories=0,
                  source_sha256={str(f.resolve()):digest(f) for f in files},input_sha256={str(f.resolve()):digest(f) for f in inputs},
                  versions=dict(numpy=np.__version__,scipy=scipy.__version__))
    root.mkdir(parents=True)
    for f in files:
        dest=root/'source_snapshot'/f.resolve().relative_to(Path.cwd());dest.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(f,dest)
    write(root/'protocol.json',protocol)
    write(root/'status.json',dict(state='prepared',protocol_sha256=digest(root/'protocol.json'),total_families=len(jobs)))
    print('Prepared',len(jobs),'regulatory families; model',config.get('model','averaged_reception'),flush=True)


def verify(p):
    for category in ['source_sha256','input_sha256']:
        for name,sha in p[category].items():
            if digest(name)!=sha:raise ValueError('Changed pinned input '+name)


def run(root):
    root=Path(root);p=json.loads((root/'protocol.json').read_text());status=json.loads((root/'status.json').read_text())
    if status['state']!='prepared' or status['protocol_sha256']!=digest(root/'protocol.json'):
        raise ValueError('Registered unrun study required')
    verify(p);results=[];start=time.monotonic()
    write(root/'status.json',dict(state='running',started_utc=datetime.now(timezone.utc).isoformat(),completed_families=0,total_families=len(p['jobs'])))
    try:
        with ProcessPoolExecutor(p['config']['workers'],mp_context=multiprocessing.get_context('spawn')) as pool:
            futures=[pool.submit(worker,(str(root),j,p['config'])) for j in p['jobs']]
            for f in as_completed(futures):
                r=f.result();results.append(r)
                print(r['key'],'completed',len(r['cases']),'population paths; numerical gates',r['passed'],flush=True)
                write(root/'status.json',dict(state='running',completed_families=len(results),total_families=len(futures),seconds=time.monotonic()-start))
        verify(p);results.sort(key=lambda r:r['key'])
        write(root/'summary.json',dict(results=results,passed=all(r['passed'] for r in results),protocol_sha256=digest(root/'protocol.json'),seconds=time.monotonic()-start))
        write(root/'status.json',dict(state='completed_pending_review',completed_families=len(results),seconds=time.monotonic()-start))
    except Exception as error:
        write(root/'status.json',dict(state='stopped',completed_families=len(results),error=repr(error)));raise
