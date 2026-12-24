"""Parameterized paired-reception formation runner; unchanged published kinetics."""
from __future__ import annotations
import argparse
from concurrent.futures import ProcessPoolExecutor,as_completed
from datetime import datetime,timezone
import json
import multiprocessing
import os
from pathlib import Path
import shutil
import time
import numpy as np
from scipy.integrate import solve_ivp
from .ligand_pulse import ReceptionCue
from .network_formation import REPO,case,cell_fields,digest,initial,make_model,read,require,write_new


class VectorReception(ReceptionCue):
    """Use a declared positive gain vector with the existing RHS and Jacobian."""
    def __init__(self,cfg,context,weights):
        super().__init__(cfg,context,0.)
        w=np.asarray(weights,dtype=float)
        require(w.shape==(self.n,) and np.isfinite(w).all() and np.all(w>0),'Positive finite cell gains required')
        self.weights=w.copy()


def cue_vector(cfg,seed,sigma):
    if seed is None:
        require(sigma==0.,'Only the zero control has no seed');return np.ones(cfg['cells']),np.zeros(cfg['cells']),np.zeros(cfg['cells'])
    draw=next((d for d in cfg['draws'] if d['seed']==seed),None);require(draw is not None,'Undeclared seed')
    raw=np.array(draw['raw']);centered=np.array(draw['centered']);require(raw.shape==centered.shape==(cfg['cells'],),'Invalid draw')
    require(np.array_equal(centered,raw-raw.mean()),'Changed centering')
    weights=1+sigma*centered;require(np.isfinite(weights).all() and np.all(weights>0),'Reject nonpositive gains without redraw')
    return weights,raw,centered


def plan(cfg,stage):
    require(stage in ('prefix','suffix'),'Unknown stage');tasks=[]
    for context in cfg['contexts']:
        for variant in cfg['variants']:
            for sigma,seed in [(0.,None)]+[(a,s) for a in cfg['amplitudes'] for s in cfg['seeds']]:
                stem=f"{context}-a{round(sigma*10000):04d}-s{seed if seed is not None else 'zero'}-{variant}"
                tasks.append(dict(key=stem+'-'+stage,stem=stem,context=context,variant=variant,sigma=sigma,seed=seed,stage=stage,parent=stem+'-prefix'))
    require(len(tasks)==cfg['execution'][stage+'_integrations'],'Changed registered matrix')
    require(len({t['key'] for t in tasks})==len(tasks),'Ambiguous amplitude keys');return tasks


def solve_segment(task,cfg,root):
    started=time.perf_counter();weights,raw,centered=cue_vector(cfg,task['seed'],task['sigma']);active=weights if task['stage']=='prefix' else np.ones(cfg['cells'])
    m=VectorReception(cfg,task['context'],active);v=cfg['variants'][task['variant']]
    if task['stage']=='prefix':begin,end=0.,cfg['cue']['end'];y0=initial(cfg,task['context'],'uniform')
    else:begin,end=cfg['cue']['end'],cfg['duration'];y0=case(root,task['parent'])['state'][-1].copy()
    times=np.linspace(begin,end,round((end-begin)/cfg['max_step'])+1)
    sol=solve_ivp(m.rhs,(begin,end),y0,method=v['method'],rtol=v['rtol'],atol=v['atol'],max_step=cfg['max_step'],jac=m.jacobian,dense_output=True)
    require(sol.success and sol.t[-1]==end,task['key']+': '+sol.message)
    y=sol.sol(times).T;y[0]=sol.y[:,0];y[-1]=sol.y[:,-1]
    require(np.isfinite(y).all() and np.isfinite(sol.y).all(),'Nonfinite path')
    path=Path(root)/'cases'/f"{task['key']}.npz";require(not path.exists(),'Preserve existing segment')
    np.savez_compressed(path,times=times,state=y,internal_times=sol.t,internal_state=sol.y.T,initial=y0,weights=weights,active_weights=active,raw_draw=raw,centered_draw=centered)
    record=dict(task,success=True,seconds=time.perf_counter()-started,nfev=sol.nfev,njev=sol.njev,nlu=sol.nlu,solver=v,sha256=digest(path))
    write_new(path.with_suffix('.json'),record);return record


def trajectory(root,task):
    p,q=case(root,task['parent']),case(root,task['key'])
    return dict(times=np.r_[p['times'],q['times'][1:]],state=np.concatenate([p['state'],q['state'][1:]]),
        internal_times=np.r_[p['internal_times'],q['internal_times'][1:]],internal_state=np.concatenate([p['internal_state'],q['internal_state'][1:]]))


def activity_bands(gn):
    """Fixed descriptive regions; 0 N-dominant, 1 G-dominant, 2 coactive, 3 other."""
    z=np.asarray(gn);require(z.shape[-1]==2 and np.isfinite(z).all(),'Two normalized activities required');G,N=z[...,0],z[...,1]
    code=np.full(G.shape,3,dtype=np.int8)
    code[(N>=.8)&(G<=.1)]=0;code[(G>=.8)&(N<=.1)]=1;code[(G>=.25)&(N>=.25)]=2
    return code


def observation(data,context,cfg):
    f=cell_fields(data['state'],context,cfg['cells']);B=make_model(cfg,'well_mixed',1).cell.upper_bounds
    gn=f[...,:2]/B[:2];ranges=np.ptp(gn,axis=1);center=gn-gn.mean(1,keepdims=True);cov=np.mean(center[...,0]*center[...,1],1)
    late=data['times']>=cfg['duration']-cfg['late_window'];at=int(np.flatnonzero(data['times']==cfg['cue']['end'])[0]);resolved=(ranges>cfg['limits']['opposing_range']).all(1)&(cov<0)
    codes=activity_bands(gn);counts=np.stack([(codes==k).sum(1) for k in range(4)],1)
    return dict(formed=bool(resolved[late].all()),resolved_at_withdrawal=bool(resolved[at]),final_ranges=ranges[-1].tolist(),
        late_minimum_ranges=ranges[late].min(0).tolist(),late_maximum_covariance=float(cov[late].max()),
        final_GNRE=f[-1,:,:4].tolist(),final_ligand=f[-1,:,-1].tolist(),final_band_codes=codes[-1].tolist(),final_band_counts=counts[-1].tolist(),
        late_minimum_band_counts=counts[late].min(0).tolist(),late_maximum_band_counts=counts[late].max(0).tolist(),late_band_stable_cells=np.all(codes[late]==codes[-1],axis=0).tolist())


def wilson(k,n):
    require(0<=k<=n and n>0,'Invalid draw count');z=1.959963984540054;p=k/n;den=1+z*z/n
    mid=(p+z*z/(2*n))/den;half=z*np.sqrt(p*(1-p)/n+z*z/(4*n*n))/den
    return [max(0.,float(mid-half)),min(1.,float(mid+half))]


def population_summary(outcomes,cfg):
    rows=[];paired=[]
    for variant in cfg['variants']:
        for sigma in cfg['amplitudes']:
            for context in cfg['contexts']:
                selected=[o for o in outcomes if o['variant']==variant and o['sigma']==sigma and o['context']==context];require(len(selected)==len(cfg['seeds']),'Missing draw')
                k=sum(o['formed'] for o in selected);fractions=np.array([o['final_band_counts'] for o in selected])/cfg['cells']
                rows.append(dict(variant=variant,sigma=sigma,context=context,formed_draws=k,total_draws=len(selected),formation_rate=k/len(selected),wilson_95=wilson(k,len(selected)),
                    mean_final_band_fractions=fractions.mean(0).tolist(),minimum_final_band_fractions=fractions.min(0).tolist(),maximum_final_band_fractions=fractions.max(0).tolist()))
            matches=[]
            for seed in cfg['seeds']:
                local=next(o for o in outcomes if o['variant']==variant and o['sigma']==sigma and o['seed']==seed and o['context']=='local')
                shared=next(o for o in outcomes if o['variant']==variant and o['sigma']==sigma and o['seed']==seed and o['context']=='well_mixed')
                matches.append((local['formed'],shared['formed']))
            paired.append(dict(variant=variant,sigma=sigma,both=sum(a and b for a,b in matches),local_only=sum(a and not b for a,b in matches),shared_only=sum(b and not a for a,b in matches),neither=sum(not a and not b for a,b in matches),local_minus_shared=float(np.mean([int(a)-int(b) for a,b in matches]))))
    return rows,paired


def summarize(root,cfg,records):
    tasks=plan(cfg,'suffix');cache={t['key']:trajectory(root,t) for t in tasks};checks=[];outcomes=[];n=cfg['cells'];L=cfg['limits'];primary=cfg['primary_variant']
    def check(name,value,limit):checks.append(dict(name=name,value=float(value),limit=limit,passed=bool(np.isfinite(value) and value<=limit)))
    for t in tasks:
        key=t['key'];d=cache[key];p,q=case(root,t['parent']),case(root,key);weights,raw,centered=cue_vector(cfg,t['seed'],t['sigma']);m=VectorReception(cfg,t['context'],weights);size=m.n_variables
        check(key+':initial',float(not all(np.array_equal(initial(cfg,t['context'],'uniform'),z) for z in [p['initial'],p['state'][0],p['internal_state'][0]])),0.)
        check(key+':fork',float(not all(np.array_equal(p['state'][-1],z) for z in [q['initial'],q['state'][0],q['internal_state'][0]])),0.)
        check(key+':switch',max(abs(p['internal_times'][-1]-cfg['cue']['end']),abs(q['internal_times'][0]-cfg['cue']['end'])),0.)
        check(key+':grid',float(not np.array_equal(d['times'],np.linspace(0,cfg['duration'],cfg['samples']))),0.)
        check(key+':internal-order',float(not np.all(np.diff(d['internal_times'])>0)),0.)
        check(key+':step',max(0.,float(np.diff(d['internal_times']).max()-cfg['max_step']-1e-12)),0.)
        for label,z in [('internal',d['internal_state']),('sampled',d['state'])]:
            check(key+':box-'+label,max(0.,float(np.max(-z[:,:size]/m.upper_bounds)),float(np.max(z[:,:size]/m.upper_bounds-1))),L['physical_box'])
            amount=z[:,4*n:5*n].sum(1) if t['context']=='local' else n*z[:,4*n];origin=n*cfg['initial_ligand_concentration'];P,D=z[:,-2],z[:,-1]
            check(key+':budget-'+label,np.max(abs(amount-origin-P+D)/np.maximum.reduce([np.full(len(z),origin),abs(P),abs(D)])),L['budget'])
        for stage,z in [('prefix',p),('suffix',q)]:
            check(key+':cue-'+stage,float(not all(np.array_equal(z[k],v) for k,v in dict(weights=weights,raw_draw=raw,centered_draw=centered,active_weights=weights if stage=='prefix' else np.ones(n)).items())),0.)
        other_context='well_mixed' if t['context']=='local' else 'local';other_key=key.replace(t['context']+'-',other_context+'-',1);other_task=next(v for v in tasks if v['key']==other_key)
        check(key+':paired-cue',float(not np.array_equal(weights,case(root,other_task['parent'])['weights'])),0.)
        if t['variant']!=primary:
            other=cache[key.replace('-'+t['variant']+'-','-'+primary+'-')]['state'][:,:size]
            check(key+':path',np.max(abs(d['state'][:,:size]-other)/m.upper_bounds),L['normalized_path'])
            eligible=(d['state'][:,:size]>L['log_floor']*m.upper_bounds)&(other>L['log_floor']*m.upper_bounds)
            check(key+':positive-log',np.max(abs(np.log(d['state'][:,:size][eligible])-np.log(other[eligible])),initial=0.),L['positive_log_path'])
        f=cell_fields(d['state'],t['context'],n);B=make_model(cfg,'well_mixed',1).upper_bounds
        if t['seed'] is None:
            check(key+':uniformity',np.max(np.ptp(f/B,axis=1)),L['uniformity'])
            check(key+':common-reference',np.max(abs(f-cell_fields(cache[other_key]['state'],other_context,n))/B),L['uniform_reference'])
        o=observation(d,t['context'],cfg);outcomes.append(dict(key=key,context=t['context'],variant=t['variant'],sigma=t['sigma'],seed=t['seed'],**o,
            weights=weights.tolist(),realized_gain_sd=float(weights.std()),minimum_gain=float(weights.min()),maximum_gain=float(weights.max())))
        if t['variant']!=primary:
            ref=observation(cache[key.replace('-'+t['variant']+'-','-'+primary+'-')],t['context'],cfg)
            check(key+':formation-agreement',float(o['formed']!=ref['formed']),0.)
            check(key+':band-agreement',float(o['final_band_codes']!=ref['final_band_codes'] or o['late_minimum_band_counts']!=ref['late_minimum_band_counts'] or o['late_maximum_band_counts']!=ref['late_maximum_band_counts'] or o['late_band_stable_cells']!=ref['late_band_stable_cells']),0.)
    rows,paired=population_summary(outcomes,cfg)
    return dict(complete=True,numerical_checks_passed=all(c['passed'] for c in checks),checks=checks,failed_checks=[c for c in checks if not c['passed']],outcomes=outcomes,population_summary=rows,paired_transport=paired,
        segment_integrations=len(records),represented_trajectories=len(tasks),root_calls=0,fits=0,new_developmental_histories=0,experimental_comparison_performed=False,late_outcomes_opened=False,reserved_reporter_outcomes_opened=False)


def run(protocol,root):
    protocol=Path(protocol).resolve();cfg=read(protocol);root=Path(root);require(not root.exists(),'Preserve previous output')
    require(cfg['version']=='random-heterogeneity-formation-v1' and cfg['cells']==16 and cfg['epsilon']==0.,'Changed preparation')
    for path,pin in cfg['parent_pins'].items():require(digest(Path(path) if Path(path).is_absolute() else REPO/path)==pin,'Changed fixed source '+path)
    parent=read(REPO/'docs/regulatory_ligand_pulse_protocol.json')
    for k in ['parameters','ligand_parameters','initial_cell','initial_ligand_concentration','edge_conductance','limits']:require(cfg[k]==parent[k],'Changed fixed kinetics/criteria '+k)
    for draw in cfg['draws']:
        expected=np.random.Generator(np.random.PCG64(draw['seed'])).standard_normal(cfg['cells']);require(np.array_equal(expected,draw['raw']),'Changed declared PCG64 draw')
        for sigma in cfg['amplitudes']:cue_vector(cfg,draw['seed'],sigma)
    paths=[protocol,Path(__file__).resolve(),REPO/'docs/random_formation.md',REPO/'tests/test_formation_assay.py',REPO/'embryo/ligand_pulse.py',REPO/'embryo/network_formation.py',REPO/'embryo/spatial_ligand.py',REPO/'embryo/tristable.py']
    pins={str(p):digest(p) for p in paths};tasks={s:plan(cfg,s) for s in ['prefix','suffix']}
    root.mkdir(parents=True);(root/'source').mkdir();(root/'cases').mkdir()
    for i,p in enumerate(paths):shutil.copyfile(p,root/'source'/f'{i:02d}-{p.name}')
    write_new(root/'registration.json',dict(registered_at_utc=datetime.now(timezone.utc).isoformat(),protocol=cfg,sources_sha256=pins,tasks=tasks['prefix']+tasks['suffix']))
    for key in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS']:os.environ[key]='1'
    started=time.perf_counter();records=[]
    with ProcessPoolExecutor(max_workers=2,mp_context=multiprocessing.get_context('spawn')) as pool:
        for stage in ['prefix','suffix']:
            futures={pool.submit(solve_segment,t,cfg,str(root)):t for t in tasks[stage]}
            for future in as_completed(futures):
                try:records.append(future.result())
                except Exception as error:
                    write_new(root/'failure.json',dict(task=futures[future],error=repr(error),completed=len(records)))
                    for pending in futures:pending.cancel()
                    raise
                progress=dict(completed=len(records),total=cfg['execution']['segment_integrations'],stage=stage,elapsed_seconds=time.perf_counter()-started,last=records[-1]['key'])
                tmp=root/'progress.tmp';tmp.write_text(json.dumps(progress,indent=2)+'\n');tmp.replace(root/'progress.json')
                if len(records)%24==0 or len(records)==cfg['execution']['segment_integrations']:print(json.dumps(progress),flush=True)
    require(all(digest(p)==h for p,h in pins.items()),'Source changed during run')
    result=summarize(root,cfg,records);result.update(cases=records,elapsed_seconds=time.perf_counter()-started)
    write_new(root/'result.json',result);write_new(root/'completion.json',dict(result_sha256=digest(root/'result.json'),registration_sha256=digest(root/'registration.json')))
    print({k:result[k] for k in ['complete','numerical_checks_passed','failed_checks','elapsed_seconds']},flush=True);return result

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--protocol',type=Path,required=True);parser.add_argument('--output',type=Path,required=True);parser.add_argument('--execute',action='store_true')
    args=parser.parse_args();require(args.execute,'Read the protocol and pass --execute');run(args.protocol,args.output)
