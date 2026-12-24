"""Independent audit of the formed-profile challenge and withdrawal assay.

No producer imports or additional integrations. The intracellular equations are
written independently as rational activation/repression expressions. Numerical
qualification and effectiveness of a biological instruction are separate.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import time

import numpy as np


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def bounds(p):
    return np.array([(p['vsg1']+p['vsg2'])/p['kdg'],
        (p['vsn1']+p['vsn2'])/p['kdn'],
        (p['vsfr1']+p['vsfr2'])/p['kdfr'], 1.])


def drift(p, x, F, occupancy=None):
    """Full cell rates; an instruction changes receptor occupancy only.

    ``occupancy=None`` means endogenous ligand reception. Explicit occupancy
    must have the cell-array shape and never changes secretion or ligand mass.
    """
    G, N, R, E = np.moveaxis(np.asarray(x), -1, 0)
    h = lambda v, k, exponent: v**exponent/(k**exponent+v**exponent)
    u = F/(p['Kd']+F) if occupancy is None else np.asarray(occupancy)
    return np.stack([
        (p['vsg1']*h(E,p['Kag1'],p['r'])+p['vsg2']*h(G,p['Kag2'],p['s']))
            /(1+(N/p['Kig'])**p['q'])-p['kdg']*G,
        (p['vsn1']/(1+(E/p['Kin1'])**p['u'])+p['vsn2']*h(N,p['Kan'],p['v']))
            /(1+(G/p['Kin2'])**p['w'])-p['kdn']*N,
        p['vsfr1']/(1+N/p['Kifr'])+p['vsfr2']*h(G,p['Kafr'],1)-p['kdfr']*R,
        p['va']*R*u*(1-E)/(p['Ka']+1-E)-p['vin']*E/(p['Ki']+E),
    ], axis=-1)


def source(l, N):
    return l['basal']+l['vsf']*N**l['z']/(l['Kaf']**l['z']+N**l['z'])


def shared_ligand_rhs(l, x, F):
    return source(l,np.asarray(x)[...,1]).mean(-1,keepdims=True)-l['kdf']*F


def bands(GN, B):
    """Strict existing N/G/coactive/Other operational bands."""
    g, n = np.moveaxis(np.asarray(GN)/np.asarray(B[:2]), -1, 0)
    return np.where((n>=.8)&(g<=.1),0,
        np.where((g>=.8)&(n<=.1),1,np.where((g>=.25)&(n>=.25),2,3)))


def paired(values):
    """Preparation-level paired mean/SE, never a cell-independent SE."""
    v = np.asarray(values, dtype=float)
    return dict(mean=float(v.mean()), standard_error=float(v.std(ddof=1)/np.sqrt(len(v))),
        preparations=int(len(v)))


def outcomes(cfg, initial, windows, raw_states):
    """Reconstruct outcomes from R,T,A,P,n,2 windows and raw R,T,A,P,n,4.

    The two instruction axes are low then high. Target masks are fixed by the
    source tags, not reselected after a response. Per-cell masks are descriptive;
    preparation-level summaries remain the replication unit.
    """
    B = bounds(cfg['parameters'])
    normalized = windows/B[:2]
    codes = bands(windows,B)
    donor = bands(initial['donor_GN'],B)
    counts = np.stack([(codes==k).sum(-1) for k in range(4)],-1)
    delta = normalized-normalized[:,:,0:1]
    cell_distance = np.sqrt(np.mean(delta**2,-1))
    directed = np.stack([delta[:,:,1]*np.array([-1.,1.]),
        delta[:,:,2]*np.array([1.,-1.])],axis=2)
    target = np.stack([donor==1,donor==0],axis=0)
    source_bands = np.array([1,0])[None,:,None,None]
    opposite_bands = np.array([0,1])[None,:,None,None]
    intervention_codes = codes[:,:,1:3]
    effective = target[None]&(intervention_codes[:,0]==opposite_bands)&(directed[:,0]>.1).all(-1)
    recovered = effective&(intervention_codes[:,1:]==source_bands[:,None]).all(1)&(cell_distance[:,1:,1:3]<=.05).all(1)
    persisted = effective&(intervention_codes[:,1:]==opposite_bands[:,None]).all(1)
    unresolved = effective&~recovered&~persisted
    ineffective = target[None]&~effective
    hold_delta = np.stack([delta[:,:,3]*np.array([-1.,1.]),
        delta[:,:,4]*np.array([1.,-1.])],axis=2)
    hold_opposite = target[None,None]&(codes[:,:,3:5]==opposite_bands[:,None])&(hold_delta>.1).all(-1)
    return dict(source_codes=donor,GN=normalized,codes=codes,counts=counts,directed=directed,
        held_directed=hold_delta,
        effective=effective,recovered=recovered,persisted=persisted,
        unresolved=unresolved,ineffective=ineffective,targets=target,target_counts=target.sum(-1).T,
        held_effective=hold_opposite[:,0],held_sustained=hold_opposite.all(1),
        cell_rms_vs_sham=cell_distance,
        population_rms_vs_sham=np.sqrt(np.mean(delta**2,axis=(-2,-1))),
        mean_delta_vs_sham=delta.mean(-2),
        raw_full_rms_vs_sham=np.sqrt(np.mean(((raw_states-raw_states[:,:,0:1])/B)**2,axis=(-2,-1))),
        cell_rms_vs_held=np.sqrt(np.mean((normalized[:,:,1:3]-normalized[:,:,3:5])**2,axis=-1)),
        cell_rms_from_source=np.sqrt(np.mean((normalized-initial['donor_GN'][None,None,None]/B[:2])**2,axis=-1)))


def receptor_input(cfg, arm, times, F):
    """Right-continuous saved input; pulse evolution itself ends at t=50."""
    if arm=='sham':
        return np.asarray(F)
    active = np.ones(len(times),dtype=bool) if arm.endswith('_hold') else np.asarray(times)<cfg['pulse_end']
    shape = (len(times),)+(1,)*(np.asarray(F).ndim-1)
    if arm.startswith('low_'):
        cue = cfg['low_gain']*F
    elif arm.startswith('high_'):
        cue = F+cfg['high_offset']
    else:
        raise ValueError('Unknown arm')
    return np.where(active.reshape(shape),cue,F)


def rows(cfg, calculated):
    """Reconstruct human-readable counts without changing the replication unit."""
    result=[]
    fields=['effective','recovered','persisted','unresolved','ineffective','held_effective','held_sustained']
    for ri,solver in enumerate(cfg['solvers']):
        for di,direction in enumerate(['low','high']):
            counts=calculated['targets'][di].sum(-1)
            preparations=[]
            for pi in range(cfg['populations']):
                row=dict(population_id=pi,target_count=int(counts[pi]))
                row.update({name:int(calculated[name][ri,di,pi].sum()) for name in fields})
                preparations.append(row)
            result.append(dict(solver=solver,direction=direction,
                eligible_ids=np.flatnonzero(counts>0).tolist(),target_cells=int(counts.sum()),
                preparations=preparations,totals={name:sum(row[name] for row in preparations) for name in fields}))
    return result


def augmented_rates(cfg, values, signal):
    """Reconstruct full augmented rates, including endogenous mass counters."""
    n = cfg['cells']
    x = values[...,:4*n].reshape(values.shape[:-1]+(n,4))
    F = values[...,4*n:5*n]
    dx = drift(cfg['parameters'],x,F,signal/(cfg['parameters']['Kd']+signal))
    q = source(cfg['ligand_parameters'],x[...,1])
    loss = cfg['ligand_parameters']['kdf']*F
    dF = q.mean(-1,keepdims=True)-loss
    return np.concatenate([dx.reshape(values.shape[:-1]+(4*n,)),dF,
        x[...,:2].reshape(values.shape[:-1]+(2*n,)),
        q.sum(-1,keepdims=True),loss.sum(-1,keepdims=True)],axis=-1)


def audit(root):
    started = time.perf_counter()
    root = Path(root)
    load = lambda name: json.loads((root/name).read_text())
    cfg, result = load('registration.json'), load('result.json')
    initial = dict(np.load(root/'initial.npz',allow_pickle=False))
    B, n, P = bounds(cfg['parameters']),cfg['cells'],cfg['populations']
    limits = cfg['limits']
    checks,numerical = [],[]
    def check(name,value,limit=0.):
        checks.append(dict(name=name,value=float(value),limit=float(limit),
            passed=bool(np.isfinite(value) and value<=limit)))
    def number(name,value,limit):
        numerical.append(dict(name=name,value=float(value),limit=float(limit),
            passed=bool(np.isfinite(value) and value<=limit)))
    check('registration_hash',sha(root/'registration.json')!=result['protocol_sha256'])
    parent = Path(cfg['parent']['root'])
    for name,pin in cfg['parent']['hashes'].items():
        check('parent/'+name,sha(parent/name)!=pin)
    for name,pin in result.get('artifact_hashes',{}).items():
        check('artifact/'+name,sha(root/name)!=pin)
    launch=load('launch.json')
    accuracy=Path(launch['accuracy_root'])
    for name,pin in launch['accuracy_hashes'].items():
        check('accuracy/'+name,sha(accuracy/name)!=pin)
    accuracy_result=json.loads((accuracy/'result.json').read_text())
    accuracy_audit=json.loads((accuracy/'independent_audit.json').read_text())
    check('accuracy_prerequisite',not(accuracy_result['numerical_pass'] and accuracy_audit['qualified']))
    check('launch_protocol_hash',launch['protocol_sha256']!=sha(root/'registration.json'))
    repository = Path(__file__).resolve().parents[2]
    for name,pin in load('sources.json').items():
        relative = Path(name)
        if relative.is_absolute(): relative=relative.relative_to(repository)
        check('snapshot/'+str(relative),sha(root/'source'/relative)!=pin)
        check('live/'+str(relative),sha(repository/relative)!=pin)
    parent_cfg = json.loads((parent/'registration.json').read_text())
    with np.load(parent/'arrays.npz',allow_pickle=False) as data:
        index = (0,199,0,2,0)
        for key,parent_key in [('x','state'),('F','ligand'),('production','production'),('degradation','degradation')]:
            check('source/'+key,not np.array_equal(initial[key],data[parent_key][index]))
        check('source/donor_GN',not np.array_equal(initial['donor_GN'],data['window_GN'][0,3,0,2,0]))
        check('source/ids',not np.array_equal(initial['ids'],data['ids']))
        check('source/time',float(data['times'][199])!=200.)
    check('bounded_populations',P!=24 or n!=16)
    check('all_population_ids',not np.array_equal(initial['ids'],np.arange(P)))
    check('unchanged_cell_kinetics',cfg['parameters']!=parent_cfg['parameters'])
    check('unchanged_ligand_kinetics',cfg['ligand_parameters']!=parent_cfg['ligand_parameters'])
    check('source_selection',cfg['source']!=dict(timestep_index=0,sample_index=199,time=200.,
        amplitude_index=0,noise_index=2,context_index=0,readout_index=3))
    check('source/initial_total',not np.array_equal(initial['initial_total'],
        np.full(P,n*parent_cfg['initial_ligand'])))
    inherited=abs(initial['F'].sum(-1)-initial['initial_total']-initial['production']+initial['degradation'])
    inherited/=np.maximum.reduce([initial['initial_total'],abs(initial['production']),abs(initial['degradation'])])
    check('source/inherited_budget',inherited.max(),limits['relative_budget'])
    check('bounded_arms',cfg['arms']!=['sham','low_withdraw','high_withdraw','low_hold','high_hold'])
    check('bounded_cues',cfg['low_gain']!=.25 or cfg['high_offset']!=.12 or cfg['pulse_end']!=50.)
    check('bounded_window',cfg['duration']!=150. or cfg['readout_times']!=[50.,100.,150.] or cfg['readout_window']!=10.)
    times=np.arange(0.,cfg['duration']+cfg['sample_interval']/2,cfg['sample_interval'])
    solvers=list(cfg['solvers'])
    check('two_reference_methods',set(solvers)!={'BDF','Radau'})
    check('fixed_solver_tolerances',any(v['method']!=k or v['rtol']!=1e-9 or v['atol']!=1e-11 for k,v in cfg['solvers'].items()))
    names={f'{pi:02d}-{arm}-{solver}.npz' for pi in range(P) for arm in cfg['arms'] for solver in solvers}
    check('bounded_case_set',{p.name for p in (root/'cases').glob('*.npz')}!=names)
    expected_tasks=[dict(pi=pi,arm=arm,solver=solver,key=f'{pi:02d}-{arm}-{solver}')
        for pi in range(P) for arm in cfg['arms'] for solver in solvers]
    check('launch_tasks',launch['tasks']!=expected_tasks)
    check('declared_task_budget',len(expected_tasks)!=cfg['maximum_integrations'])
    records={r['key']:r for r in result['cases']}
    check('record_set',set(records)!={p[:-4] for p in names})
    for task in expected_tasks:
        key=task['key'];record=records[key]
        check('record/'+key,any(record[k]!=v for k,v in task.items()) or not record['success'])
        check('record_hash/'+key,sha(root/'cases'/(key+'.npz'))!=record['sha256'])
    windows=np.empty((2,3,5,P,n,2))
    raw=np.empty((2,3,5,P,n,4))
    scales=np.r_[np.tile(B,n),np.full(n,cfg['initial_ligand'])]
    Fbound=max(float(source(cfg['ligand_parameters'],B[1])/cfg['ligand_parameters']['kdf']),float(initial['F'].max()))
    physical_scales=np.r_[np.tile(B,n),np.full(n,Fbound)]
    samples={}
    internal_samples={}
    max_rhs=max_window=max_budget=max_spread=max_box=boundary_difference=0.
    expected_numerical={}
    for ri,solver in enumerate(solvers):
        for ai,arm in enumerate(cfg['arms']):
            for pi in range(P):
                key=f'{pi:02d}-{arm}-{solver}'
                data=dict(np.load(root/'cases'/(key+'.npz'),allow_pickle=False))
                values=data['state']
                prefix=key+'/'
                check(prefix+'times',not np.array_equal(data['times'],times))
                expected_numerical[f'times/{pi}/{arm}/{solver}']=(float(not np.array_equal(data['times'],times)),0.)
                check(prefix+'state_shape',values.shape!=(len(times),7*n+2))
                check(prefix+'finite',not all(np.isfinite(data[k]).all() for k in ['state','internal_state','window_GN','signal','rhs','initial']))
                expected_numerical[f'finite/{pi}/{arm}/{solver}']=(float(not(np.isfinite(values).all() and np.isfinite(data['internal_state']).all())),0.)
                start=np.r_[initial['x'][pi].ravel(),initial['F'][pi],np.zeros(2*n),initial['production'][pi],initial['degradation'][pi]]
                check(prefix+'source_initial',not np.array_equal(data['initial'],start))
                check(prefix+'sampled_initial',not np.array_equal(values[0],start))
                check(prefix+'internal_initial',not np.array_equal(data['internal_state'][0],start))
                check(prefix+'internal_endpoint',not np.array_equal(data['internal_state'][-1],values[-1]))
                check(prefix+'internal_interval',max(abs(data['internal_times'][0]),abs(data['internal_times'][-1]-cfg['duration'])))
                check(prefix+'internal_order',not (np.diff(data['internal_times'])>0).all())
                check(prefix+'exact_cue_boundary',not (data['internal_times']==cfg['pulse_end']).any())
                check(prefix+'boundary_before',abs(values[round(cfg['pulse_end']/cfg['sample_interval'])]-data['boundary_before']).max())
                boundary_difference=max(boundary_difference,float(abs(data['boundary_before']-data['boundary_after']).max()))
                check(prefix+'split_continuity',abs(data['boundary_before']-data['boundary_after']).max())
                expected_signal=receptor_input(cfg,arm,times,values[:,4*n:5*n])
                check(prefix+'saved_signal',abs(expected_signal-data['signal']).max(),0.)
                rhs_error=float(abs(augmented_rates(cfg,values,expected_signal)-data['rhs']).max())
                check(prefix+'saved_rhs',rhs_error,limits['independent_rhs'])
                max_rhs=max(max_rhs,rhs_error)
                for ti,t in enumerate(cfg['readout_times']):
                    j=round(t/cfg['sample_interval'])
                    k=round((t-cfg['readout_window'])/cfg['sample_interval'])
                    expected=((values[j,5*n:7*n]-values[k,5*n:7*n])/cfg['readout_window']).reshape(n,2)
                    error=float(abs(expected-data['window_GN'][ti]).max())
                    check(prefix+f'window/{ti}',error,limits['independent_window'])
                    max_window=max(max_window,error)
                    raw[ri,ti,ai,pi]=values[j,:4*n].reshape(n,4)
                windows[ri,:,ai,pi]=data['window_GN']
                for label,states in [('sampled',values),('internal',data['internal_state'])]:
                    physical=states[:,:5*n]/physical_scales
                    violation=max(0.,float(-physical.min()),float((physical-1).max(initial=0.)))
                    max_box=max(max_box,violation)
                    F=states[:,4*n:5*n]
                    origin=initial['initial_total'][pi]
                    budget=abs(F.sum(-1)-origin-states[:,-2]+states[:,-1])/np.maximum.reduce([
                        np.full(len(states),origin),abs(states[:,-2]),abs(states[:,-1])])
                    max_budget=max(max_budget,float(budget.max()))
                    max_spread=max(max_spread,float(np.ptp(F,axis=-1).max()))
                samples[(pi,arm,solver)]=values
                internal_samples[(pi,arm,solver)]=(data['internal_times'],data['internal_state'],data['rhs'])
    number('physical_box',max_box,limits['physical_box'])
    number('relative_budget',max_budget,limits['relative_budget'])
    number('shared_spread',max_spread,limits['shared_spread'])
    check('all_saved_rhs',max_rhs,limits['independent_rhs'])
    check('all_saved_windows',max_window,limits['independent_window'])
    path_difference=window_difference=prefix_difference=internal_prefix_difference=intervention_locality=0.
    for pi in range(P):
        for arm in cfg['arms']:
            first,second=[samples[(pi,arm,solver)] for solver in solvers]
            path_difference=max(path_difference,float(abs((first[:,:5*n]-second[:,:5*n])/scales).max()))
        for solver in solvers:
            sham_rhs=internal_samples[(pi,'sham',solver)][2][0]
            disallowed=np.ones(7*n+2,dtype=bool);disallowed[3:4*n:4]=False
            for arm in cfg['arms']:
                rhs=internal_samples[(pi,arm,solver)][2][0]
                intervention_locality=max(intervention_locality,float(abs((rhs-sham_rhs)[disallowed]).max()))
            for direction in ['low','high']:
                withdrawn=samples[(pi,direction+'_withdraw',solver)]
                hold=samples[(pi,direction+'_hold',solver)]
                through=round(cfg['pulse_end']/cfg['sample_interval'])+1
                prefix_difference=max(prefix_difference,float(abs(withdrawn[:through]-hold[:through]).max()))
                check(f'prefix/{pi}/{solver}/{direction}',not np.array_equal(withdrawn[:through],hold[:through]))
                t1,z1,_=internal_samples[(pi,direction+'_withdraw',solver)]
                t2,z2,_=internal_samples[(pi,direction+'_hold',solver)]
                mask1=t1<=cfg['pulse_end'];mask2=t2<=cfg['pulse_end']
                mismatch=not(np.array_equal(t1[mask1],t2[mask2]) and np.array_equal(z1[mask1],z2[mask2]))
                internal_prefix_difference=max(internal_prefix_difference,float(mismatch))
                check(f'internal_prefix/{pi}/{solver}/{direction}',mismatch)
    window_difference=float(abs((windows[0]-windows[1])/B[:2]).max())
    number('normalized_solver_path',path_difference,limits['normalized_solver_path'])
    number('solver_window',window_difference,limits['solver_window'])
    number('prefix_equality',prefix_difference,limits['prefix_equality'])
    calculated=outcomes(cfg,initial,windows,raw)
    decisions=['codes','effective','recovered','persisted','unresolved','ineffective','held_effective','held_sustained']
    disagreements=sum(int(np.count_nonzero(calculated[k][0]!=calculated[k][1])) for k in decisions)
    number('solver_decision_disagreements',disagreements,limits['solver_decision_disagreements'])
    check('reported/readout_names',set(result['readouts'])!=set(calculated))
    for name,value in calculated.items():
        expected=np.asarray(value)
        actual=np.asarray(result['readouts'][name])
        if expected.shape!=actual.shape:
            check('reported/readout_shape/'+name,1.)
        elif expected.dtype.kind in 'biu':
            check('reported/readout/'+name,not np.array_equal(actual,expected))
        else:
            check('reported/readout/'+name,abs(actual-expected).max(initial=0.),1e-11)
    check('reported/rows',result['rows']!=rows(cfg,calculated))
    expected_numerical.update({
        'source_equality':(0.,limits['source_equality']),
        'physical_box':(max_box,limits['physical_box']),
        'relative_budget':(max_budget,limits['relative_budget']),
        'shared_spread':(max_spread,limits['shared_spread']),
        'window_reconstruction':(max_window,limits['independent_window']),
        'boundary_continuity':(boundary_difference,0.),
        'intervention_locality':(intervention_locality,0.),
        'prefix_equality':(float(prefix_difference!=0.),0.),
        'internal_prefix_equality':(internal_prefix_difference,0.),
        'solver_path':(path_difference,limits['normalized_solver_path']),
        'solver_window':(window_difference,limits['solver_window']),
        'solver_decision_disagreements':(disagreements,limits['solver_decision_disagreements']),
        'source_ligand_uniform':(float(np.ptp(initial['F'],axis=-1).max()),limits['shared_spread']),
        'low_input_below_branch_ends':(cfg['low_gain']*Fbound,min(cfg['fold_rationale']['G_lower_fold'],cfg['fold_rationale']['coactive_lower_fold'])),
        'high_input_above_N_branch_end':(cfg['fold_rationale']['N_upper_fold'],cfg['high_offset']),
    })
    produced={c['name']:c for c in result['numerical_checks']}
    check('reported/numerical_names',set(produced)!=set(expected_numerical))
    for name,(value,limit) in expected_numerical.items():
        other=produced[name]
        check('reported/numerical/'+name,max(abs(value-other['value']),abs(limit-other['limit']),
            float(bool(np.isfinite(value) and value<=limit)!=other['passed'])),1e-11)
    expected_pass=all(np.isfinite(value) and value<=limit for value,limit in expected_numerical.values())
    check('reported/numerical_pass',result['numerical_pass']!=expected_pass)
    check('reported/complete',not result['complete'])
    check('reported/populations',result['populations']!=P)
    check('reported/trajectories',result['trajectory_count']!=len(names))
    check('reported/solver_segments',result['solver_segments']!=2*len(names))
    check('reported/no_new_developmental_histories',result['new_developmental_histories']!=0)
    check('reported/efficacy_separate',result['cue_effectiveness_is_numerical_gate'])
    check('reported/ligand_bound',abs(result['endogenous_ligand_bound']-Fbound),1e-14)
    number('all_producer_numerical_gates',not expected_pass,0.)
    return dict(version='formed-profile-challenge-independent-audit-v1',
        passed=all(c['passed'] for c in checks),numerical_pass=all(c['passed'] for c in numerical),
        qualified=all(c['passed'] for c in checks) and all(c['passed'] for c in numerical),
        checks=checks,numerical_checks=numerical,
        effective_counts=calculated['effective'].sum((-2,-1)).tolist(),
        recovered_counts=calculated['recovered'].sum((-2,-1)).tolist(),
        persisted_counts=calculated['persisted'].sum((-2,-1)).tolist(),
        unresolved_counts=calculated['unresolved'].sum((-2,-1)).tolist(),
        source_group_counts=np.stack([(calculated['source_codes']==k).sum(-1) for k in range(4)],-1).tolist(),
        result_sha256=sha(root/'result.json'),elapsed_seconds=time.perf_counter()-started,
        limitations='Independent reconstruction of saved full rates, endogenous budgets, common states, windows, solver agreement and response definitions. No additional integrations or experimental identity validation.')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root')
    args=parser.parse_args()
    result=audit(args.root)
    (Path(args.root)/'independent_audit.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print(json.dumps(dict(passed=result['passed'],numerical_pass=result['numerical_pass'],qualified=result['qualified'],
        checks=len(result['checks']),failed=[c for c in result['checks']+result['numerical_checks'] if not c['passed']])))
    raise SystemExit(0 if result['passed'] else 1)
