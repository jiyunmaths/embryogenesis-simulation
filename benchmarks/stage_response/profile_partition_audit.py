"""Independent reader for the bounded profile-partition pilot.

No producer imports or additional integrations. Capacities are fixed abstract
compartment volumes after the prescribed partition; this is not 3D cytokinesis.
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
        (p['vsfr1']+p['vsfr2'])/p['kdfr'],1.])


def cell_drift(p,x,F):
    """Full cell equations, independently written as rational functions."""
    G,N,R,E=np.moveaxis(np.asarray(x),-1,0)
    h=lambda v,k,power:v**power/(k**power+v**power)
    return np.stack([
        (p['vsg1']*h(E,p['Kag1'],p['r'])+p['vsg2']*h(G,p['Kag2'],p['s']))
            /(1+(N/p['Kig'])**p['q'])-p['kdg']*G,
        (p['vsn1']/(1+(E/p['Kin1'])**p['u'])+p['vsn2']*h(N,p['Kan'],p['v']))
            /(1+(G/p['Kin2'])**p['w'])-p['kdn']*N,
        p['vsfr1']/(1+N/p['Kifr'])+p['vsfr2']*h(G,p['Kafr'],1)-p['kdfr']*R,
        p['va']*R*F/(p['Kd']+F)*(1-E)/(p['Ka']+1-E)-p['vin']*E/(p['Ki']+E),
    ],axis=-1)


def source(l,N):
    return l['basal']+l['vsf']*N**l['z']/(l['Kaf']**l['z']+N**l['z'])


def augmented_rates(cfg,y,capacities):
    """State [4n x, scalar ligand amount, 2n GN integrals, P,D]."""
    capacities=np.asarray(capacities);n=len(capacities);y=np.asarray(y)
    x=y[...,:4*n].reshape(y.shape[:-1]+(n,4));Q=y[...,4*n]
    F=Q/capacities.sum()
    production=np.sum(capacities*source(cfg['ligand_parameters'],x[...,1]),axis=-1)
    loss=cfg['ligand_parameters']['kdf']*Q
    return np.concatenate([cell_drift(cfg['parameters'],x,F[...,None]).reshape(y.shape[:-1]+(4*n,)),
        (production-loss)[...,None],x[...,:2].reshape(y.shape[:-1]+(2*n,)),
        production[...,None],loss[...,None]],axis=-1)


def complex_jacobian(cfg,y,capacities):
    """Independent analytic-continuation derivative for small preflight tests."""
    y=np.asarray(y,dtype=float);J=np.empty((len(y),len(y)))
    for j in range(len(y)):
        point=y.astype(complex);point[j]+=1e-25j
        J[:,j]=np.imag(augmented_rates(cfg,point,capacities))/1e-25
    return J


def band_codes(GN,B):
    g,n=np.moveaxis(np.asarray(GN)/np.asarray(B[:2]),-1,0)
    return np.where((n>=.8)&(g<=.1),0,np.where((g>=.8)&(n<=.1),1,
        np.where((g>=.25)&(n>=.25),2,3)))


def fork(initial,pi,arm):
    """Independent conservative partition construction, no fate-state copying."""
    source_x=initial['x'][pi]
    if arm=='undivided':
        family=np.arange(len(source_x));capacities=np.ones(len(source_x));x=source_x.copy()
    elif arm in ['copied','partitioned']:
        family=np.repeat(np.arange(len(source_x)),2)
        fractions=np.array([.45,.55])
        capacities=np.tile(fractions,len(source_x))
        x=source_x[family].copy()
        if arm=='partitioned':x[:,:3]*=(.5/capacities)[:,None]
    else:
        raise ValueError('Unknown partition arm')
    y=np.r_[x.ravel(),initial['Q'][pi],np.zeros(2*len(x)),initial['production'][pi],initial['degradation'][pi]]
    return dict(x=x,capacities=capacities,family=family,y=y)


def case_outcomes(cfg,initial,cache,pi,arm,method):
    """Fixed source tags and actual one/two-cell families; no duplicated n."""
    B=bounds(cfg['parameters']);d=cache[(pi,arm,method)];mother=cache[(pi,'undivided',method)]
    family=np.asarray(d['family']);capacities=np.asarray(d['capacities']);n=len(family)
    source_codes=band_codes(initial['donor_GN'][pi],B)
    GN=d['window_GN']/B[:2];codes=band_codes(d['window_GN'],B)
    baseline=mother['window_GN']/B[:2]
    distance=np.sqrt(np.mean((GN-baseline[:,family])**2,axis=-1))
    indices=[round(t/cfg['sample_interval']) for t in cfg['readout_times']]
    raw=d['state'][indices,:4*n].reshape(len(indices),n,4)/B
    original=mother['state'][indices,:4*cfg['cells']].reshape(len(indices),cfg['cells'],4)/B
    full_distance=np.sqrt(np.mean((raw-original[:,family])**2,axis=-1))
    band_retained=(codes==source_codes[family]).all(0)
    retained_cell=band_retained&(distance<=cfg['limits']['profile_GN_distance']).all(0)
    weighted=[];retained_counts=[];band_counts=[];family_retained=[];all_N=[];all_G=[]
    for mother_id in range(cfg['cells']):
        selected=family==mother_id
        weight=capacities[selected]/capacities[selected].sum()
        weighted.append(np.sum(GN[:,selected]*weight[None,:,None],axis=1))
        retained_counts.append(int(retained_cell[selected].sum()))
        band_counts.append(int(band_retained[selected].sum()))
        family_retained.append(bool(retained_cell[selected].all()))
        all_N.append((codes[:,selected]==0).all(1))
        all_G.append((codes[:,selected]==1).all(1))
    all_N=np.stack(all_N,axis=-1);all_G=np.stack(all_G,axis=-1)
    opposing=(all_N.sum(-1)>=2)&(all_G.sum(-1)>=2)
    source_opposing=(source_codes==0).sum()>=2 and (source_codes==1).sum()>=2
    initial_x=d['initial_y'][:4*n].reshape(n,4)
    source_rate=float(np.sum(capacities*source(cfg['ligand_parameters'],initial_x[:,1])))
    baseline_rate=float(source(cfg['ligand_parameters'],initial['x'][pi,:,1]).sum())
    return dict(key=f'{pi}-{arm}-{method}',population_id=int(initial['ids'][pi]),arm=arm,method=method,
        source_codes=source_codes,codes=codes,GNnormalized=GN,
        cell_rms_vs_undivided=distance,raw_full_rms_vs_undivided=full_distance,
        weighted_family_GN=np.stack(weighted,axis=1),retained_cell=retained_cell,
        family_retained_counts=np.array(retained_counts),family_band_counts=np.array(band_counts),
        family_retained=np.array(family_retained),family_sizes=np.bincount(family,minlength=cfg['cells']),
        all_N=all_N,all_G=all_G,source_opposing=bool(source_opposing),
        opposing=opposing,retained_opposing=bool(source_opposing and opposing.all()),
        initial_source_rate=source_rate,initial_source_rate_change=source_rate-baseline_rate,
        initial_source_rate_relative_change=(source_rate-baseline_rate)/baseline_rate)


def audit(root):
    started=time.perf_counter();root=Path(root)
    load=lambda name:json.loads((root/name).read_text())
    cfg,result=load('registration.json'),load('result.json')
    initial=dict(np.load(root/'initial.npz',allow_pickle=False));B=bounds(cfg['parameters'])
    P,mothers=cfg['populations'],cfg['cells'];limits=cfg['limits']
    checks,numerical=[],[]
    def check(name,value,limit=0.):
        checks.append(dict(name=name,value=float(value),limit=float(limit),
            passed=bool(np.isfinite(value) and value<=limit)))
    def number(name,value,limit):
        numerical.append(dict(name=name,value=float(value),limit=float(limit),
            passed=bool(np.isfinite(value) and value<=limit)))
    check('registration_hash',sha(root/'registration.json')!=result['protocol_sha256'])
    parent=Path(cfg['parent']['root'])
    for name,pin in cfg['parent']['hashes'].items():check('parent/'+name,sha(parent/name)!=pin)
    for name,pin in result['artifact_hashes'].items():check('artifact/'+name,sha(root/name)!=pin)
    repository=Path(__file__).resolve().parents[2]
    for name,pin in load('sources.json').items():
        relative=Path(name)
        if relative.is_absolute():relative=relative.relative_to(repository)
        check('snapshot/'+str(relative),sha(root/'source'/relative)!=pin)
        check('live/'+str(relative),sha(repository/relative)!=pin)
    parent_cfg=json.loads((parent/'registration.json').read_text())
    check('unchanged_cell_parameters',cfg['parameters']!=parent_cfg['parameters'])
    check('unchanged_ligand_parameters',cfg['ligand_parameters']!=parent_cfg['ligand_parameters'])
    check('unchanged_ligand_normalization',cfg['initial_ligand']!=parent_cfg['initial_ligand'])
    check('fixed_cohort',P!=24 or mothers!=16)
    check('fixed_arms',cfg['arms']!=['undivided','copied','partitioned'])
    check('fixed_methods',cfg['methods']!=['BDF','Radau'])
    check('fixed_partition',cfg['daughter_capacities']!=[.45,.55] or cfg['intracellular_amount_fractions']!=[.5,.5] or cfg['parent_capacity']!=1.)
    check('fixed_horizon',cfg['duration']!=100. or cfg['readout_times']!=[50.,100.] or cfg['readout_window']!=10. or cfg['sample_interval']!=1.)
    check('fixed_solvers',cfg['solvers']!=dict(rtol=1e-9,atol=1e-11,max_step=1.))
    check('bounded_execution',cfg['execution']!=dict(maximum_integrations=144,new_prefix_integrations=0,root_calls=0,fits=0,new_developmental_histories=0))
    check('fixed_source',cfg['source']!=dict(timestep_index=0,sample_index=199,amplitude_index=0,
        noise_index=2,context_index=0,readout_index=3,absolute_time=200.))
    with np.load(parent/'arrays.npz',allow_pickle=False) as original:
        index=(0,199,0,2,0)
        for key,source_key in [('x','state'),('F','ligand'),('production','production'),('degradation','degradation')]:
            check('source/'+key,not np.array_equal(initial[key],original[source_key][index]))
        check('source/Q',not np.array_equal(initial['Q'],original['ligand'][index].sum(-1)))
        check('source/GN_tags',not np.array_equal(initial['donor_GN'],original['window_GN'][0,3,0,2,0]))
        check('source/ids',not np.array_equal(initial['ids'],original['ids']))
        check('source/time',float(original['times'][199])!=200.)
    with np.load(parent/'initial.npz',allow_pickle=False) as origin:
        check('source/budget_origin',not np.array_equal(initial['initial_total'],origin['F'][0].sum(-1)))
    check('all_population_ids',not np.array_equal(initial['ids'],np.arange(P)))
    check('source/uniform_ligand',np.ptp(initial['F'],axis=-1).max(),limits['source_uniform_ligand'])
    source_budget=abs(initial['Q']-initial['initial_total']-initial['production']+initial['degradation'])
    source_scale=np.maximum.reduce([initial['initial_total'],abs(initial['production']),abs(initial['degradation'])])
    check('source/budget',np.max(source_budget/source_scale),limits['source_budget'])
    names={f'{pi}-{arm}-{method}.npz' for pi in range(P) for arm in cfg['arms'] for method in cfg['methods']}
    check('case_set',{p.name for p in (root/'cases').glob('*.npz')}!=names)
    check('bounded_integrations',len(names)!=cfg['execution']['maximum_integrations'])
    times=np.arange(0.,101.);indices=np.array([50,100]);cache={}
    maxima={k:0. for k in ['initial_equality','capacity','amount','erk_partition','ligand_partition',
        'negativity','erk_box','budget','rhs','windows','source_signal','copy_path','copy_windows','copy_budget',
        'solver_path','solver_windows','solver_budget']}
    for pi in range(P):
        for arm in cfg['arms']:
            prepared=fork(initial,pi,arm);v=prepared['capacities'];family=prepared['family'];n=len(v)
            maxima['capacity']=max(maxima['capacity'],abs(v.sum()-mothers))
            for mother in range(mothers):
                selected=family==mother
                amount=np.sum(v[selected,None]*prepared['x'][selected,:3],axis=0)
                maxima['amount']=max(maxima['amount'],float(abs((amount-initial['x'][pi,mother,:3])/B[:3]).max()))
                maxima['erk_partition']=max(maxima['erk_partition'],float(abs(prepared['x'][selected,3]-initial['x'][pi,mother,3]).max()))
            for method in cfg['methods']:
                key=f'{pi}-{arm}-{method}';d=dict(np.load(root/'cases'/(key+'.npz'),allow_pickle=False))
                cache[(pi,arm,method)]=d;y=d['state'];prefix=key+'/'
                check(prefix+'shape',y.shape!=(101,6*n+3))
                check(prefix+'times',not np.array_equal(d['times'],times))
                check(prefix+'finite',not all(np.isfinite(d[k]).all() for k in ['state','internal_state','window_GN','rhs','signal']))
                check(prefix+'family',not np.array_equal(d['family'],family))
                check(prefix+'capacities',not np.array_equal(d['capacities'],v))
                check(prefix+'initial_y',not np.array_equal(d['initial_y'],prepared['y']))
                for state in [y[0],d['internal_state'][0]]:
                    maxima['initial_equality']=max(maxima['initial_equality'],float(abs(state-prepared['y']).max()))
                check(prefix+'accepted_endpoint',not np.array_equal(y[-1],d['internal_state'][-1]))
                check(prefix+'accepted_clock',not(np.diff(d['internal_times'])>0).all() or d['internal_times'][0]!=0. or d['internal_times'][-1]!=100.)
                check(prefix+'maximum_step',max(0.,float(np.diff(d['internal_times']).max()-cfg['solvers']['max_step']-1e-12)))
                signal=y[:,4*n]/v.sum()
                check(prefix+'signal',abs(signal-d['signal']).max(),limits['independent_rhs'])
                maxima['source_signal']=max(maxima['source_signal'],float(abs(signal[0]-initial['F'][pi]).max()))
                error=float(abs(augmented_rates(cfg,y,v)-d['rhs']).max())
                check(prefix+'rates',error,limits['independent_rhs']);maxima['rhs']=max(maxima['rhs'],error)
                for ti,t in enumerate(cfg['readout_times']):
                    begin=round(t-cfg['readout_window']);end=round(t)
                    mean=((y[end,4*n+1:6*n+1]-y[begin,4*n+1:6*n+1])/cfg['readout_window']).reshape(n,2)
                    maxima['windows']=max(maxima['windows'],float(abs(mean-d['window_GN'][ti]).max()))
                for states in [y,d['internal_state']]:
                    cell=states[:,:4*n].reshape(-1,n,4)
                    maxima['negativity']=max(maxima['negativity'],float((-cell/B).max()),float((-states[:,4*n]/(mothers*cfg['initial_ligand'])).max()))
                    maxima['erk_box']=max(maxima['erk_box'],float((-cell[...,3]).max()),float((cell[...,3]-1.).max()))
                    origin=initial['initial_total'][pi];production=states[:,-2];degradation=states[:,-1]
                    scale=np.maximum.reduce([np.full(len(states),origin),abs(production),abs(degradation)])
                    maxima['budget']=max(maxima['budget'],float((abs(states[:,4*n]-origin-production+degradation)/scale).max()))
    # Full paired-method and concentration-copy equivalence paths are checked
    # after all cases exist, including scalar pool and inherited counters.
    for pi in range(P):
        for arm in cfg['arms']:
            a,b=[cache[(pi,arm,method)] for method in cfg['methods']];n=len(a['capacities'])
            scale=np.r_[np.tile(B,n),mothers*cfg['initial_ligand']]
            maxima['solver_path']=max(maxima['solver_path'],float(abs((a['state'][:,:4*n+1]-b['state'][:,:4*n+1])/scale).max()))
            maxima['solver_windows']=max(maxima['solver_windows'],float(abs((a['window_GN']-b['window_GN'])/B[:2]).max()))
            maxima['solver_budget']=max(maxima['solver_budget'],float(abs((a['state'][:,-2:]-b['state'][:,-2:])/(mothers*cfg['initial_ligand'])).max()))
        for method in cfg['methods']:
            a=cache[(pi,'undivided',method)];b=cache[(pi,'copied',method)];family=b['family'];n=len(family)
            cell=a['state'][:,:4*mothers].reshape(-1,mothers,4)[:,family]
            copied=b['state'][:,:4*n].reshape(-1,n,4)
            maxima['copy_path']=max(maxima['copy_path'],float(abs((copied-cell)/B).max()),
                float(abs(a['state'][:,4*mothers]-b['state'][:,4*n]).max()/(mothers*cfg['initial_ligand'])))
            maxima['copy_windows']=max(maxima['copy_windows'],float(abs((b['window_GN']-a['window_GN'][:,family])/B[:2]).max()))
            maxima['copy_budget']=max(maxima['copy_budget'],float(abs((a['state'][:,-2:]-b['state'][:,-2:])/(mothers*cfg['initial_ligand'])).max()))
    calculated={}
    for pi in range(P):
        for arm in cfg['arms']:
            for method in cfg['methods']:calculated[(pi,arm,method)]=case_outcomes(cfg,initial,cache,pi,arm,method)
    reported={row['key']:row for row in result['outcomes']}
    expected_keys={value['key'] for value in calculated.values()}
    check('reported/outcome_keys',set(reported)!=expected_keys or len(result['outcomes'])!=len(expected_keys))
    for value in calculated.values():
        key=value['key'];other=reported[key]
        check('reported/outcome_fields/'+key,set(other)!=set(value))
        for name,expected in value.items():
            if isinstance(expected,str):
                check('reported/'+key+'/'+name,other[name]!=expected)
                continue
            expected=np.asarray(expected);actual=np.asarray(other[name])
            if expected.shape!=actual.shape:
                check('reported/'+key+'/'+name+'/shape',1.)
            elif expected.dtype.kind in 'biu':
                check('reported/'+key+'/'+name,not np.array_equal(actual,expected))
            else:
                check('reported/'+key+'/'+name,abs(actual-expected).max(initial=0.),1e-11)
    rows=[]
    for arm in cfg['arms']:
        for method in cfg['methods']:
            selected=[calculated[(pi,arm,method)] for pi in range(P)]
            rows.append(dict(arm=arm,method=method,
                retained_opposing_count=sum(o['retained_opposing'] for o in selected),
                mean_retained_maternal_family_fraction=float(np.mean([np.mean(o['family_retained']) for o in selected])),
                source_band_family_fractions=dict(
                    all=float(np.mean([np.mean(o['family_band_counts']==o['family_sizes']) for o in selected])),
                    some=float(np.mean([np.mean((o['family_band_counts']>0)&(o['family_band_counts']<o['family_sizes'])) for o in selected])),
                    none=float(np.mean([np.mean(o['family_band_counts']==0) for o in selected])))))
    for i,row in enumerate(rows):
        other=result['rows'][i]
        check(f'reported/row/{i}/identity',other['arm']!=row['arm'] or other['method']!=row['method'])
        check(f'reported/row/{i}/retained_opposing',other['retained_opposing_count']!=row['retained_opposing_count'])
        check(f'reported/row/{i}/fraction',abs(other['mean_retained_maternal_family_fraction']-row['mean_retained_maternal_family_fraction']),1e-12)
        for band,value in row['source_band_family_fractions'].items():
            check(f'reported/row/{i}/bands/{band}',abs(other['source_band_family_fractions'][band]-value),1e-12)
    source_codes=band_codes(initial['donor_GN'],B)
    source_opposing=((source_codes==0).sum(-1)>=2)&((source_codes==1).sum(-1)>=2)
    check('reported/source_codes',not np.array_equal(result['source_codes'],source_codes))
    check('reported/source_opposing_count',result['source_opposing_count']!=int(source_opposing.sum()))
    check('reported/source_opposing_ids',result['source_opposing_ids']!=initial['ids'][source_opposing].tolist())
    records={row['key']:row for row in result['records']}
    check('record_set',set(records)!=expected_keys or len(result['records'])!=len(expected_keys))
    for (pi,arm,method),value in calculated.items():
        key=value['key'];record=records[key]
        check('record/'+key,record['population_id']!=pi or record['arm']!=arm or record['method']!=method)
        check('record_hash/'+key,record['sha256']!=sha(root/'cases'/(key+'.npz')))
        check('record_json/'+key,load('cases/'+key+'.json')!=record)
    # Reconstruct every producer gate from independently read arrays. The RHS
    # gate uses our rational formula, so tiny operation-order differences are
    # allowed only in reproducing its reported numeric value, not its limit.
    expected_numeric=[]
    def expected(name,value,limit=0.):
        expected_numeric.append(dict(name=name,value=float(value),limit=float(limit),
            passed=bool(np.isfinite(value) and value<=limit)))
    expected('source_ligand_uniform',np.ptp(initial['F'],axis=-1).max(),limits['source_uniform_ligand'])
    expected('source_Q_total',abs(initial['Q']-initial['F'].sum(-1)).max(),limits['initial_equality'])
    expected('inherited_source_budget',(source_budget/source_scale).max(),limits['source_budget'])
    expected('all_source_ids',not np.array_equal(initial['ids'],np.arange(P)))
    Qscale=mothers*cfg['initial_ligand']
    for pi in range(P):
        for arm in cfg['arms']:
            prepared=fork(initial,pi,arm)
            for method in cfg['methods']:
                d=cache[(pi,arm,method)];c=d['capacities'];family=d['family'];n=len(c);z=d['state']
                key=f'{pi}-{arm}-{method}';scales=np.r_[np.tile(B,n),Qscale]
                expected(key+'/initial',not(np.array_equal(z[0],prepared['y']) and np.array_equal(d['initial_y'],prepared['y']) and np.array_equal(d['internal_state'][0],prepared['y'])))
                expected(key+'/structure',not(np.array_equal(c,prepared['capacities']) and np.array_equal(family,prepared['family'])))
                expected(key+'/capacity',abs(c.sum()-mothers),limits['partition'])
                x0=z[0,:4*n].reshape(n,4)
                expected(key+'/GNR_amount_partition',abs((c[:,None]*x0[:,:3]).sum(0)-initial['x'][pi,:,:3].sum(0)).max(),limits['partition'])
                amounts=np.stack([(c[family==i,None]*x0[family==i,:3]).sum(0) for i in range(mothers)])
                expected(key+'/GNR_amount_partition_each_mother',abs(amounts-initial['x'][pi,:,:3]).max(),limits['partition'])
                expected(key+'/E_activity_copy',abs(x0[:,3]-initial['x'][pi,family,3]).max(),limits['initial_equality'])
                expected(key+'/Q_budget_copy',abs(z[0,[4*n,-2,-1]]-[initial['Q'][pi],initial['production'][pi],initial['degradation'][pi]]).max(),limits['initial_equality'])
                expected(key+'/zero_new_marker_quadrature',abs(z[0,4*n+1:6*n+1]).max(),limits['initial_equality'])
                expected(key+'/signal',abs(d['signal']-z[:,4*n]/mothers).max(),limits['initial_equality'])
                expected(key+'/stored_rhs',abs(augmented_rates(cfg,z,c)-d['rhs']).max(),limits['independent_rhs'])
                for label,path in [('sampled',z),('accepted',d['internal_state'])]:
                    expected(key+'/nonnegative_'+label,max(0.,float((-path[:,:4*n+1]/scales).max())),limits['physical_negativity'])
                    expected(key+'/finite_'+label,not np.isfinite(path).all())
                    E=path[:,3:4*n:4]
                    expected(key+'/E_box_'+label,max(0.,float((E-1).max()),float((-E).max())),limits['erk_box'])
                    origin=initial['initial_total'][pi];prod,deg=path[:,-2],path[:,-1]
                    scale=np.maximum.reduce([np.full(len(path),origin),abs(prod),abs(deg)])
                    expected(key+'/budget_'+label,(abs(path[:,4*n]-origin-prod+deg)/scale).max(),limits['budget'])
                for ti,t in enumerate(cfg['readout_times']):
                    window=((z[round(t),4*n+1:6*n+1]-z[round(t-cfg['readout_window']),4*n+1:6*n+1])/cfg['readout_window']).reshape(n,2)
                    expected(key+'/window/'+str(ti),abs(window-d['window_GN'][ti]).max(),limits['initial_equality'])
                if arm=='copied':
                    undiv=cache[(pi,'undivided',method)];parent_x=undiv['state'][:,:4*mothers].reshape(len(z),mothers,4)
                    child_x=z[:,:4*n].reshape(len(z),n,4)
                    family_x=np.stack([np.sum(child_x[:,family==i]*c[family==i][None,:,None],axis=1)/c[family==i].sum() for i in range(mothers)],axis=1)
                    expected(key+'/copy_path',max(float(abs((child_x-parent_x[:,family])/B).max()),float(abs(z[:,4*n]-undiv['state'][:,4*mothers]).max()/Qscale)),limits['copy_path'])
                    expected(key+'/copy_family_path',abs((family_x-parent_x)/B).max(),limits['copy_path'])
                    expected(key+'/copy_windows',abs((d['window_GN']-undiv['window_GN'][:,family])/B[:2]).max(),limits['copy_windows'])
                    family_window=np.stack([np.sum(d['window_GN'][:,family==i]*c[family==i][None,:,None],axis=1)/c[family==i].sum() for i in range(mothers)],axis=1)
                    expected(key+'/copy_family_windows',abs((family_window-undiv['window_GN'])/B[:2]).max(),limits['copy_windows'])
                    budgetscale=max(initial['initial_total'][pi],float(abs(z[:,-2:]).max()),float(abs(undiv['state'][:,-2:]).max()))
                    expected(key+'/copy_budgets',abs(z[:,-2:]-undiv['state'][:,-2:]).max()/budgetscale,limits['copy_budget'])
                    expected(key+'/copy_source_rate',abs(calculated[(pi,arm,method)]['initial_source_rate_change']),limits['partition'])
    for pi in range(P):
        for arm in cfg['arms']:
            a,b=[cache[(pi,arm,method)] for method in cfg['methods']];n=len(a['capacities']);scales=np.r_[np.tile(B,n),Qscale]
            prefix=f'solvers/{pi}/{arm}'
            expected(prefix+'/physical_path',abs((a['state'][:,:4*n+1]-b['state'][:,:4*n+1])/scales).max(),limits['solver_path'])
            expected(prefix+'/windows',abs((a['window_GN']-b['window_GN'])/B[:2]).max(),limits['solver_windows'])
            budgetscale=max(initial['initial_total'][pi],float(abs(a['state'][:,-2:]).max()),float(abs(b['state'][:,-2:]).max()))
            expected(prefix+'/budget',abs(a['state'][:,-2:]-b['state'][:,-2:]).max()/budgetscale,limits['solver_budget'])
            oa,ob=[calculated[(pi,arm,method)] for method in cfg['methods']]
            expected(prefix+'/cell_codes',np.count_nonzero(oa['codes']!=ob['codes']),limits['solver_cell_code_disagreements'])
            disagreements=sum(np.count_nonzero(np.asarray(oa[name])!=np.asarray(ob[name])) for name in ['retained_cell','family_retained_counts','family_band_counts','retained_opposing'])
            expected(prefix+'/family_outcomes',disagreements,limits['solver_family_outcome_disagreements'])
    produced={c['name']:c for c in result['checks']}
    check('reported/numerical_names',set(produced)!=set(c['name'] for c in expected_numeric))
    for c in expected_numeric:
        other=produced[c['name']]
        check('reported/numerical/'+c['name'],max(abs(c['value']-other['value']),abs(c['limit']-other['limit']),
            float(c['passed']!=other['passed'])),1e-12)
    numerical.extend(expected_numeric)
    numeric_pass=all(c['passed'] for c in numerical)
    check('reported/numerical_pass',result['numerical_pass']!=numeric_pass)
    check('reported/complete',not result['complete'])
    check('reported/integrations',result['integrations']!=len(names))
    check('reported/population_ids',result['population_ids']!=list(range(P)))
    check('reported/no_new_histories',result['new_developmental_histories']!=0)
    return dict(version='profile-partition-independent-audit-v1',
        passed=all(c['passed'] for c in checks),numerical_pass=all(c['passed'] for c in numerical),
        qualified=all(c['passed'] for c in checks) and all(c['passed'] for c in numerical),
        checks=checks,numerical_checks=numerical,result_sha256=sha(root/'result.json'),
        elapsed_seconds=time.perf_counter()-started,
        limitations='Independent conservative mapping, scalar-pool rates, inherited budgets, continuous windows and profile-readout reconstruction. No additional integrations, developing geometry, autonomy or biological inheritance validation.')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('root');args=parser.parse_args()
    result=audit(args.root)
    (Path(args.root)/'independent_audit.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print(json.dumps(dict(passed=result['passed'],numerical_pass=result['numerical_pass'],qualified=result['qualified'],
        checks=len(result['checks']),failed=[c for c in result['checks']+result['numerical_checks'] if not c['passed']])))
    raise SystemExit(0 if result['passed'] else 1)
