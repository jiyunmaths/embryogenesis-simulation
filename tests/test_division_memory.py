"""Manufactured qualification of piecewise sparse division-memory equations."""
import copy
import json
from pathlib import Path

import numpy as np
import pytest
from numpy.testing import assert_allclose

from embryo.division_memory import (Equations, event_map, extract_initial,
    initial_state, invariant_bounds, metadata, readouts, solve_case, validate)
from benchmarks.stage_response.division_memory import CaseStore, plan, summarize

ROOT=Path(__file__).parents[1]
CFG=json.loads((ROOT/'docs/division_memory_protocol.json').read_text())


def manufactured(cells=6):
    cfg=copy.deepcopy(CFG)
    cfg.update(populations=1,cells=cells,duration=.2,division_time=.05,
        segments=[0.,.05,.1,.11,.2],readout_times=[.1,.11,.15,.2],
        readout_window=.01,sample_interval=.001,maximum_integrations=32,maximum_segments=128)
    cfg['pulse'].update(start=.1,end=.11)
    V=np.tile([.45,.55],cells//2);cfg['capacities']=V.tolist()
    x=np.broadcast_to(np.array([.9,1.5,2.5,.2]),(2,1,cells,4)).copy()
    x[:,:,0]=[1.9,.02,3.,.6];x[:,:,3]=[.02,1.7,1.,.05]
    x[1,...,0]*=1.0001
    F=np.broadcast_to(np.linspace(.04,.08,cells),(2,1,cells)).copy()
    initial=dict(x=x,F=F,production=np.zeros((2,1)),degradation=np.zeros((2,1)),
        initial_total=np.array([V@F[0,0]]),capacities=V,targets=np.array([[0],[3]]),
        source_dt=np.array([.000625,.00125]),source_codes=np.broadcast_to([1,2,2,0]+[2]*(cells-4),(2,1,cells)).copy(),
        donor_GN=x[...,:2].copy(),ids=np.array([0]))
    for key,shape in [('state',(4,)),('secondary_state',(4,)),('rhs',(4,)),
                      ('jacobian',(4,4)),('eigenvalues',(4,2))]:
        initial['reference_root_'+key]=np.zeros((2,1,2)+shape)
    initial['reference_root_qualified']=np.zeros((2,1,2),bool)
    return cfg,initial


def test_full_sparse_jacobian_both_laws_and_pulse_schedule():
    cfg,initial=manufactured();before=metadata(cfg,initial,0,'divided')
    for after in [False,True]:
        meta=metadata(cfg,initial,0,'divided',after)
        y=initial_state(cfg,initial,0,0)
        if after:y=event_map(cfg,y,before,meta,'divided')
        for context in cfg['contexts']:
            eq=Equations(cfg,context,meta)
            for clock in [.025,.105]:
                for arm in cfg['interventions']:
                    J=eq.jacobian(clock,y,arm)
                    assert J.format=='csc' and J.nnz<12*eq.size
                    eye=np.eye(len(y))*1e-6
                    fd=np.column_stack([(eq.rhs(clock,y+row,arm)-eq.rhs(clock,y-row,arm))/2e-6 for row in eye])
                    assert_allclose(J.toarray(),fd,atol=2e-8,rtol=3e-7)
            eq.jacobian=lambda *args:(_ for _ in ()).throw(RuntimeError('Jacobian in RHS'))
            assert np.isfinite(eq.rhs(.105,y,'pulse')).all()


def test_event_conserves_every_mother_and_resets_analysis_epoch_only():
    cfg,initial=manufactured();a=metadata(cfg,initial,0,'divided');b=metadata(cfg,initial,0,'divided',True)
    y=initial_state(cfg,initial,0,0);y[7*cfg['cells']:-2]=np.arange(16)+1;y[-2:]=[.123,.05]
    z=event_map(cfg,y,a,b,'divided');n=cfg['cells'];x=y[:4*n].reshape(n,4);xx=z[:8*n].reshape(2*n,4)
    assert_allclose((b['capacities'][:,None]*xx[:,:3]).reshape(n,2,3).sum(1),a['capacities'][:,None]*x[:,:3],rtol=1e-15,atol=2e-16)
    assert_allclose((b['capacities']*z[8*n:10*n]).reshape(n,2).sum(1),a['capacities']*y[4*n:5*n],atol=1e-17)
    assert np.array_equal(xx[:,3],np.repeat(x[:,3],2))
    assert np.array_equal(z[-2:],y[-2:]) and not z[14*n:-2].any()
    assert np.array_equal(b['target_families'],[0,0,3,3])
    zz=event_map(cfg,y,a,a,'undivided')
    assert np.array_equal(zz[:7*n],y[:7*n]) and np.array_equal(zz[-2:],y[-2:])
    assert not zz[7*n:-2].any()


def test_physical_upper_envelope_allows_unclipped_conservative_partition():
    cfg,initial=manufactured();initial['x'][:,:,0,0]=2.2
    a=metadata(cfg,initial,0,'divided');b=metadata(cfg,initial,0,'divided',True)
    y=event_map(cfg,initial_state(cfg,initial,0,0),a,b,'divided');eq=Equations(cfg,'local',b)
    upper=invariant_bounds(eq,y)
    assert y[0]>eq.B[0] and upper[0]==y[0]
    assert (y[:5*eq.n]<=upper).all()
    for k in range(eq.n):
        test=y.copy();test[4*k:4*k+4]=upper[4*k:4*k+4]
        assert (eq.rhs(75.,test,'sham')[4*k:4*k+3]<=1e-14).all()


def test_common_reception_does_not_clamp_physical_ligand_or_neighbor_reception():
    cfg,initial=manufactured();meta=metadata(cfg,initial,0,'undivided');y=initial_state(cfg,initial,0,0)
    common=Equations(cfg,'common',meta);local=Equations(cfg,'local',meta)
    S,gain=common.reception(y,.105,'pulse')
    assert S[0]==cfg['common_signal']*.95 and S[3]==cfg['common_signal']*1.05
    assert (gain[[1,2,4,5]]==1).all()
    for t in [.099,.11]:assert (common.reception(y,t,'pulse')[0]==cfg['common_signal']).all()
    a,b=common.rhs(.105,y,'pulse'),local.rhs(.105,y,'pulse');n=common.n
    assert np.array_equal(a[4*n:5*n],b[4*n:5*n])
    assert_allclose(common.V@a[4*n:5*n],a[-2]-a[-1],atol=1e-17)
    z=y.copy();z[4*n:5*n]*=2
    assert np.array_equal(common.rhs(.105,z,'pulse')[:4*n],a[:4*n])
    assert not np.array_equal(local.rhs(.105,z,'pulse')[:4*n],b[:4*n])


def test_source_extraction_keeps_both_clocks_original_targets_and_budgets():
    cfg,initial=manufactured();cert={key.removeprefix('reference_'):value for key,value in initial.items() if key.startswith('reference_')}
    extracted=extract_initial(cfg,initial,cert)
    for key in initial:assert np.array_equal(extracted[key],initial[key])
    assert not np.array_equal(extracted['x'][0],extracted['x'][1])
    bad=copy.deepcopy(cfg);bad['segments'][1]=.051
    with pytest.raises(ValueError):validate(bad)


def test_piecewise_short_matrix_passes_numerics_and_bounded_store(tmp_path):
    cfg,initial=manufactured();cache={};(tmp_path/'cases').mkdir()
    assert len(plan(cfg))==32
    for task in plan(cfg):
        key=tuple(task[k] for k in ['source_clock','pi','context','count','arm','solver'])
        case,_=solve_case(cfg,initial,*key);cache[key]=case
        np.savez_compressed(tmp_path/'cases'/(task['key']+'.npz'),**case)
    result=summarize(cfg,initial,cache)
    assert result['numerical_pass'],[row for row in result['numerical_checks'] if not row['passed']]
    assert result['trajectory_count']==32 and result['solver_segments']==128
    assert len(result['rows'])==16 and len(result['robust_rows'])==8
    store=CaseStore(tmp_path)
    assert 'post_internal_state' not in store.readout_case((0,0,'common','divided','pulse','BDF'))
    assert readouts(cfg,initial,store)==result['readouts']
    assert not np.asarray(result['readouts']['common_memory_with_response']).any()
    case=cache[(0,0,'common','divided','pulse','BDF')]
    assert np.array_equal(case['boundary_before'],case['boundary_after'])
    assert case['prefix_state'].shape[1]!=case['post_state'].shape[1]
    assert not np.asarray(result['readouts']['band_retention'])[:,:,:,0,:,:,:,1].any()


def positive_manufactured_cache(cfg,initial):
    """Hand-built observations only; no claim these arrays solve an ODE."""
    B=Equations(cfg,'common',metadata(cfg,initial,0,'undivided')).B
    profiles=np.array([[.9,.01,.5,.4],[.01,.9,.2,.05]])*B
    cache={}
    for task in plan(cfg):
        ci,pi,context,count,arm,solver=[task[k] for k in ['source_clock','pi','context','count','arm','solver']]
        meta=metadata(cfg,initial,pi,count,True);n=len(meta['capacities']);idx=meta['target_indices'];fi=meta['target_profiles'];m=len(idx)
        times=np.arange(round((cfg['duration']-cfg['division_time'])/cfg['sample_interval'])+1)*cfg['sample_interval']+cfg['division_time']
        state=np.zeros((len(times),7*n+8*m+2));state[:,:4*n]=np.tile(cfg['initial_ligand']*np.ones(4),n)
        state[:,:4*n].reshape(len(times),n,4)[:,idx]=profiles[fi]
        state[:,4*n:5*n]=cfg['common_signal']
        origin=meta['capacities'][idx,None]*profiles[fi]
        state[:,7*n:7*n+4*m]=20*origin.ravel()
        windows=np.broadcast_to(state[-1,:4*n].reshape(n,4)[:,:2],(4,n,2)).copy()
        if arm=='pulse':windows[1,idx[fi==0],0]-=.02*B[0];windows[1,idx[fi==1],0]+=.03*B[0]
        case=dict(post_capacities=meta['capacities'],post_target_indices=idx,post_target_profiles=fi,
            post_origin_amount=origin,post_state=state,post_signal=np.full((len(times),n),cfg['common_signal']),
            window_GN=windows,root_distance=np.zeros((4,m)),root_qualified=np.ones(m,bool))
        cache[(ci,pi,context,count,arm,solver)]=case
    return cache


def test_one_daughter_full_state_failure_is_not_hidden_by_family_mean():
    cfg,initial=manufactured();cache=positive_manufactured_cache(cfg,initial)
    out=readouts(cfg,initial,cache)
    assert np.asarray(out['memory_with_response']).all()
    assert np.asarray(out['common_memory_with_response']).all()
    # Change only one daughter's R at a late instantaneous readout.  Its G/N
    # band and family G/N means stay identical, while full-state recovery fails.
    case=cache[(1,0,'common','divided','pulse','Radau')]
    target=case['post_target_indices'][1];row=round((.15-.05)/.001)
    case['post_state'][row,4*target+2]+=.2
    out=readouts(cfg,initial,cache)
    assert np.asarray(out['family_retention'])[1,1,0,1,1,0].all()
    assert not out['daughter_recovery'][1][1][0][1][1][0][0][1]
    assert not out['family_recovery'][1][1][0][1][1][0][0]
    assert not out['robust']['common_memory_with_response'][1][1][0]


def test_strong_common_requires_sham_certificate_not_only_pulse_root():
    cfg,initial=manufactured();cache=positive_manufactured_cache(cfg,initial)
    case=cache[(0,0,'common','divided','sham','BDF')]
    case['root_qualified'][0]=False
    out=readouts(cfg,initial,cache)
    assert out['memory_with_response'][0][0][0][1][0]
    assert not out['common_memory_with_response'][0][0][1][0]


def test_strong_memory_requires_both_sham_and_pulse_division_inheritance():
    cfg,initial=manufactured();cache=positive_manufactured_cache(cfg,initial)
    case=cache[(0,0,'local','divided','sham','BDF')]
    # Band and instantaneous recovery remain good; only sham daughter GN
    # windows fail the mother-distance criterion.  A positive pulse cannot
    # replace the missing sham inheritance component.
    case['window_GN'][:,case['post_target_indices'][0],0]+=.08*2.202
    out=readouts(cfg,initial,cache)
    assert out['paired_inheritance'][0][0][1][1][1][0]
    assert out['paired_recovery'][0][0][1][1][1][0]
    assert not out['paired_inheritance'][0][0][1][1][0][0]
    assert not out['memory_with_response'][0][0][1][1][0]
