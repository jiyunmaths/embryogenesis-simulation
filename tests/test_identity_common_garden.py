"""Manufactured-only qualification of common-garden rates and lineage maps."""
from copy import deepcopy

import numpy as np
import pytest
from scipy.sparse import issparse

from embryo.identity_common_garden import (Equations, divide, initialize,
    invariant_bounds, physical_scales, signal, solve_case, validate)


@pytest.fixture
def cfg():
    p=dict(vsg1=1.202,vsg2=1.,vsn1=.856,vsn2=1.,vsfr1=2.8,vsfr2=2.8,
        va=20.,vin=3.3,kdg=1.,kdn=1.,kdfr=1.,Kag1=.28,Kag2=.55,Kan=.55,
        Kin2=2.,Kig=2.,Kin1=.28,Kafr=.5,Kifr=.5,Ka=.7,Ki=.7,Kd=2.,
        r=3.,s=4.,q=4.,u=3.,v=4.,w=4.)
    S0=.05854575468468396
    return dict(parameters=p,ligand_parameters=dict(vsf=.6,Kaf=5.,z=4.,kdf=.0825,basal=0.),
        common_signal=S0,cells=2,contexts=['common','low','high'],counts=['undivided','divided'],
        garden_signals=dict(common=S0,low=.056,high=.1),division_times=[.1,.3],
        input_restore=.2,duration=.4,segments=[0.,.1,.2,.3,.4],
        division_fractions=[.45,.55],amount_fractions=[.5,.5],
        sample_interval=.01,readout_times=[.04,.2,.35,.4],readout_window=.02,
        solvers={name:dict(method=name,rtol=1e-11,atol=1e-13) for name in ['BDF','Radau']})


@pytest.fixture
def source():
    x=np.array([[.73,1.11,2.1,.21],[1.4,.41,3.2,.35]])
    return dict(x=np.stack([x[None],(x*np.array([1.01,.99,1.,1.]))[None]]),
                F=np.full((2,1,1),.071),capacities=np.ones(2))


def test_initial_transfer_preserves_all_states_without_wash_or_clipping(cfg):
    x=np.array([[2.3,.2,5.9,.6],[.1,1.9,1.2,.1]])
    y,meta=initialize(x,.071)
    assert y.shape==(30,)
    assert np.array_equal(y[:8].reshape(2,4),x)
    assert np.array_equal(y[8:10],np.full(2,.071))
    assert np.array_equal(y[10:],np.zeros(20))
    assert np.array_equal(meta['GNR_origin'],x[:,:3])
    assert np.array_equal(meta['F_origin'],np.full(2,.071))
    eq=Equations(cfg,meta)
    upper=invariant_bounds(eq,y)
    assert (upper[:8].reshape(2,4)[:,:3]>=x[:,:3]).all()
    with pytest.raises(ValueError,match='clipping'):
        initialize(np.array([[-.1,.2,1.,.2]]),.1)


def test_two_divisions_conserve_parent_amounts_counters_and_ancestry(cfg):
    x=np.array([[2.202,.3,5.6,.4],[.2,1.856,1.3,.1]])
    y,meta=initialize(x,np.array([.071,.083]))
    y[10:]=np.linspace(.01,.2,20)
    original=y.copy();original_meta=deepcopy(meta)
    for generation in [1,2]:
        n=len(meta['capacities']);before=y.copy();old=deepcopy(meta)
        y,meta=divide(cfg,y,meta);V=meta['capacities']
        assert np.array_equal(y[:8*n].reshape(2*n,4)[:,3],
                              np.repeat(before[:4*n].reshape(n,4)[:,3],2))
        assert np.array_equal(y[8*n:10*n],np.repeat(before[4*n:5*n],2))
        assert np.array_equal(y[10*n:14*n].reshape(2*n,2),
                              np.repeat(before[5*n:7*n].reshape(n,2),2,axis=0))
        np.testing.assert_allclose((V[:,None]*y[:8*n].reshape(2*n,4)[:,:3]).reshape(n,2,3).sum(1),
                                   old['capacities'][:,None]*before[:4*n].reshape(n,4)[:,:3],rtol=0,atol=2e-15)
        for start,end in [(7,10),(10,13)]:
            np.testing.assert_array_equal(y[2*start*n:2*end*n].reshape(2*n,3),
                .5*np.repeat(before[start*n:end*n].reshape(n,3),2,axis=0))
        for start,end in [(13,14),(14,15)]:
            np.testing.assert_allclose(y[2*start*n:2*end*n],
                np.repeat(before[start*n:end*n],2)*np.tile([.45,.55],n),rtol=0,atol=0)
        np.testing.assert_array_equal(meta['GNR_origin'],.5*np.repeat(old['GNR_origin'],2,axis=0))
        assert np.array_equal(meta['generation'],np.full(2*n,generation))
    assert meta['path'].tolist()==['00','01','10','11']*2
    assert meta['ancestor'].tolist()==[0]*4+[1]*4
    np.testing.assert_allclose(meta['capacities'].reshape(2,4).sum(1),original_meta['capacities'],rtol=0,atol=1e-15)
    np.testing.assert_array_equal(meta['GNR_origin'],np.repeat(original_meta['GNR_origin']*.25,4,axis=0))
    assert y[:32].reshape(8,4)[0,0]>2.202  # No production-bound clipping at a birth.
    assert np.array_equal(original[:8].reshape(2,4),x)


def test_sparse_analytic_jacobian_matches_manufactured_finite_differences(cfg):
    y,meta=initialize(np.array([[.7,1.1,2.1,.21],[1.4,.4,3.2,.35]]),[.071,.083],[.45,.55])
    eq=Equations(cfg,meta);S=.063
    J=eq.jacobian(0.,y,S)
    assert issparse(J)
    finite=np.column_stack([(eq.rhs(0.,y+np.eye(len(y))[i]*1e-7,S)-
                            eq.rhs(0.,y-np.eye(len(y))[i]*1e-7,S))/(2e-7)
                           for i in range(len(y))])
    np.testing.assert_allclose(J.toarray(),finite,rtol=2e-7,atol=2e-8)
    assert not J[:8,8:10].count_nonzero()  # Shadow ligand cannot encode receptor input.
    assert not J[:,10:].count_nonzero()   # Counters never drive physics.


def test_derivative_budgets_and_same_input_are_independent_of_lineage(cfg):
    y,meta=initialize(np.array([[.7,1.1,2.1,.21],[1.4,.4,3.2,.35]]),[.071,.083],[.45,.55])
    eq=Equations(cfg,meta);dy=eq.rhs(0.,y,.056);n=eq.n
    np.testing.assert_allclose(meta['capacities'][:,None]*dy[:4*n].reshape(n,4)[:,:3]
        -dy[7*n:10*n].reshape(n,3)+dy[10*n:13*n].reshape(n,3),0,atol=1e-15)
    np.testing.assert_allclose(meta['capacities']*dy[4*n:5*n]-dy[13*n:14*n]+dy[14*n:15*n],0,atol=1e-15)
    permuted=deepcopy(meta);permuted['ancestor']=permuted['ancestor'][::-1];permuted['path'][:]='11'
    assert np.array_equal(eq.rhs(0.,y,.056),Equations(cfg,permuted).rhs(0.,y,.056))
    yy=y.copy();yy[4*n:5*n]*=7
    assert np.array_equal(eq.rhs(0.,y,.056)[:4*n],eq.rhs(0.,yy,.056)[:4*n])
    assert not np.array_equal(eq.rhs(0.,y,.056)[4*n:5*n],eq.rhs(0.,yy,.056)[4*n:5*n])


def test_vector_rates_keep_unchanged_published_four_variable_kinetics(cfg):
    x=np.array([[.7,1.1,2.1,.21],[1.4,.4,3.2,.35]])
    y,meta=initialize(x,[.071,.083]);eq=Equations(cfg,meta)
    for S in cfg['garden_signals'].values():
        expected=np.stack([eq.cell.rhs(cell,signal=S) for cell in x])
        actual=eq.rhs(0.,y,S)[:4*eq.n].reshape(eq.n,4)
        np.testing.assert_allclose(actual,expected,rtol=0,atol=1e-15)


def test_input_restore_is_explicit_and_configuration_rejects_crossed_windows(cfg):
    validate(cfg)
    assert signal(cfg,'low',.199)==.056
    assert signal(cfg,'low',.2)==cfg['common_signal']
    bad=deepcopy(cfg);bad['readout_times'][1]=.11
    with pytest.raises(ValueError,match='cross'):
        validate(bad)
    bad=deepcopy(cfg);bad['amount_fractions']=[.45,.55]
    with pytest.raises(ValueError,match='equal-amount'):
        validate(bad)


def test_manufactured_solver_paths_births_windows_and_never_reset_budgets(cfg,source,tmp_path):
    cases={}
    for count in cfg['counts']:
        for solver in cfg['solvers']:
            case,diagnostic=solve_case(cfg,source,0,0,'low',count,solver)
            cases[count,solver]=case
            assert len(diagnostic['segments'])==4
            assert all(row['success'] and row['reached_end'] for row in diagnostic['segments'])
            for phase in range(4):
                prefix=f'phase{phase}_';y=case[prefix+'state'];V=case[prefix+'capacities'];n=len(V)
                origin=case[prefix+'GNR_origin'];F0=case[prefix+'F_origin']
                for values in [y,case[prefix+'internal_state']]:
                    P=values[:,7*n:10*n].reshape(-1,n,3);D=values[:,10*n:13*n].reshape(-1,n,3)
                    amount=values[:,:4*n].reshape(-1,n,4)[...,:3]*V[None,:,None]
                    denominator=np.maximum(np.maximum(abs(P),abs(D)),origin[None])
                    assert (abs(amount-origin[None]-P+D)/denominator).max()<1e-9
                    FP,FD=values[:,13*n:14*n],values[:,14*n:15*n]
                    denominator=np.maximum(np.maximum(abs(FP),abs(FD)),F0[None])
                    assert (abs(values[:,4*n:5*n]*V[None]-F0[None]-FP+FD)/denominator).max()<1e-9
                assert np.all(y[:,:5*n]>=0)
                eq=Equations(cfg,{key:case[prefix+key] for key in
                    ['capacities','ancestor','path','parent_index','generation','GNR_origin','F_origin']})
                assert np.max(y[:,:5*n]/case[prefix+'physical_upper'])<1+1e-9
                assert physical_scales(eq).shape==(5*n,)
            for wi,time in enumerate(cfg['readout_times']):
                phase=int(case[f'w{wi}_phase_index']);prefix=f'phase{phase}_';n=len(case[prefix+'capacities'])
                times=case[prefix+'times'];hi=round((time-times[0])/cfg['sample_interval'])
                lo=round((time-cfg['readout_window']-times[0])/cfg['sample_interval'])
                GN=((case[prefix+'state'][hi,5*n:7*n]-case[prefix+'state'][lo,5*n:7*n])/
                    cfg['readout_window']).reshape(n,2)
                assert np.array_equal(GN,case[f'w{wi}_GN'])
            assert np.array_equal(case['boundary1_state_before'],case['boundary1_state_after'])
            assert np.array_equal(case['w1_signal'],np.full(len(case['w1_signal']),.056))
            assert np.array_equal(case['phase2_signal'],np.full(case['phase2_signal'].shape,cfg['common_signal']))
            assert (case['phase1_state'][0,7*len(case['phase1_capacities']):10*len(case['phase1_capacities'])]>0).all()
            path=tmp_path/f'{count}-{solver}.npz';np.savez_compressed(path,**case)
            with np.load(path,allow_pickle=False) as z:
                assert np.array_equal(z['phase3_path'],case['phase3_path'])
    for count in cfg['counts']:
        for phase in range(4):
            a,b=(cases[count,s][f'phase{phase}_state'] for s in ['BDF','Radau'])
            n=len(cases[count,'BDF'][f'phase{phase}_capacities'])
            eq=Equations(cfg,dict(capacities=cases[count,'BDF'][f'phase{phase}_capacities']))
            assert np.max(abs(a[:,:5*n]-b[:,:5*n])/physical_scales(eq))<1e-8
    for solver in cfg['solvers']:
        assert np.array_equal(cases['undivided',solver]['phase0_state'],cases['divided',solver]['phase0_state'])
        assert np.array_equal(cases['undivided',solver]['phase0_internal_state'],cases['divided',solver]['phase0_internal_state'])
    assert [len(cases['divided','Radau'][f'w{i}_ancestor']) for i in range(4)]==[2,4,8,8]
