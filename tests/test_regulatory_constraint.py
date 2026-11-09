"""Structural identities and saved-data guards; no scientific integrations."""
import importlib.util
from pathlib import Path
import json

import numpy as np
import pytest

PATH=Path(__file__).resolve().parents[1]/'benchmarks/regulatory_constraint.py'
spec=importlib.util.spec_from_file_location('regulatory_constraint',PATH)
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
LIMITS=json.loads((PATH.parent/'regulatory_constraint_config.json').read_text())['limits']


def test_heterogeneous_signal_equilibria_have_the_same_decreasing_ng_curve():
    N=np.geomspace(.01,9.99,32)
    G=m.stationary_curve(N)
    F=G*(1+N*N)
    d=m.transient_identity(N,G,F)
    assert np.ptp(F)>1
    assert np.max(abs(d['N_rhs']))<1e-12
    assert np.max(abs(d['G_rhs']))<1e-12
    assert np.max(abs(d['D']))<1e-12
    assert np.all(np.diff(G)<0)
    assert m.rho(N,G)==pytest.approx(-1)
    assert np.all(m.log_curve_derivative(N)<0)


def test_log_derivative_matches_finite_difference():
    N=np.geomspace(.02,9.8,40);step=1e-6*np.minimum(N,10-N)
    numerical=(np.log(m.stationary_curve(N+step))-np.log(m.stationary_curve(N-step)))/(2*step)
    np.testing.assert_allclose(numerical,m.log_curve_derivative(N),rtol=1e-7,atol=1e-8)


def test_arbitrary_transients_satisfy_both_signed_identity_terms():
    rng=np.random.default_rng(20261109)
    N,G,F=np.exp(rng.uniform(np.log(1e-8),np.log(1e3),(3,10000)))
    d=m.transient_identity(N,G,F)
    assert np.max(d['identity_defect'])<1e-12
    np.testing.assert_allclose(d['D'],d['term_N']+d['term_G'],rtol=1e-12,atol=1e-10)


def test_curve_compatibility_can_cancel_large_derivatives():
    N=np.array([1.]);G=m.stationary_curve(N);F=2*G*(1+N*N)
    d=m.transient_identity(N,G,F)
    assert abs(d['D'][0])<1e-14
    assert abs(d['N_rhs'][0])>.7 and abs(d['G_rhs'][0])>10
    assert abs(d['term_N'][0])>1 and abs(d['term_G'][0])>1
    assert abs(d['term_N'][0]+d['term_G'][0])<1e-13


@pytest.mark.parametrize('N',[0.,-1.,10.,11.,np.nan,np.inf])
def test_stationary_curve_has_a_finite_physical_domain(N):
    with pytest.raises(ValueError):m.stationary_curve(N)
    with pytest.raises(ValueError):m.log_curve_derivative(N)


@pytest.mark.parametrize('parameter',[0.,-1.,np.nan,np.inf])
def test_transient_identity_rejects_invalid_coefficients_and_concentrations(parameter):
    with pytest.raises(ValueError):m.transient_identity(parameter,1,1)
    with pytest.raises(ValueError):m.transient_identity(1,1,1,K=parameter)
    with pytest.raises(ValueError):m.transient_identity(1,1,1,tau_g=parameter)


def test_transient_identity_remains_defined_outside_the_stationary_n_interval():
    d=m.transient_identity([10.,12.],[1.,2.],[1.,3.])
    assert np.isfinite(d['D']).all()
    assert np.max(d['identity_defect'])<1e-12


def test_rank_qualification_retains_constant_and_numerically_tied_failures():
    N=np.arange(1.,9.);y=np.array([N,9-N,np.ones(8)])
    good=m.rank_metrics(np.array([y,y]),10.,LIMITS)
    assert good['qualified'] and good['raw_rho']==pytest.approx([-1,-1])
    y[1]=1
    assert not m.rank_metrics(np.array([y,y]),10.,LIMITS)['qualified']
    tiny=np.array([1+N*1e-9,2-N*1e-9,np.ones(8)])
    failed=m.rank_metrics(np.array([tiny,tiny]),10.,LIMITS)
    assert not failed['qualified'] and failed['tied_rho']==[None,None]
    assert m.rank_metrics(np.array([y[:,:4]]),10.,LIMITS)['qualified'] is False


def test_hash_verification_does_not_trust_inventory_booleans(tmp_path):
    p=tmp_path/'input.json';p.write_text('{}')
    pins=m.inventory_pins({'passed':True,'entry':{'path':str(p),'sha256':m.sha(p)}})
    m.verify(pins)
    p.write_text('{"changed":true}')
    with pytest.raises(ValueError,match='Changed pinned input'):m.verify(pins)


def test_existing_output_is_rejected_before_loading_inputs(tmp_path):
    with pytest.raises(FileExistsError):m.run(tmp_path/'absent',tmp_path/'absent',tmp_path)


def test_saved_amount_signal_and_budget_guards_use_arrays_not_metadata():
    n=6;v=np.linspace(.8,1.2,n);scale=np.array([v,v,.1*v])
    original=np.random.default_rng(123).uniform(.01,1.,(3,n))
    y=np.repeat((original/scale)[None],3,axis=0);a=y*scale
    assert not np.array_equal(a[0],original)
    snapshot=dict(volumes=v.tolist(),conductance=(np.ones((n,n))-np.eye(n)).tolist(),
        secretion=(.1*v).tolist(),uptake=(.05*v).tolist(),amounts=original.tolist(),
        config=dict(eta=.1,theta=.5,alpha=10.,K=.9,tau_g=.1,tau_f=.1,length_squared=.4))
    arrays=dict(concentrations=y,amounts=a,times=np.array([0.,1.,2.]),signals=y[:,2].copy(),
        budgets=np.zeros((3,3)),phase_indices=np.zeros(3),internal_concentrations=y.copy(),
        internal_signals=y[:,2].copy(),
        internal_amount_states=np.c_[np.repeat(original.reshape(1,-1),3,axis=0),np.zeros((3,3))])
    metadata=dict(case=dict(name='native',q_factor=1.,g_factor=1.,n_factor=1.,
        segments=[dict(duration=2.,signal_scale=1.,signal_offset=0.)]),mode='full',
        clipping_count=0,source_ligand_projection_max_abs=0.)
    config=dict(expected_cells=n,expected_samples=3,duration=2.,limits=LIMITS)
    assert m.validate_arrays(arrays,snapshot,metadata,config)<1e-14
    changed={k:v.copy() for k,v in arrays.items()}
    changed['internal_amount_states'][0,0]=np.nextafter(original[0,0],np.inf)
    with pytest.raises(AssertionError):m.validate_arrays(changed,snapshot,metadata,config)
    changed={k:v.copy() for k,v in arrays.items()}
    changed['concentrations'][0,0,0]=np.nextafter(y[0,0,0],np.inf)
    with pytest.raises(AssertionError):m.validate_arrays(changed,snapshot,metadata,config)
    changed={k:v.copy() for k,v in arrays.items()}
    changed['amounts'][0,0,0]=np.nextafter(a[0,0,0],np.inf)
    with pytest.raises(AssertionError):m.validate_arrays(changed,snapshot,metadata,config)
    changed={k:v.copy() for k,v in arrays.items()};changed['signals'][1,0]*=2
    with pytest.raises(AssertionError):m.validate_arrays(changed,snapshot,metadata,config)
    changed={k:v.copy() for k,v in arrays.items()};changed['budgets'][1,0]=1.
    with pytest.raises(ValueError,match='ligand budget'):m.validate_arrays(changed,snapshot,metadata,config)
    changed={k:v.copy() for k,v in arrays.items()};changed['internal_amount_states'][1,0]=0.
    with pytest.raises(ValueError,match='Nonpositive'):m.validate_arrays(changed,snapshot,metadata,config)


def test_signed_terms_use_the_actual_current_concentration_rhs():
    n=8;v=np.linspace(.8,1.2,n)
    s=dict(volumes=v.tolist(),conductance=(np.ones((n,n))-np.eye(n)).tolist(),
        secretion=(.1*v).tolist(),uptake=(.05*v).tolist(),
        config=dict(eta=.1,theta=.5,alpha=10.,K=.9,tau_g=.1,tau_f=.1,length_squared=.4))
    N=np.geomspace(.02,9.8,n);G=np.geomspace(.01,3,n);F=np.linspace(.1,2,n)
    y=np.array([N,G,F]);rhs=m.concentration_equations(s)[0]
    actual=rhs(0,np.r_[y.ravel(),np.zeros(3)])[:3*n].reshape(3,n)
    identity=m.transient_identity(N,G,F)
    np.testing.assert_allclose(identity['N_rhs'],actual[0],rtol=1e-14,atol=0)
    np.testing.assert_allclose(identity['G_rhs'],actual[1],rtol=1e-14,atol=0)
