import numpy as np
import pytest
import torch
from types import SimpleNamespace
from embryo.regulatory_feedback_gpu import response_coefficients,ramp_at,RegulatoryFeedbackGpu


def test_uniform_reference_and_continuous_coefficient_bounds():
    N=torch.tensor([1e-9,2.,1e9],dtype=torch.float64)
    tension,adhesion,r=response_coefficients(N,2.,1.,4.,.25,.35)
    np.testing.assert_allclose(r.numpy(),np.tanh(np.log(N.numpy()/2.)),rtol=1e-14)
    assert tension[1]==1 and torch.all(tension>=.75) and torch.all(tension<=1.25)
    assert torch.equal(adhesion,adhesion.T) and not bool(adhesion.diagonal().any())
    assert adhesion[0,2]<4 and adhesion[0,1]==4
    assert bool((adhesion[~torch.eye(3,dtype=bool)]>=2.6).all())


def test_zero_coupling_and_ramp_preserve_passive_coefficients():
    N=torch.tensor([.1,10.],dtype=torch.float64)
    for cg,ca,ramp in [(0.,0.,1.),(.25,.35,0.)]:
        t,a,_=response_coefficients(N,2.,1.,4.,cg,ca,ramp)
        assert torch.equal(t,torch.ones_like(t))
        assert torch.equal(a,torch.tensor([[0.,4.],[4.,0.]],dtype=torch.float64))
    assert ramp_at(258.,258.,.3)==0 and ramp_at(259.,258.,.3)==1
    assert ramp_at(258.15,258.,.3)==pytest.approx(.5)


def test_invalid_drivers_and_unbounded_coefficients_are_rejected():
    for N in [torch.tensor([-1.,1.],dtype=torch.float64),torch.tensor([float('nan')],dtype=torch.float64)]:
        with pytest.raises(ValueError): response_coefficients(N,2.,1.,4.,.25,.35)
    with pytest.raises(ValueError): response_coefficients(torch.ones(2,dtype=torch.float64),2.,1.,4.,1.,.35)


def test_feedback_cannot_silently_choose_between_batched_preparations():
    fake=SimpleNamespace(regulatory=SimpleNamespace(amounts={2:torch.ones(2,3,16)}))
    spec=dict(cg=.25,ca=.35,chi=0.,n_star=2.,origin=258.,ramp_duration=.3)
    with pytest.raises(ValueError,match='exactly one'):
        RegulatoryFeedbackGpu.attach_feedback(fake,spec)


def audit_module():
    import importlib.util
    from pathlib import Path
    path=Path(__file__).resolve().parents[1]/'archive/study-reviews/2026-10-29-regulatory-mechanics/audit.py'
    spec=importlib.util.spec_from_file_location('regulatory_mechanics_test',path)
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
    return module


def test_simultaneous_event_reference_epoch_preserves_amounts_and_budgets():
    audit=audit_module()
    # No time for reactions between two abscissions at the same instant.
    geo=SimpleNamespace(t=np.array([2.]),v=np.array([[.1,.2]]))
    state=np.array([.2,.4,.3,.6,.01,.02,1.,.6,.3])
    states,internal,counts=audit.integrate_epoch(geo,state,None,None,None,'Radau',1e-9,1e-11)
    np.testing.assert_array_equal(states[0],state)
    np.testing.assert_array_equal(internal[0],state)
    assert not counts.any() and not np.shares_memory(states,state)


def test_native_comparison_includes_internal_geometry_knots(tmp_path):
    audit=audit_module()
    a=dict(times_0=np.array([0.,.1,.2]),ids_0=np.array([1]),
           amount_states_0=np.array([[1.,2.,3.,0.,0.,0.]]*3))
    b={k:v.copy() for k,v in a.items()};b['amount_states_0'][1,0]*=1.1
    np.savez(tmp_path/'a.npz',**a);np.savez(tmp_path/'b.npz',**b)
    assert audit.native_error(tmp_path/'a.npz',tmp_path/'b.npz')==pytest.approx(np.log(1.1))
