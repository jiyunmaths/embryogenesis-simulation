import copy
import importlib.util
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from embryo.regulatory_response import (network, select_families, indices, intervention,
    augmented_equations, solve, response, resolved_effect, suppress_divisions)


def snapshot():
    v=np.array([1.,2.,1.2,1.8]); y=np.array([[9.,8.,.1,.2],[.01,.02,3.,2.],[3.,4.,5.,6.]])
    c=dict(eta=.1,theta=.5,alpha=10.,K=.9,tau_g=.1,tau_f=.1,length_squared=.4)
    return dict(volumes=v.tolist(),conductance=(.02*(np.ones((4,4))-np.eye(4))).tolist(),
                secretion=(.1*v).tolist(),uptake=(.05*v).tolist(),config=c,
                amounts=(y*np.array([v,v,.1*v])).tolist(),ids=[30,31,32,33],
                ancestry=[[10,-1],[11,-1],[12,-1],[13,-1]])


def settings():
    return dict(duration=.2,interval=.025,early_window=.1,pulse_fraction=.2,max_step=.025,
                tolerances=dict(original=(1e-9,1e-11),tighter=(1e-10,1e-12)),
                limits=dict(budget=1e-8),effect_floor=.01,numerical_factor=5.)


def test_state_transfer_preserves_recipient_context_and_matches_dose():
    s=snapshot();before=copy.deepcopy(s)
    native, a=intervention(s,0,2,'native',1,.2)
    crossed, b=intervention(s,0,2,'crossed',1,.2)
    assert s==before and a['ligand_dose']==b['ligand_dose']
    np.testing.assert_array_equal(native[2],crossed[2])
    np.testing.assert_array_equal(native[:,1:],crossed[:,1:])
    np.testing.assert_allclose(crossed[:2,0],np.asarray(s['amounts'])[:2,2]/1.2)
    assert b['intracellular_amount_change']!=[0.,0.]


def test_native_copy_is_exact_and_negative_pulse_stays_positive():
    s=snapshot()
    for pulse in (-1,0,1):
        a,info=intervention(s,1,3,'native',pulse,.2)
        b,_=intervention(s,1,3,'sham',pulse,.2)
        assert a.tobytes()==b.tobytes() and np.all(a>0)
        assert a[2].sum()-info['ligand_before']==pytest.approx(info['ligand_dose'])
    with pytest.raises(ValueError):intervention(s,0,2,'crossed',-1,1.1)


def test_selection_is_by_class_median_and_id_not_response_or_order():
    s=snapshot(); selected=select_families(s)
    assert selected['N_high']['mother']==10 and selected['G_high']['mother']==12
    order=[3,1,2,0];p=copy.deepcopy(s)
    for name in ('ids','ancestry','volumes','secretion','uptake'):p[name]=[s[name][i] for i in order]
    p['amounts']=np.asarray(s['amounts'])[:,order].tolist()
    p['conductance']=np.asarray(s['conductance'])[np.ix_(order,order)].tolist()
    assert select_families(p)==selected
    assert indices(s,selected,'N_high')==(0,2)


def test_augmented_jacobian_and_independent_amount_equations():
    s=snapshot();m=network(s);rhs,jac=augmented_equations(m);a=np.r_[np.asarray(s['amounts']).ravel(),0.,0.,0.]
    numeric=np.column_stack([(rhs(0,a+np.eye(len(a))[i]*1e-6)-rhs(0,a-np.eye(len(a))[i]*1e-6))/2e-6 for i in range(len(a))])
    np.testing.assert_allclose(jac(0,a),numeric,rtol=2e-7,atol=1e-7)
    path=Path(__file__).resolve().parents[1]/'archive/study-reviews/2026-10-29-amount-reference/recovery.py'
    spec=importlib.util.spec_from_file_location('independent_response_reference',path)
    ref=importlib.util.module_from_spec(spec);spec.loader.exec_module(ref)
    geo=SimpleNamespace(sample=lambda t:(np.asarray(s['volumes']),np.asarray(s['conductance'])))
    r,j=ref.equations(geo,np.asarray(s['secretion']),np.asarray(s['uptake']),s['config'])
    np.testing.assert_allclose(rhs(0,a),r(0,a),rtol=1e-14,atol=1e-13)
    np.testing.assert_allclose(jac(0,a),j(0,a),rtol=1e-14,atol=1e-13)


def test_pulsed_budget_and_solver_agreement():
    c=settings();s=snapshot()
    for pulse in (-1,1):
        a=solve(s,0,2,'crossed',pulse,c,'Radau','original')
        b=solve(s,0,2,'crossed',pulse,c,'BDF','tighter')
        assert np.max(abs(np.log(a['concentrations']/b['concentrations'])))<1e-5
        assert a['metadata']['budget_error']<1e-10


def test_response_subtracts_state_specific_relaxation():
    t=np.linspace(0,1,11);base=np.ones((11,3,2))*np.exp(t[:,None,None])
    assert response(base,base,0,t,1)['score']==0
    pulse=base.copy();pulse[:,0,0]*=np.exp(.2*t)
    assert response(pulse,base,0,t,1)['score']==pytest.approx(.1)


def test_effect_requires_size_sign_and_numerical_resolution():
    c=settings()
    assert resolved_effect(.1,.101,.0001,c)['resolved']
    for values in ((.001,.001,0),(.1,-.1,0),(.1,.12,.03)):
        assert not resolved_effect(*values,c)['resolved']


def test_no_division_only_changes_timer_and_rejects_active_cleavage():
    h=SimpleNamespace(due=np.arange(16,dtype=float),divisions={})
    sim=SimpleNamespace(host=h,ids=np.arange(16),sentinel=np.array([2.,3.]))
    before=suppress_divisions(sim)
    np.testing.assert_array_equal(before,np.arange(16));assert np.isinf(h.due).all()
    np.testing.assert_array_equal(sim.sentinel,[2.,3.])
    h.divisions={1:object()}
    with pytest.raises(ValueError):suppress_divisions(sim)
