"""Reciprocal intervention semantics and independent concentration reference."""
from copy import deepcopy
import numpy as np
import pytest

from embryo.regulatory_context import (all_pairs, reciprocal, concentration_equations,
    solve, donor_nearness, resolution, VARIANTS)
from embryo.regulatory_response import network, augmented_equations


def snapshot():
    v=np.array([1.,1.4,.8,1.8]);y=np.array([[9.,8.5,.1,.2],[.01,.02,3.,2.],[3.,4.,5.,6.]])
    return dict(addresses=['00','01','10','11'],ids=[0,1,2,3],time=24.,
        volumes=v.tolist(),conductance=(.01*(np.ones((4,4))-np.eye(4))).tolist(),
        secretion=(.1*v).tolist(),uptake=(.05*v).tolist(),
        config=dict(eta=.1,theta=.5,alpha=10.,K=.9,tau_g=.1,tau_f=.1,length_squared=.4),
        amounts=(y*np.array([v,v,.1*v])).tolist())


def settings():
    return dict(duration=.2,interval=.01,max_step=.025,limits=dict(budget=1e-8),
        tolerances=dict(original=(1e-10,1e-12),tighter=(1e-12,1e-14)))


def test_pairing_uses_every_cell_without_order_or_response_selection():
    s=snapshot();expected=all_pairs(s)
    assert expected==[dict(key='pair_00',N='00',G='10'),dict(key='pair_01',N='01',G='11')]
    p=deepcopy(s);order=[3,1,0,2]
    for name in ('ids','addresses','volumes','secretion','uptake'):p[name]=[s[name][i] for i in order]
    p['amounts']=np.asarray(s['amounts'])[:,order].tolist()
    p['conductance']=np.asarray(s['conductance'])[np.ix_(order,order)].tolist()
    assert all_pairs(p)==expected
    s['amounts'][0][0]=4.
    with pytest.raises(ValueError,match='resolved'):all_pairs(s)


def test_reciprocal_concentrations_exchange_but_ligand_context_is_unchanged():
    s=snapshot();before=deepcopy(s);pair=all_pairs(s)[0]
    a,info=reciprocal(s,pair,'exchange');v=np.asarray(s['volumes']);original=np.asarray(s['amounts'])
    np.testing.assert_allclose(a[:2,0]/v[0],original[:2,2]/v[2],rtol=1e-15)
    np.testing.assert_allclose(a[:2,2]/v[2],original[:2,0]/v[0],rtol=1e-15)
    np.testing.assert_array_equal(a[2],original[2]);np.testing.assert_array_equal(a[:,[1,3]],original[:,[1,3]])
    np.testing.assert_allclose(info['intracellular_amount_change'],a[:2].sum(1)-original[:2].sum(1))
    assert info['ligand_dose']==0 and s==before
    assert info['intracellular_amount_change']!=[0.,0.]


def test_native_and_sham_are_bitwise_identical():
    s=snapshot();a,_=reciprocal(s,None,'native');b,_=reciprocal(s,None,'sham')
    np.testing.assert_array_equal(a,b)
    a=solve(s,None,'native',settings(),'Radau_tighter');b=solve(s,None,'sham',settings(),'Radau_tighter')
    for name in ('times','concentrations','budgets','internal_times','internal_amount_states'):
        np.testing.assert_array_equal(a[name],b[name])


def test_independent_concentration_equations_and_jacobian():
    s=snapshot();m=network(s);crhs,cjac,scale=concentration_equations(s)
    arhs,ajac=augmented_equations(m);factor=np.r_[scale,np.ones(3)]
    a=np.r_[np.asarray(s['amounts']).ravel(),0.,0.,0.];y=a/factor
    np.testing.assert_allclose(crhs(0,y),arhs(0,a)/factor,rtol=1e-13,atol=1e-12)
    np.testing.assert_allclose(cjac(0,y),ajac(0,a)*factor[None,:]/factor[:,None],rtol=1e-13,atol=1e-12)
    h=1e-6;numeric=np.column_stack([(crhs(0,y+np.eye(len(y))[i]*h)-crhs(0,y-np.eye(len(y))[i]*h))/(2*h) for i in range(len(y))])
    np.testing.assert_allclose(cjac(0,y),numeric,rtol=2e-7,atol=2e-7)


def test_all_solver_variants_match_and_saved_internal_budgets_close():
    s=snapshot();pair=all_pairs(s)[0]
    results=[solve(s,pair,'exchange',settings(),v) for v in VARIANTS]
    for r in results:
        assert r['metadata']['budget_error']<1e-10
        assert r['metadata']['minimum_amount']>0
        assert r['internal_amount_states'].shape[0]==r['metadata']['accepted_steps']+1
        assert np.max(abs(np.log(r['concentrations']/results[0]['concentrations'])))<1e-5


def test_continuous_nearness_distinguishes_donor_and_recipient():
    t=np.linspace(0,2,21);native=np.ones((len(t),3,2));native[:,0,0]=8.;native[:,1,0]=.1
    native[:,0,1]=.1;native[:,1,1]=4.
    crossed=native.copy();crossed[:,:2,0]=native[:,:2,1]
    assert donor_nearness(crossed,native,0,1,t)['late_mean']>1.
    assert donor_nearness(native,native,0,1,t)['endpoint']< -1.
    assert resolution(1.,1.001,1e-6)['resolved']
    assert not resolution(.001,.001,1e-8)['resolved']
    assert not resolution(1.,-1.,0.)['resolved']
