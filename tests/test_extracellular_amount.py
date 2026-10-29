import numpy as np
import pytest
from scipy.integrate import solve_ivp
from scipy.linalg import expm
from scipy.optimize._numdiff import approx_derivative
from embryo.extracellular import VacantExtracellularNetwork
from embryo.extracellular_amount import (
    AmountRegulatoryNetwork, transfer_amount, remap_extracellular,
    divide_cell, remove_cell, advance_amount_step,
)


def model():
    return AmountRegulatoryNetwork([1.,1.4],[.2,.35,.25],
        [[0,1,.3],[1,0,.6],[.3,.6,0]],np.array([0,2]),[.2,.25],[.1,.125],.5,.2,
        tau_g=.3,tau_f=.4)


def test_amount_coordinates_match_frozen_vector_field_and_similarity_jacobian():
    m=model();old=VacantExtracellularNetwork(m.conductance,m.capacities,m.length_squared,m.sites,
        bulk_decay=m.bulk_decay,cell_uptake=m.uptake,**m.parameters)
    y=np.array([2.,7.,.8,.1,3.,8.,2.]);a=m.amounts(y)
    np.testing.assert_allclose(m.rhs(a)/m.scale,old.rhs(y),atol=1e-12)
    np.testing.assert_allclose(m.jacobian(a)/m.scale[:,None]*m.scale[None,:],old.jacobian(y),atol=1e-12)
    np.testing.assert_allclose(m.jacobian(a),approx_derivative(m.rhs,a),rtol=3e-7,atol=3e-8)


def test_volume_change_dilutes_concentration_without_creating_amount_or_uptake():
    m=model();a=m.amounts([2.,7.,.8,.1,3.,8.,2.])
    expanded=m.with_geometry(capacities=2*m.capacities,volumes=1.5*m.volumes)
    np.testing.assert_allclose(expanded.concentrations(a)[:4],m.concentrations(a)[:4]/1.5)
    np.testing.assert_allclose(expanded.concentrations(a)[4:],m.concentrations(a)[4:]/2)
    np.testing.assert_array_equal(expanded.secretion,m.secretion)
    np.testing.assert_array_equal(expanded.uptake,m.uptake)
    assert np.sum(expanded.capacities*expanded.concentrations(a)[4:])==np.sum(a[4:])


def test_signal_exchange_and_losses_against_independent_matrix_exponential():
    m=model();N=np.array([2.,7.]);Q=np.array([.6,2.8,.5]);E=m.capacities
    K=np.diag(m.conductance.sum(1))-m.conductance;uptake=np.zeros(3);uptake[m.sites]=m.uptake
    A=-(np.diag(E*m.bulk_decay+uptake)+m.length_squared*K)/E[None,:]/m.parameters['tau_f']
    source=np.zeros(3);source[m.sites]=m.secretion*N/m.parameters['tau_f']
    block=np.zeros((4,4));block[:3,:3]=A;block[:3,3]=source
    def rhs(t,q):
        terms=m.signal_terms(N,q)
        return terms['secretion']-terms['bulk_loss']-terms['uptake_loss']+terms['exchange']
    sol=solve_ivp(rhs,(0,2),Q,method='Radau',rtol=1e-11,atol=1e-13)
    np.testing.assert_allclose(sol.y[:,-1],(expm(2*block)@np.r_[Q,1])[:3],rtol=1e-9,atol=1e-11)
    terms=m.signal_terms(N,Q)
    assert abs(terms['exchange'].sum())<1e-12
    np.testing.assert_allclose(rhs(0,Q).sum(),(m.secretion@N-m.bulk_decay@Q-m.uptake@(Q/E)[m.sites])/m.parameters['tau_f'],atol=1e-12)


def test_remap_conserves_amount_and_preserves_uniformity_only_with_compatible_capacity():
    m=model();T=np.array([[.8,.2,0],[.2,.7,.1],[0,.1,.9]])
    a=m.amounts([2.,7.,.8,.1,3.,3.,3.])
    new,b=remap_extracellular(m,a,T,T@m.capacities,m.conductance,m.sites,m.bulk_decay)
    np.testing.assert_allclose(new.concentrations(b)[4:],3,atol=1e-14)
    np.testing.assert_allclose(b[4:].sum(),a[4:].sum(),atol=1e-14)
    np.testing.assert_array_equal(b[:4],a[:4]);np.testing.assert_array_equal(new.uptake,m.uptake)
    # Row normalization/averaging concentrations is not the conservative map.
    Q=np.array([.2,2.1,.25]);wrong=(T@(Q/m.capacities))*(T@m.capacities)
    assert abs(wrong.sum()-Q.sum())>.01


def test_split_and_merge_field_recover_original_amount():
    T=np.array([[.3,0,0],[0,1,0],[0,0,1],[.7,0,0]])
    merge=np.array([[1,0,0,1],[0,1,0,0],[0,0,1,0]])
    a=np.array([2.,3.,4.])
    np.testing.assert_allclose(transfer_amount(transfer_amount(a,T),merge),a,atol=1e-14)


def test_unequal_division_conserves_every_budget_and_copies_birth_concentrations():
    m=model();a=m.amounts([2.,7.,.8,.1,3.,8.,2.]);g=np.ones((4,4))-np.eye(4)
    new,b,record=divide_cell(m,a,0,.4,.65,g)
    for before,after in [(m.volumes,new.volumes),(m.capacities,new.capacities),
        (m.secretion,new.secretion),(m.uptake,new.uptake),(a[:2],b[:3]),(a[2:4],b[3:6]),(a[4:],b[6:])]:
        np.testing.assert_allclose(after.sum(),before.sum(),atol=1e-14)
    y=new.concentrations(b)
    np.testing.assert_allclose(y[:3],[2,7,2]);np.testing.assert_allclose(y[3:6],[.8,.1,.8])
    np.testing.assert_allclose(y[6:],[3,8,2,3]);np.testing.assert_array_equal(new.sites,[0,2,3])
    np.testing.assert_allclose(record['cell_transfer'].sum(0),1)
    np.testing.assert_allclose(record['extracellular_transfer'].sum(0),1)


def test_removal_retains_ligand_and_removes_only_the_cells_source_and_uptake():
    m=model();a=m.amounts([2.,7.,.8,.1,3.,8.,2.]);new,b=remove_cell(m,a,0)
    np.testing.assert_array_equal(b[2:],a[4:]);np.testing.assert_array_equal(new.capacities,m.capacities)
    np.testing.assert_array_equal(new.secretion,m.secretion[1:]);np.testing.assert_array_equal(new.uptake,m.uptake[1:])
    old=m.signal_terms(np.array([2.,7.]),a[4:]);now=new.signal_terms(np.array([7.]),b[2:])
    np.testing.assert_allclose((old['secretion']-now['secretion']).sum(),m.secretion[0]*2/.4)
    np.testing.assert_allclose((old['uptake_loss']-now['uptake_loss']).sum(),m.uptake[0]*3/.4)
    np.testing.assert_array_equal(old['bulk_loss'],now['bulk_loss'])


def test_midpoint_step_matches_static_reference_and_keeps_nonnegative_state():
    m=model();a=m.amounts([2.,7.,.8,.1,3.,8.,2.])
    out=advance_amount_step(m,a,0,.2)
    ref=solve_ivp(lambda t,y:m.rhs(y),(0,.2),a,method='DOP853',rtol=1e-12,atol=1e-14)
    np.testing.assert_allclose(out,ref.y[:,-1],rtol=1e-9,atol=1e-11)
    assert np.all(out>=0)


@pytest.mark.parametrize('T',[np.eye(3)*2,np.eye(3)*.5,np.array([[1,-.1,0],[0,1.1,0],[0,0,1]]),np.full((3,3),np.nan)])
def test_nonconservative_or_negative_maps_are_rejected(T):
    with pytest.raises(ValueError):transfer_amount(np.ones(3),T)


def test_zero_capacity_and_implicit_cell_duplication_are_rejected():
    m=model()
    with pytest.raises(ValueError):m.with_geometry(capacities=[.2,0,.25])
    with pytest.raises(ValueError):m.with_geometry(cell_sites=np.array([0,0]))
    with pytest.raises(ValueError):divide_cell(m,np.ones(7),0,1,.5,np.ones((4,4)))
