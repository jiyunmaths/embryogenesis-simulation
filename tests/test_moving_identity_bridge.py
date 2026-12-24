import json
from pathlib import Path

import numpy as np
import pytest

from embryo.contact_coupling import MaterialLaw
from embryo.moving_identity_bridge import IdentityContactCoupler,dilution_adjusted_rates
from embryo.power_partition import PowerPartition,PowerPartitionMechanics
from embryo.spatial_ligand import SpatialLigandCircuit


def fixture(method='Radau',fixed=False):
    cfg=json.loads(Path('docs/endogenous_pair_config.json').read_text())
    sites=np.array([[-.6,0,0],[.6,0,0],[0,0,0.]])
    tensions=np.array([[0,.6,1],[.6,0,1],[1,1,0.]])
    anchors=sites.copy();anchors[-1]+=[.08,.03,0]
    base=PowerPartitionMechanics(PowerPartition(3),sites,tensions,np.full(3,.2),anchors,np.array([1.,1.,3.]))
    V=base.target_volumes/np.mean(base.target_volumes[:2]);x=np.array([[1.7,.05,4.,.4],[.02,1.7,1.,.1]])
    initial=np.r_[x.ravel(),V*.066]
    circuit=SpatialLigandCircuit(cfg['parameters'],cfg['ligand_parameters'],V,2,initial_ligand_amounts=initial[8:])
    coupler=IdentityContactCoupler(base,circuit,MaterialLaw(),chemical_method=method,
        fixed_chemical_contacts=fixed,chemical_sample_times=np.array([0.,.05,.1]))
    return coupler,coupler.initial_state(initial)


def test_tracking_rhs_preserves_held_physical_ligand_dynamics():
    c,s=fixture();z=np.r_[s.chemicals,s.budgets];g=c.permeability*c._initial_areas
    rhs=c.augmented_identity_rhs(0,z,g);held=c.chemistry.augmented_rhs(0,z[:c.chemistry.n_variables+2],g)
    np.testing.assert_array_equal(rhs[:len(held)],held)
    assert len(rhs)==c.chemistry.n_variables+2+16


def test_tracking_full_jacobian_against_finite_differences():
    c,s=fixture();z=np.r_[s.chemicals,s.budgets];g=c.permeability*c._initial_areas
    J=c.augmented_identity_jacobian(0,z,g)
    for k in range(3):
        direction=np.sin(np.arange(len(z))*.37+k);h=1e-6
        numeric=(c.augmented_identity_rhs(0,z+h*direction,g)-c.augmented_identity_rhs(0,z-h*direction,g))/(2*h)
        np.testing.assert_allclose(numeric,J@direction,rtol=0,atol=2e-8)


@pytest.mark.parametrize('method',['Radau','BDF'])
def test_one_moving_step_preserves_gene_and_ligand_budgets_and_work(method):
    c,s=fixture(method);new,r=c.step(s,.0002)
    assert c.tracking_residual(new.chemicals,new.budgets)<1e-10
    assert r['chemical_budget_residual']<1e-10
    np.testing.assert_array_equal(new.budgets[:2],r['chemical_internal_states'][-1,c.chemistry.n_variables:c.chemistry.n_variables+2])
    assert np.max(abs(r['chemical_sample_times']-[0.,.05,.1]))<1e-14
    assert abs(new.mechanical_time-.002*new.tau)<1e-14
    assert abs(r['energy_accounting_defect']-r['mechanical_energy_accounting_defect'])<1e-13


def test_historical_counters_are_preserved_and_subtracted_for_new_accounting():
    c,s=fixture();history=np.arange(len(s.budgets))*.1;history[-4:]=0
    old=c.initial_state(s.chemicals,history);np.testing.assert_array_equal(old.budgets,history)
    assert c.tracking_residual(old.chemicals,old.budgets)==0
    new,r=c.step(old,.0002);assert c.tracking_residual(new.chemicals,new.budgets)<1e-10


def test_variable_capacity_manufacture_conserves_gene_amount_and_not_erk_fraction():
    x=np.array([[2.,3.,4.,.2],[.5,.4,.3,.8]])
    V=np.array([1.,2.]);dV=np.array([.1,-.2]);rates=np.zeros_like(x)
    dx=dilution_adjusted_rates(rates,x,V,dV)
    np.testing.assert_allclose(V[:,None]*dx[:,:3]+dV[:,None]*x[:,:3],0,atol=1e-15)
    np.testing.assert_array_equal(dx[:,3],np.zeros(2))


def test_resolved_medium_gap_has_no_direct_face_conductance():
    c,s=fixture();g=c.observe(s)['chemical_conductances']
    assert g[0,1]==g[1,0]==0 and g[0,2]>0 and g[1,2]>0
