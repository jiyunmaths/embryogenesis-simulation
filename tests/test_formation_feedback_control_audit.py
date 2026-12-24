"""Independent baseline-matching and formation-reader checks."""
import json
from pathlib import Path

import numpy as np

from benchmarks.stage_response.formation_feedback_control_audit import (
    band_codes,bounds,classification,contrast,ligand_source,sampled_update,terms,
)
from embryo.tristable import TristableCircuit


def configuration():
    cfg=json.loads((Path(__file__).resolve().parents[1]/'docs/progenitor_formation_protocol.json').read_text())
    cfg['omega']=100.
    return cfg


def test_all_interventions_match_progenitor_production_and_source():
    cfg=configuration()
    x=np.broadcast_to(cfg['initial_cell'],(3,2,16,4)).copy()
    F=np.full((3,2,16),cfg['initial_ligand'])
    production,loss,dE=terms(cfg,x,F)
    for p,d in zip(production,loss):
        np.testing.assert_allclose(p-d,0.,atol=2e-14)
        np.testing.assert_array_equal(p[0],p[1])
        np.testing.assert_array_equal(p[0],p[2])
    np.testing.assert_allclose(dE,0.,atol=2e-14)
    q=ligand_source(cfg,x[...,1])
    np.testing.assert_allclose(q-cfg['ligand_parameters']['kdf']*F,0.,atol=2e-14)


def test_independent_intact_cell_rates_match_published_circuit():
    cfg=configuration();p=cfg['parameters'];B=bounds(p)
    rng=np.random.default_rng(1702)
    x=rng.uniform(.02,.95,(3,2,16,4))*B
    F=rng.uniform(.01,.1,(3,2,16))
    prod,loss,dE=terms(cfg,x,F)
    for arm in [0,1]:
        expected=np.array([[TristableCircuit(p,float(F[arm,j,k])).rhs(x[arm,j,k]) for k in range(16)] for j in range(2)])
        actual=np.stack([prod[j][arm]-loss[j][arm] for j in range(3)]+[dE[arm]],axis=-1)
        np.testing.assert_allclose(actual,expected,atol=4e-15,rtol=4e-15)


def test_self_activation_clamp_removes_only_the_selected_direct_dependence():
    cfg=configuration();x=np.broadcast_to(cfg['initial_cell'],(3,1,2,4)).copy();F=np.full((3,1,2),.06)
    changed=x.copy();changed[...,0]*=.8
    base,_,_=terms(cfg,x,F);new,_,_=terms(cfg,changed,F)
    assert (base[0][0]!=new[0][0]).all()
    np.testing.assert_array_equal(base[0][2],new[0][2])
    changed=x.copy();changed[...,1]*=.8
    new,_,_=terms(cfg,changed,F)
    assert (base[1][0]!=new[1][0]).all()
    np.testing.assert_array_equal(base[1][2],new[1][2])


def test_constant_source_remains_constant_as_nanog_changes():
    cfg=configuration();N=np.full((3,2,16),1.)
    q1=ligand_source(cfg,N);q2=ligand_source(cfg,1.5*N)
    assert (q2[0]>q1[0]).all()
    np.testing.assert_array_equal(q1[1],q2[1])
    assert (q2[2]>q1[2]).all()


def test_step_projection_and_dynamic_ligand_are_reconstructed():
    cfg=configuration();old=np.broadcast_to(cfg['initial_cell'],(2,3,3,2,16,4)).copy()
    F=np.full(old.shape[:-1],cfg['initial_ligand'])
    data=dict(old_state=old,old_ligand=F,dt=np.array([.000625,.00125]),
        last_xi=np.full((2,3,2,16,3),-1000.),last_noise_on=np.ones((2,3),bool))
    new,ligand,correction=sampled_update(cfg,data)
    assert (new[...,:3]==0.).any()
    assert (correction>0).any()
    assert (new>=0).all() and (new[...,3]<=1).all()
    # Ligand depends on the pre-update state, not projected or noisy new N.
    np.testing.assert_allclose(ligand,F,atol=1e-16)


def test_retained_pattern_requires_all_registered_marks():
    cfg=configuration();B=bounds(cfg['parameters'])
    gn=np.tile(np.array([[.05,.9],[.05,.9],[.9,.05],[.9,.05]])*B[:2],(2,3,3,2,1,1))
    data=dict(window_GN=gn)
    codes,counts,opposing,nearly,retained=classification(cfg,data)
    assert retained.all() and opposing.all()
    gn[:,0,1,...]=np.array([.4,.6])*B[:2]
    _,_,_,_,retained=classification(cfg,data)
    assert not retained[:,1].any()
    assert retained[:,0].all() and retained[:,2].all()


def test_contrast_uses_preparation_pairing_and_declared_effect_floor():
    assert not contrast([0.,0.,0.,0.])['resolved']
    assert contrast([1.,1.,1.,1.])['resolved']
    assert not contrast([.1,.1,.1,.1])['resolved']
    np.testing.assert_allclose(contrast([0.,1.,0.,1.])['standard_error'],np.sqrt(1/12))


def test_other_band_does_not_silently_become_opposite_identity():
    B=np.array([2.,4.,1.,1.])
    np.testing.assert_array_equal(band_codes(np.array([[.1,3.6],[1.8,.2],[1.2,2.4],[1.59,.44]]),B),[0,1,2,3])
