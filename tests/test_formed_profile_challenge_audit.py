"""Independent rate and readout checks for the formed-profile audit."""
import json
from pathlib import Path

import numpy as np

from benchmarks.stage_response.formed_profile_challenge_audit import (
    augmented_rates, bands, bounds, drift, outcomes, paired, receptor_input,
    shared_ligand_rhs, source,
)
from embryo.tristable import TristableCircuit


def configuration():
    return json.loads((Path(__file__).resolve().parents[1]/
        'docs/progenitor_formation_protocol.json').read_text())


def test_independent_cell_rates_match_published_four_variable_circuit():
    cfg = configuration()
    p = cfg['parameters']
    rng = np.random.default_rng(701)
    B = bounds(p)
    x = rng.uniform(.03,.96,(31,4))*B
    F = rng.uniform(.001,.15,31)
    expected = np.stack([TristableCircuit(p,float(f)).rhs(state)
        for state,f in zip(x,F)])
    np.testing.assert_allclose(drift(p,x,F),expected,atol=3e-15,rtol=3e-15)


def test_explicit_instruction_changes_only_erk_rate():
    cfg = configuration()
    p = cfg['parameters']
    x = np.tile(np.array([.6,1.,2.,.3]),(2,1))
    F = np.full(2,.06)
    natural = drift(p,x,F)
    blocked = drift(p,x,F,np.zeros(2))
    saturated = drift(p,x,F,np.ones(2))
    np.testing.assert_array_equal(blocked[:,:3],natural[:,:3])
    np.testing.assert_array_equal(saturated[:,:3],natural[:,:3])
    assert (blocked[:,3]<natural[:,3]).all()
    assert (saturated[:,3]>natural[:,3]).all()


def test_full_ligand_source_and_loss_preserved_by_reception_intervention():
    cfg = configuration()
    l = cfg['ligand_parameters']
    x = np.array([[[.2,.5,1.,.3],[1.,1.5,2.,.4]]])
    F = np.full((1,2),.06)
    q = source(l,x[...,1])
    actual = shared_ligand_rhs(l,x,F)
    np.testing.assert_allclose(actual.sum(-1),q.sum(-1)-l['kdf']*F.sum(-1),atol=1e-15)
    np.testing.assert_array_equal(actual[:,0],actual[:,1])


def test_readout_distinguishes_coactive_from_opposite_state():
    B = np.array([2.,4.,1.,1.])
    GN = np.array([[.1,3.6],[1.8,.2],[1.2,2.4],[1.59,.44]])
    np.testing.assert_array_equal(bands(GN,B),[0,1,2,3])


def test_paired_error_uses_preparations():
    result = paired([0.,1.,1.,0.])
    assert result['preparations']==4
    assert result['mean']==.5
    np.testing.assert_allclose(result['standard_error'],np.sqrt(1/12))


def test_saved_input_is_right_continuous_at_withdrawal():
    cfg=dict(low_gain=.25,high_offset=.12,pulse_end=50.)
    F=np.full((3,2),.06)
    times=np.array([49.,50.,51.])
    np.testing.assert_allclose(receptor_input(cfg,'low_withdraw',times,F)[:,0],[.015,.06,.06])
    np.testing.assert_allclose(receptor_input(cfg,'high_withdraw',times,F)[:,0],[.18,.06,.06])
    np.testing.assert_allclose(receptor_input(cfg,'high_hold',times,F),.18)


def test_recovery_persistence_and_ineffectiveness_are_distinct():
    cfg=configuration()
    B=bounds(cfg['parameters'])
    source_GN=np.array([[.05,.9],[.9,.05],[.4,.6],[.2,.2]])*B[:2]
    initial=dict(donor_GN=np.tile(source_GN,(2,1,1)))
    windows=np.tile(source_GN,(2,3,5,2,1,1))
    # Low pulse switches source G; withdrawal recovers, hold stays switched.
    windows[:,0,1,:,1]=source_GN[0]
    windows[:,:,3,:,1]=source_GN[0]
    # High pulse switches source N; both withdrawal and hold stay opposite.
    windows[:,:,2,:,0]=source_GN[1]
    windows[:,:,4,:,0]=source_GN[1]
    raw=np.zeros(windows.shape[:-1]+(4,))
    raw[...,:2]=windows
    result=outcomes(cfg,initial,windows,raw)
    assert result['effective'].sum()==8
    assert result['recovered'].sum()==4
    assert result['persisted'].sum()==4
    assert not result['unresolved'].any()
    assert not result['ineffective'].any()
    assert result['held_sustained'].sum()==8
    assert (result['target_counts']==1).all()
    assert not (result['recovered']&result['persisted']).any()
    # Merely leaving a strict band for coexpression is never opposite switching.
    windows[:,:,2,:,0]=source_GN[2]
    result=outcomes(cfg,initial,windows,raw)
    assert not result['effective'][:,1].any()
    assert result['ineffective'][:,1].sum()==4


def test_augmented_rate_preserves_full_source_and_integral_coordinates():
    cfg=configuration()
    cfg['cells']=2
    values=np.zeros((3,16))  # 7n+2; x(8),F(2),GN integral(4),P,D.
    values[:,:8]=np.tile([.5,1.,2.,.3],2)
    values[:,8:10]=.06
    signal=np.full((3,2),.18)
    rate=augmented_rates(cfg,values,signal)
    np.testing.assert_array_equal(rate[:,10:14],np.tile([.5,1.,.5,1.],(3,1)))
    np.testing.assert_allclose(rate[:,8:10].sum(-1),rate[:,-2]-rate[:,-1],atol=1e-15)
