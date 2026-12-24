import numpy as np

from benchmarks.stage_response.zygote_cue_mixing import cos_integrals, material_profile, mixed_projections
from benchmarks.stage_response.zygote_cue_mixing import AMPLITUDES, POSITIONS, RATES, anchor_scores, rate_name
from embryo.regulation import RegulatoryNetwork


def test_reflecting_heat_propagates_a_known_cosine_mode():
    # Cell-bin averages of cos(pi*u); half the material enters each sister.
    edges=np.linspace(0,1,4097)
    mass=np.diff(edges)
    excess=np.diff(np.sin(np.pi*edges))/np.pi
    right=(edges[:-1]>=.5)*mass
    values=mixed_projections(mass,excess,right,mass-right,3.)
    np.testing.assert_allclose(values[0][0],-1/np.pi,atol=1e-12)
    for rate in (.25,1.,2.,6.):
        np.testing.assert_allclose(values[rate][0],-2**(-rate)/np.pi,atol=3e-8)
        assert values[rate][1]<1e-12 and values[rate][2]<2e-7
    assert values[np.inf][0]==0


def test_diffusion_conserves_amount_and_swapping_daughter_masks_reverses_inheritance():
    mass=np.array([0.,1.,3.,2.,0.])
    excess=np.array([0.,-.5,-.5,1.,0.])
    left=np.array([0.,1.5,1.,.2,0.])
    right=np.array([0.,.5,1.,1.8,0.])
    forward=mixed_projections(mass,excess,left,right,2.5)
    reverse=mixed_projections(mass,excess,right,left,2.5)
    for rate in forward:
        np.testing.assert_allclose(forward[rate][0]+reverse[rate][0],0.,atol=1e-14)
    np.testing.assert_allclose(cos_integrals(material_profile(mass,mass),32),0.,atol=1e-15)


def test_identical_intermediate_controls_do_not_count_as_lineage_control():
    model=RegulatoryNetwork(np.eye(32),alpha=10.,K=.9,tau_g=.1,tau_f=.1)
    uniform=model.uniform().reshape(1,3,32)
    arms={'zero':dict(dose=0.)}
    predictions={}
    for rate in RATES:
        for amplitude in AMPLITUDES:
            prefix=rate_name(rate)
            for position in POSITIONS:
                arms[f'{prefix}_{position}_{amplitude}']=dict(dose=0. if rate else .001)
            predictions[f'{prefix}_{amplitude}']=dict(last_cleavage=None)
    row=anchor_scores(uniform,[format(i,'05b') for i in range(32)],list(arms),
                      np.zeros(len(arms),dtype=int),model,dict(arms=arms,predictions=predictions),'last_cleavage')
    complete=row['rows']['0.05']['complete']
    assert complete['direct']==0 and not complete['full_directional']
