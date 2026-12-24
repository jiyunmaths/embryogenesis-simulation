"""Independent rates, Brownian hierarchy and capacity-readout checks."""
import json
from pathlib import Path

import numpy as np

from benchmarks.stage_response.growing_profile_formation_audit import (
    band_capacity,band_codes,bounds,classification,paired,rotate_daughter_noise,step,terms,
)
from embryo.tristable import TristableCircuit


def configuration():
    cfg=json.loads((Path(__file__).resolve().parents[1]/'docs/progenitor_formation_protocol.json').read_text())
    cfg['omega']=100.
    return cfg


def test_independent_rates_equal_published_circuit():
    cfg=configuration();p=cfg['parameters'];B=bounds(p);rng=np.random.default_rng(803)
    x=rng.uniform(.02,.96,(19,4))*B;F=rng.uniform(.005,.15,19)
    production,loss,dE=terms(p,x,F)
    actual=np.stack([production[j]-loss[j] for j in range(3)]+[dE],axis=-1)
    expected=np.array([TristableCircuit(p,float(f)).rhs(v) for v,f in zip(x,F)])
    np.testing.assert_allclose(actual,expected,atol=4e-15,rtol=4e-15)


def test_rotation_preserves_weighted_maternal_noise_and_orthogonality():
    rng=np.random.default_rng(804);xi=rng.normal(size=(3,16,3));eta=rng.normal(size=xi.shape)
    result=rotate_daughter_noise(xi,eta).reshape(3,16,2,3)
    np.testing.assert_allclose(np.sqrt(.45)*result[:,:,0]+np.sqrt(.55)*result[:,:,1],xi,atol=1e-15)
    transform=np.array([[np.sqrt(.45),np.sqrt(.55)],[np.sqrt(.55),-np.sqrt(.45)]])
    np.testing.assert_allclose(transform@transform.T,np.eye(2),atol=1e-15)


def test_sibling_rotation_commutes_with_temporal_brownian_bridge():
    rng=np.random.default_rng(805);xi,eta,zeta,zeta_eta=rng.normal(size=(4,2,16,3))
    coarse=rotate_daughter_noise(xi,eta)
    fine_first=rotate_daughter_noise((xi+zeta)/np.sqrt(2),(eta+zeta_eta)/np.sqrt(2))
    fine_second=rotate_daughter_noise((xi-zeta)/np.sqrt(2),(eta-zeta_eta)/np.sqrt(2))
    np.testing.assert_allclose((fine_first+fine_second)/np.sqrt(2),coarse,atol=1e-15)


def test_volume_scaled_noise_conserves_initial_family_amount_increment():
    cfg=configuration();x=np.tile(cfg['initial_cell'],(1,2,1));F=np.full((1,2),cfg['initial_ligand']);xi=np.array([[[.4,-.3,.8],[-.2,.1,.5]]]);eta=np.array([[[.2,.6,-.4],[.5,-.9,.2]]]);dt=.000625
    parent,_,_=step(cfg,x,F,np.ones(2),dt,xi,True)
    children=np.repeat(x,2,axis=1);childF=np.repeat(F,2,axis=1);v=np.tile([.45,.55],2)
    daughters,_,_=step(cfg,children,childF,v,dt,rotate_daughter_noise(xi,eta),True)
    initial_amount=(children[0,:,:3]*v[:,None]).reshape(2,2,3).sum(1)
    increment=(daughters[0,:,:3]*v[:,None]).reshape(2,2,3).sum(1)-initial_amount
    np.testing.assert_allclose(increment,parent[0,:,:3]-x[0,:,:3],atol=1e-15)


def test_capacity_opposing_does_not_inflate_from_two_tiny_cells():
    codes=np.array([0,0,1,1]);v=np.array([.45,.45,.55,.55])
    amount=band_capacity(codes,v)
    assert (codes==0).sum()==2 and (codes==1).sum()==2
    assert not(amount[0]>=2 and amount[1]>=2)


def test_code_and_effect_floors_remain_declared():
    B=np.array([2.,4.,1.,1.])
    np.testing.assert_array_equal(band_codes(np.array([[.1,3.6],[1.8,.2],[1.2,2.4],[1.59,.44]]),B),[0,1,2,3])
    assert paired([1.,1.,1.,1.])['resolved']
    assert not paired([.1,.1,.1,.1])['resolved']


def test_capacity_primary_allows_divergent_families_and_uses_pre_event_window():
    cfg=configuration();cfg.update(cells=4,daughter_fractions=[.45,.55],division_time=50.,readout_times=[100.,150.,200.]);B=bounds(cfg['parameters'])
    profiles=np.array([[.05,.9],[.9,.05]])*B[:2]
    GN=np.tile(profiles[1],(2,3,1,8,1))
    GN[:,:,:,[0,3,4,7]]=profiles[0]
    data={'divided_window_GN':GN,
        'pre_window_GN':np.tile(np.array([.4,.6])*B[:2],(2,1,4,1)),
        'event_before_state':np.zeros((2,1,4,4))}
    data['event_before_state'][...,:2]=profiles[[0,0,1,1]]
    result=classification(cfg,data,'divided')
    assert result['capacity_opposing'].all()
    assert result['retained_capacity'].all()
    assert not result['family_opposing'].any()
    assert not result['preexisting'].any()
    assert result['instant_preexisting'].all()
    assert result['new_formation'].all() and not result['maintenance'].any()
    np.testing.assert_allclose(result['capacity_fractions'][...,:2],.5)


def test_whole_summary_schema_and_numerical_gates_reconstruct_independently():
    """Manufactured short paths exercise every reported field without science runs."""
    import copy
    from embryo.growing_profile_formation import simulate
    from embryo.formation_feedback_control import simulate as old_simulate,reference
    from benchmarks.stage_response.growing_profile_formation import summarize
    from benchmarks.stage_response.growing_profile_formation_audit import numerical_reconstruction
    root=Path(__file__).resolve().parents[1]
    cfg=json.loads((root/'docs/growing_profile_formation_protocol.json').read_text())
    cfg.update(cells=4,populations=2,duration=.2,division_time=.05,noise_stop=.1,
        fine_step=.0025,sample_interval=.01,readout_window=.02,readout_times=[.1,.15,.2])
    batch=dict(ids=[0,1],noise_seed=31,bridge_seed=93,branch_seed=47,branch_bridge_seed=119)
    cfg['batches']=[batch]
    initial=dict(x=np.broadcast_to(cfg['initial_cell'],(2,4,4)).copy(),F=np.full((2,4),cfg['initial_ligand']),ids=np.arange(2))
    initial['initial_total']=initial['F'].sum(-1)
    oldcfg=json.loads((root/'docs/formation_feedback_control_protocol.json').read_text())
    for field in ['cells','populations','duration','noise_stop','fine_step','sample_interval','readout_window','readout_times']:
        oldcfg[field]=copy.deepcopy(cfg[field])
    data=simulate(cfg,initial,batch);parent=old_simulate(oldcfg,initial,batch)
    off={k:v.copy() for k,v in initial.items()}
    off['x']*=np.array([.7,1.05,.9,.8]);off['x'][...,0]*=np.linspace(.8,1.2,4)
    deterministic=simulate(cfg,off,batch,noise=False)
    refs=[reference(oldcfg,off,pi,'intact',method) for pi in [0,1] for method in ['BDF','Radau']]
    for row in refs:row['times']=np.r_[0.,data['prefix_times'],data['post_times']].tolist()
    producer=summarize(cfg,initial,data,off,deterministic,refs,parent)
    independent,metadata=numerical_reconstruction(cfg,initial,data,off,deterministic,refs,parent)
    assert producer['numerical_pass'] and all(item['passed'] for item in independent)
    assert len(independent)==109
    actual={item['name']:item for item in producer['checks']}
    expected={item['name']:item for item in independent}
    assert actual.keys()==expected.keys()
    for key in actual:
        assert actual[key]['passed']==expected[key]['passed']
        assert actual[key]['limit']==expected[key]['limit']
        np.testing.assert_allclose(actual[key]['value'],expected[key]['value'],atol=1e-14,rtol=1e-14)
    for arm in cfg['arms']:
        core=classification(cfg,data,arm)
        assert core.keys()==producer['readouts'][arm].keys()
        for field,value in core.items():
            np.testing.assert_allclose(value,producer['readouts'][arm][field],atol=1e-14,rtol=1e-14)
        assert metadata['projection'][arm].keys()==producer['projection'][arm].keys()
        for field,value in metadata['projection'][arm].items():
            np.testing.assert_allclose(value,producer['projection'][arm][field],atol=1e-14,rtol=1e-14)
    for field,value in metadata.items():
        if field=='projection':continue
        if isinstance(value,dict):assert value==producer[field]
        else:np.testing.assert_allclose(value,producer[field],atol=1e-14,rtol=1e-14)
    altered={k:v.copy() for k,v in data.items()}
    altered['undivided_state'][0,0,0,0,0]+=1e-6
    failed,_=numerical_reconstruction(cfg,initial,altered,off,deterministic,refs,parent)
    assert any(item['name']=='baseline_bitwise/state' and not item['passed'] for item in failed)
    missing,_=numerical_reconstruction(cfg,initial,data,off,deterministic,[],parent)
    assert any(item['name']=='reference_coverage' and not item['passed'] for item in missing)
