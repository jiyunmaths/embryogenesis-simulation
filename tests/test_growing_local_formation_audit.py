"""Independent geometry, flux and division reconstruction tests."""
import json
from pathlib import Path
import numpy as np
import pytest
from benchmarks.stage_response.growing_local_formation_audit import (
    bounds,classification,ligand_rhs,ring_geometry,rotate_daughter_noise,step,terms,
)
from embryo.tristable import TristableCircuit


def cfg():
    return json.loads((Path(__file__).resolve().parents[1]/'docs/growing_profile_formation_protocol.json').read_text())


def test_independent_local_rates_match_published_intracellular_equations():
    c=cfg();B=bounds(c['parameters']);rg=np.random.default_rng(991)
    x=rg.uniform(.02,.9,(13,4))*B;F=rg.uniform(.01,.2,13)
    production,loss,de=terms(c['parameters'],x,F)
    drift=np.stack([production[j]-loss[j] for j in range(3)]+[de],axis=-1)
    expected=np.array([TristableCircuit(c['parameters'],float(f)).rhs(v) for v,f in zip(x,F)])
    np.testing.assert_allclose(drift,expected,rtol=4e-15,atol=4e-15)


def test_periodic_geometry_uses_center_distances_without_degree_normalization():
    g=ring_geometry(np.tile([.45,.55],16),.0825)
    np.testing.assert_allclose(g['distances'],.5,atol=2e-15)
    np.testing.assert_allclose(g['conductance'].sum(1),.33,atol=2e-15)
    assert g['volumes'].sum()==16.
    np.testing.assert_allclose(g['delta']@np.ones(32),0.,atol=2e-16)
    np.testing.assert_allclose(g['volumes']@g['delta'],0.,atol=2e-16)
    assert g['eigenvalues'][0]>-1e-14
    np.testing.assert_allclose(np.sort(np.linalg.eigvals(-g['delta']).real),g['eigenvalues'],atol=2e-14)


def test_volume_weighted_flux_conserves_ligand_with_nonuniform_cells():
    c=cfg();g=ring_geometry([.2,.8,.5,.5],.0825)
    x=np.broadcast_to(c['initial_cell'],(2,4,4)).copy();x[...,1]*=[.6,1.2,.9,1.1]
    F=np.array([[.02,.05,.1,.08],[.1,.03,.07,.04]])
    rate,production,flow=ligand_rhs(c,x,F,g)
    np.testing.assert_allclose((flow*g['volumes']).sum(-1),0.,atol=3e-17)
    np.testing.assert_allclose((rate*g['volumes']).sum(-1),production-c['ligand_parameters']['kdf']*(F*g['volumes']).sum(-1),atol=3e-17)


def test_local_sample_update_and_ligand_amount_are_reconstructable():
    c=cfg();V=np.tile([.45,.55],4);g=ring_geometry(V,.0825);h=.000625
    x=np.broadcast_to(c['initial_cell'],(2,8,4)).copy();F=np.broadcast_to(np.linspace(.03,.08,8),(2,8)).copy()
    new,Fnew,projection=step(c,x,F,V,h,np.zeros((2,8,3)),False,g['delta'])
    rate,production,_=ligand_rhs(c,x,F,g)
    np.testing.assert_allclose(Fnew,F+h*rate,atol=0.,rtol=0.)
    np.testing.assert_allclose((Fnew*V).sum(-1),(F*V).sum(-1)+h*(production-c['ligand_parameters']['kdf']*(F*V).sum(-1)),atol=1e-16)
    assert not projection.any() and np.isfinite(new).all()


def test_periodic_geometry_rejects_degenerate_or_invalid_inputs():
    for widths,D in [([1,1],.1),([1,0,1],.1),([1,np.nan,1],.1),([1,1,1],-.1)]:
        with pytest.raises(ValueError):ring_geometry(widths,D)


def test_independent_physical_and_augmented_ligand_budget_equations():
    from benchmarks.stage_response.growing_local_formation_audit import augmented_rates
    c=cfg();g=ring_geometry([.45,.55,.45,.55],.0825);n=4
    x=np.broadcast_to(c['initial_cell'],(n,4)).copy();x[:,1]*=[.9,1.1,.95,1.05]
    F=np.linspace(.03,.09,n);y=np.r_[x.ravel(),F,np.zeros(2*n+2)]
    rhs=augmented_rates(c,y,g['volumes'],g['delta'])
    assert rhs.shape==y.shape
    np.testing.assert_allclose(rhs[5*n:7*n],x[:,:2].ravel(),rtol=0,atol=0)
    np.testing.assert_allclose(rhs[4*n:5*n]@g['volumes'],rhs[-2]-rhs[-1],atol=3e-17)


def test_full_context_schema_reconstructs_all_readouts_and_eligible_denominators():
    from benchmarks.stage_response.growing_local_formation_audit import context_reconstruction,crossed_contrasts
    from benchmarks.stage_response.growing_profile_formation import classify
    c=cfg();c.update(cells=16,populations=5)
    rg=np.random.default_rng(992);B=bounds(c['parameters'])
    data={'ids':np.arange(5),'capacities_undivided':np.ones(16),'capacities_divided':np.tile([.45,.55],16),
        'pre_window_GN':rg.uniform(0,1,(2,5,16,2))*B[:2],
        'event_before_state':rg.uniform(0,1,(2,5,16,4))*B}
    for arm,n in [('undivided',16),('divided',32)]:data[arm+'_window_GN']=rg.uniform(0,1,(2,3,5,n,2))*B[:2]
    expected=classify(c,data);actual=context_reconstruction(c,data)
    assert expected.keys()==actual.keys()
    assert expected['rows']==actual['rows']
    assert expected['mismatches']==actual['mismatches']
    assert expected['contrasts']==actual['contrasts']
    for arm in c['arms']:
        assert expected['readouts'][arm].keys()==actual['readouts'][arm].keys()
        for field in expected['readouts'][arm]:np.testing.assert_allclose(expected['readouts'][arm][field],actual['readouts'][arm][field],rtol=1e-14,atol=1e-14)
    contrast=crossed_contrasts({'local':actual,'shared':actual})
    assert all(item['mean']==0 and not item['resolved'] for item in contrast['difference_of_differences'])


def test_whole_numerical_schema_and_reference_metadata_match_manufactured_run():
    from embryo.growing_local_formation import simulate,reference
    from embryo.growing_profile_formation import simulate as shared_simulate
    from benchmarks.stage_response.growing_local_formation import summarize,geometry_receipt
    from benchmarks.stage_response.growing_local_formation_audit import numerical_reconstruction,context_reconstruction,crossed_contrasts,geometry_reconstruction,validate_local_arrays,validate_references
    root=Path(__file__).resolve().parents[1];c=json.loads((root/'docs/growing_local_formation_protocol.json').read_text())
    c.update(cells=4,populations=2,duration=.2,division_time=.05,noise_stop=.1,fine_step=.0025,sample_interval=.01,readout_window=.02,readout_times=[.1,.15,.2])
    batch=dict(ids=[0,1],noise_seed=31,bridge_seed=93,branch_seed=47,branch_bridge_seed=119);c['batches']=[batch]
    initial=dict(x=np.broadcast_to(c['initial_cell'],(2,4,4)).copy(),F=np.full((2,4),c['initial_ligand']),ids=np.arange(2));initial['initial_total']=initial['F'].sum(-1)
    local=simulate(c,initial,batch);shared=shared_simulate(dict(c,context='shared'),initial,batch)
    off={k:v.copy() for k,v in initial.items()};off['x']*=np.array([.7,1.05,.9,.8]);off['x'][...,0]*=np.linspace(.8,1.2,4)
    off['F']*=np.linspace(.6,1.4,4);off['initial_total']=off['F'].sum(-1)
    det=simulate(c,off,batch,noise=False)
    refs=[reference(c,off,pi,arm,method) for pi in [0,1] for arm in c['arms'] for method in ['BDF','Radau']]
    for row in refs:row['prefix_times']=np.r_[0.,local['prefix_times']].tolist();row['post_times']=np.r_[c['division_time'],local['post_times']].tolist()
    geometry={label:geometry_reconstruction(c,ring_geometry(V,c['diffusivity'])) for label,V in [('prefix',np.ones(4)),('divided',np.tile([.45,.55],4))]}
    checks=[]
    def check(name,value,limit=0.):checks.append(dict(name=name,value=float(value),passed=bool(value<=limit)))
    geometries={'undivided':ring_geometry(np.ones(4),c['diffusivity']),'divided':ring_geometry(np.tile([.45,.55],4),c['diffusivity'])}
    validate_local_arrays(c,initial,local,geometries,check)
    validate_references(c,off,det,refs,geometries,check)
    assert all(row['passed'] for row in checks),[row for row in checks if not row['passed']]
    expected=summarize(c,initial,local,off,det,refs,shared,geometry_receipt(c))
    numeric,metadata=numerical_reconstruction(c,initial,local,off,det,refs,shared,geometry)
    assert all(item['passed'] for item in numeric),[item for item in numeric if not item['passed']]
    actual={item['name']:item for item in numeric};registered={item['name']:item for item in expected['checks']}
    assert actual.keys()==registered.keys()
    for name,item in actual.items():
        assert item['limit']==registered[name]['limit'] and item['passed']==registered[name]['passed']
        np.testing.assert_allclose(item['value'],registered[name]['value'],atol=1e-13,rtol=1e-13)
    for field,value in metadata.items():
        if field=='projection':
            for arm,fields in value.items():
                assert fields.keys()==expected[field][arm].keys()
                for key,array in fields.items():np.testing.assert_allclose(array,expected[field][arm][key],atol=1e-14,rtol=1e-14)
        else:np.testing.assert_allclose(value,expected[field],atol=1e-14,rtol=1e-14)
    contexts={name:context_reconstruction(c,arrays) for name,arrays in [('local',local),('shared',shared)]}
    assert crossed_contrasts(contexts)==expected['contrasts']
    missing,_=numerical_reconstruction(c,initial,local,off,det,[],shared,geometry)
    assert any(item['name']=='reference_coverage' and not item['passed'] for item in missing)


def test_independent_augmented_rates_and_jacobian_match_offroot_local_equations():
    from embryo.growing_local_formation import Equations
    from benchmarks.stage_response.growing_local_formation_audit import augmented_rates
    c=cfg();c['diffusivity']=.0825;rg=np.random.default_rng(993)
    for V in [np.ones(4),np.tile([.45,.55],4)]:
        n=len(V);g=ring_geometry(V,.0825);B=bounds(c['parameters'])
        x=rg.uniform(.03,.9,(n,4))*B;F=rg.uniform(.01,.15,n);y=np.r_[x.ravel(),F,np.zeros(2*n+2)]
        expected,J=Equations(c,V).evaluate(y,True)
        np.testing.assert_allclose(augmented_rates(c,y,V,g['delta']),expected,atol=3e-15,rtol=3e-15)
        h=1e-25;numerical=np.empty_like(J)
        for col in range(len(y)):
            perturbed=y.astype(complex);perturbed[col]+=h*1j
            numerical[:,col]=augmented_rates(c,perturbed,V,g['delta']).imag/h
        np.testing.assert_allclose(numerical,J,atol=3e-13,rtol=3e-13)


def test_report_corruption_is_detected_with_specific_nested_location():
    from benchmarks.stage_response.growing_local_formation_audit import compare_structure
    records=[]
    def check(name,value,limit=0.):records.append((name,bool(value<=limit)))
    expected={'rows':[{'arm':'divided','steps':[{'retained_count':7,'retained_fraction':7/24}]}]}
    actual={'rows':[{'arm':'divided','steps':[{'retained_count':8,'retained_fraction':7/24}]}]}
    compare_structure(check,'reported',actual,expected)
    assert ('reported/rows/0/steps/0/retained_count',False) in records
