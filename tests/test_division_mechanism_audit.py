"""Independent transport-control algebra and noise-exposure definitions."""
import json
from pathlib import Path
import numpy as np
from benchmarks.stage_response.division_mechanism_audit import (
    concentration_step,factorial_contrasts,transport_matrices,
)


def cfg():return json.loads((Path(__file__).resolve().parents[1]/'docs/growing_local_formation_protocol.json').read_text())


def test_transport_control_both_exact_copy_and_family_mean_closure_identities():
    g=transport_matrices();P,R=g['copy'],g['average'];V=g['volumes'];L=g['parent_L']
    np.testing.assert_allclose(L@P,P@g['mother_L'],atol=1e-16,rtol=0)
    np.testing.assert_allclose(R@L,g['mother_L']@R,atol=1e-16,rtol=0)
    np.testing.assert_allclose(V@L,0.,atol=1e-16,rtol=0)
    np.testing.assert_allclose(L@np.ones(32),0.,atol=2e-16,rtol=0)
    np.testing.assert_array_equal(g['parent_K'],g['parent_K'].T)
    assert g['sister_conductance']==.165
    assert not np.allclose(g['parent_L'],g['geometric_L'])


def test_shared_sister_edge_is_identical_across_control_and_geometric_graphs():
    g=transport_matrices()
    for i in range(16):
        np.testing.assert_allclose([g['parent_conductance'][2*i,2*i+1],g['geometric_conductance'][2*i,2*i+1]],.165,atol=5e-16,rtol=0)
    assert np.all(g['parent_conductance']>=0)


def test_fixed_daughter_amplitude_does_not_preserve_maternal_family_variance():
    f=np.array([.45,.55]);np.testing.assert_allclose(np.dot(f,f),.505,atol=2e-16,rtol=0)
    sigma_capacity=1/np.sqrt(f);sigma_fixed=np.ones(2)
    np.testing.assert_allclose(np.sum((f*sigma_capacity)**2),1.,atol=1e-16)
    np.testing.assert_allclose(np.sum((f*sigma_fixed)**2),.505,atol=1e-16)


def test_noise_intervention_changes_no_ligand_or_deterministic_capacity_law():
    c=cfg();g=transport_matrices();V=g['volumes'];rg=np.random.default_rng(601)
    x=np.broadcast_to(c['initial_cell'],(2,32,4)).copy();F=rg.uniform(.03,.08,(2,32));xi=rg.standard_normal((2,32,3));h=.000625
    capacity=concentration_step(c,x,F,V,g['parent_L'],h,xi,False,'capacity')
    fixed=concentration_step(c,x,F,V,g['parent_L'],h,xi,False,'fixed')
    for a,b in zip(capacity,fixed):np.testing.assert_array_equal(a,b)
    capacity=concentration_step(c,x,F,V,g['parent_L'],h,xi,True,'capacity')
    fixed=concentration_step(c,x,F,V,g['parent_L'],h,xi,True,'fixed')
    np.testing.assert_array_equal(capacity[1],fixed[1])
    assert not np.array_equal(capacity[0][...,:3],fixed[0][...,:3])
    np.testing.assert_array_equal(capacity[0][...,3],fixed[0][...,3])


def test_all_factorial_effects_are_preparation_level_with_registered_resolution_floor():
    r={'geo_capacity':np.ones((2,24),bool),'geo_fixed':np.zeros((2,24),bool),
       'parent_capacity':np.zeros((2,24),bool),'parent_fixed':np.zeros((2,24),bool)}
    effects=factorial_contrasts(r)
    assert len(effects)==5
    assert effects['noise_by_transport_interaction'][0]['mean']==1.
    assert effects['geo_capacity_minus_fixed'][0]['resolved']
    assert not effects['parent_capacity_minus_fixed'][0]['resolved']


def test_manufactured_restoration_full_schema_numeric_gates_and_independent_updates():
    import copy
    from embryo.growing_local_formation import simulate as baseline_simulate,reference
    from embryo.division_mechanism import simulate
    from benchmarks.stage_response.division_mechanism import summarize,geometry_receipt
    from benchmarks.stage_response.division_mechanism_audit import (
        restore_reconstruction,reconstruct_science,reference_reconstruction,numerical_reconstruction,geometry_reconstruction,validate_saved_arrays,
    )
    root=Path(__file__).resolve().parents[1];c=json.loads((root/'docs/division_mechanism_protocol.json').read_text())
    c.update(cells=4,populations=2,duration=.2,division_time=.05,noise_stop=.1,fine_step=.0025,sample_interval=.01,readout_window=.02,readout_times=[.1,.15,.2])
    batch=dict(ids=[0,1],noise_seed=31,bridge_seed=93,branch_seed=47,branch_bridge_seed=119);c['batches']=[batch]
    oldcfg=copy.deepcopy(c);oldcfg['arms']=['undivided','divided']
    initial=dict(x=np.broadcast_to(c['initial_cell'],(2,4,4)).copy(),F=np.full((2,4),c['initial_ligand']),ids=np.arange(2));initial['initial_total']=initial['F'].sum(-1)
    baseline=baseline_simulate(oldcfg,initial,batch);source=restore_reconstruction(baseline,initial);data=simulate(c,source,batch)
    off={k:v.copy() for k,v in initial.items()};off['x']*=np.array([.7,1.05,.9,.8]);off['x'][...,0]*=np.linspace(.8,1.2,4)
    olddet=baseline_simulate(oldcfg,off,batch,noise=False);detsource=restore_reconstruction(olddet,off);det=simulate(c,detsource,batch,noise=False)
    raw=[reference(oldcfg,off,pi,arm,method) for pi in [0,1] for arm in oldcfg['arms'] for method in ['BDF','Radau']]
    for row in raw:row['post_times']=np.r_[c['division_time'],data['times']].tolist()
    refs,index=reference_reconstruction(c,raw);geometry=geometry_reconstruction(c)
    expected=summarize(c,source,data,detsource,det,baseline,olddet,refs,geometry_receipt(c))
    reconstructed=reconstruct_science(c,source,data,baseline)
    assert reconstructed['rows']==expected['rows']
    assert reconstructed['contrasts']==expected['contrasts'] and reconstructed['mismatches']==expected['mismatches']
    for arm in c['arms']:
        assert reconstructed['readouts'][arm].keys()==expected['readouts'][arm].keys()
        for field,value in reconstructed['readouts'][arm].items():np.testing.assert_allclose(value,expected['readouts'][arm][field],atol=1e-14,rtol=1e-14)
    numeric,metadata=numerical_reconstruction(c,source,data,detsource,det,baseline,olddet,refs,geometry)
    assert all(row['passed'] for row in numeric),[row for row in numeric if not row['passed']]
    actual={row['name']:row for row in numeric};registered={row['name']:row for row in expected['checks']};assert actual.keys()==registered.keys()
    for key,value in actual.items():
        assert value['limit']==registered[key]['limit'] and value['passed']==registered[key]['passed']
        np.testing.assert_allclose(value['value'],registered[key]['value'],atol=1e-13,rtol=1e-13)
    for key,value in metadata.items():
        if key=='projection':assert value==expected[key]
        else:np.testing.assert_allclose(value,expected[key],atol=1e-13,rtol=1e-13)
    checks=[]
    def check(name,value,limit=0.):checks.append(dict(name=name,value=float(value),passed=bool(value<=limit)))
    validate_saved_arrays(c,source,data,baseline,check)
    assert all(row['passed'] for row in checks),[row for row in checks if not row['passed']]
    assert len(index)==8 and metadata['reference_comparison_count']==12
    missing,_=numerical_reconstruction(c,source,data,detsource,det,baseline,olddet,[],geometry)
    assert any(row['name']=='reference_coverage' and not row['passed'] for row in missing)
