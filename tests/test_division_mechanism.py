"""Manufactured prefix restore, noise-factorization and deterministic lifts."""
import copy,json
from pathlib import Path
import numpy as np
import pytest
from numpy.testing import assert_allclose
from embryo.division_mechanism import Ensemble,extract_source,simulate,validate
from embryo.growing_local_formation import simulate as local_simulate,reference
from benchmarks.stage_response.division_mechanism import summarize,references,geometry_receipt,merge
ROOT=Path(__file__).parents[1]
CFG=json.loads((ROOT/'docs/division_mechanism_protocol.json').read_text())

def small():
    c=copy.deepcopy(CFG);c.update(cells=4,populations=2,duration=.2,division_time=.05,noise_stop=.1,fine_step=.0025,sample_interval=.01,readout_window=.02,readout_times=[.1,.15,.2]);c['batches']=[dict(ids=[0,1],noise_seed=31,bridge_seed=93,branch_seed=47,branch_bridge_seed=119)]
    old=dict(c,arms=['undivided','divided'],context='local');initial=dict(x=np.broadcast_to(c['initial_cell'],(2,4,4)).copy(),F=np.full((2,4),c['initial_ligand']),ids=np.arange(2));initial['initial_total']=initial['F'].sum(-1)
    return c,old,initial

def test_restored_capacity_noise_geometric_manufactured_arm_replays_old_divided_bitwise():
    c,old,i=small();baseline=local_simulate(old,i,c['batches'][0]);source=extract_source(baseline,i);c['arm_settings']['geo_fixed']['noise']='capacity';new=simulate(c,source,c['batches'][0])
    for field in ['state','ligand','block_GN','integral_GN','production','degradation','window_GN','old_state','old_ligand']:assert np.array_equal(new[field][:,:,0],baseline['divided_'+field]),field
    for field in ['hits','correction','upper_hits','weighted_hits','weighted_correction','noise_hits','noise_correction','noise_weighted_hits','noise_weighted_correction']:assert np.array_equal(new[field][:,0],baseline['divided_'+field]),field
    for field in ['class_hits','class_correction','class_noise_hits','class_noise_correction']:assert np.array_equal(new[field][:,0],baseline['divided_'+field]),field
    assert np.array_equal(new['last_xi'],baseline['divided_last_xi'])
    for field in ['coarse_xi','temporal_bridge','branch_xi','branch_temporal_bridge']:assert np.array_equal(new[field],baseline[field]),field
    assert np.array_equal(new['resume_coarse_xi'],baseline['event_coarse_xi']);assert np.array_equal(new['resume_temporal_bridge'],baseline['event_temporal_bridge'])

def test_exact_restore_keeps_physical_capacities_and_maternal_history_once():
    c,old,i=small();b=local_simulate(old,i,c['batches'][0]);source=extract_source(b,i);s=Ensemble(c,source,[0,1],0)
    assert np.array_equal(s.V,np.tile([.45,.55],4));assert np.array_equal(s.x[0],np.repeat(source['x'][0],2,axis=1))
    assert np.array_equal(s.hits,np.broadcast_to(source['hits'][0],s.hits.shape));assert s.cell_steps==source['cell_steps'][0]
    assert not s.class_hits.any();assert np.array_equal(s.P[0],source['production'][0]);assert np.array_equal(s.initial_total,i['initial_total'])
    assert_allclose(s.inverse[0],1/c['omega'],atol=0,rtol=0);assert_allclose(s.inverse[1,0],(1/c['omega'])/s.V,atol=0,rtol=0);assert_allclose(s.inverse[2],1/c['omega'],atol=0,rtol=0)

def test_unit_and_capacity_noise_use_same_draws_and_direct_intended_amplitudes():
    c,old,i=small();source=extract_source(local_simulate(old,i,c['batches'][0]),i);s=Ensemble(c,source,[0,1],0);z=np.full((2,8,3),.3);dt=1e-6
    before=s.x.copy();quiet=Ensemble(c,source,[0,1],0);quiet.step(dt,z,False);s.step(dt,z,True);delta=s.x[...,:3]-quiet.x[...,:3]
    assert_allclose(delta[1],delta[2]/np.sqrt(s.V)[None,:,None],atol=5e-16,rtol=1e-11)
    assert_allclose(delta[0],delta[2],atol=0,rtol=0)
    for ai in range(3):assert abs((s.F[ai]*s.V).sum(-1)-s.initial_total-s.P[ai]+s.D[ai]).max()<1e-14

def test_noiseless_parent_control_lifts_old_undivided_and_geometric_replays_divided():
    c,old,i=small();i['x']*=np.array([.7,1.05,.9,.8]);i['F']*=np.linspace(.6,1.4,4);i['initial_total']=i['F'].sum(-1);b=local_simulate(old,i,c['batches'][0],noise=False);new=simulate(c,extract_source(b,i),c['batches'][0],noise=False)
    for field in ['state','ligand','integral_GN']:
        assert np.array_equal(new[field][:,:,0],b['divided_'+field]),field
        expected=np.repeat(b['undivided_'+field],2,axis=3)
        assert_allclose(new[field][:,:,1],expected,atol=5e-15,rtol=0);assert_allclose(new[field][:,:,2],expected,atol=5e-15,rtol=0)
    assert not new['last_noise_on'].any() and not new['resume_coarse_xi'].any()

def test_summary_full_schema_and_reused_reference_provenance(tmp_path):
    c,old,i=small();batch=c['batches'][0];b=local_simulate(old,i,batch);source=extract_source(b,i);new=simulate(c,source,batch)
    off={k:v.copy() for k,v in i.items()};off['x']*=np.array([.7,1.05,.9,.8]);off['F']*=np.linspace(.6,1.4,4);off['initial_total']=off['F'].sum(-1);od=local_simulate(old,off,batch,noise=False);ds=extract_source(od,off);det=simulate(c,ds,batch,noise=False)
    rows=[reference(old,off,pi,arm,method) for pi in [0,1] for arm in ['undivided','divided'] for method in ['BDF','Radau']]
    for row in rows:row['post_times']=np.r_[c['division_time'],new['times']].tolist()
    (tmp_path/'references.json').write_text(json.dumps(rows));c['source']['root']=str(tmp_path);refs,index=references(c);r=summarize(c,source,new,ds,det,b,od,refs,geometry_receipt(c))
    assert r['numerical_pass'],[x for x in r['checks'] if not x['passed']];assert len(index)==8 and r['reference_unique_source_count']==8 and r['reference_comparison_count']==12
    assert set(r['readouts'])==set(c['arms']) and len(r['contrasts'])==5
    absent=summarize(c,source,new,ds,det,b,od,[],geometry_receipt(c));assert not absent['numerical_pass']
    broken={k:v.copy() for k,v in new.items()};broken['event_after_state'][0,0,0,0,0]+=1e-4;bad=summarize(c,source,broken,ds,det,b,od,refs,geometry_receipt(c));assert not bad['numerical_pass']


def test_population_merge_preserves_post_arm_axes_and_common_metadata(tmp_path):
    c,old,i=small();b=local_simulate(old,i,c['batches'][0]);source=extract_source(b,i);c['batches']=[dict(c['batches'][0],ids=[0]),dict(c['batches'][0],ids=[1])]
    for bi,batch in enumerate(c['batches']):np.savez_compressed(tmp_path/f'batch-{bi}.npz',**simulate(c,source,batch))
    merged=merge(tmp_path,c);assert merged['state'].shape==(2,15,3,2,8,4);assert merged['class_hits'].shape==(2,3,2,2,4);assert merged['cell_time'].shape==(2,3);assert merged['class_capacities'].shape==(2,2)


def test_misaligned_or_changed_partition_stops_before_running():
    c,old,i=small();c['division_time']=.051
    with pytest.raises(ValueError):validate(c)
    c,old,i=small();c['daughter_fractions']=[.5,.5]
    with pytest.raises(ValueError):validate(c)
