"""Manufactured conservation, branching, exact replay and opportunity checks."""
import copy,json
from pathlib import Path
import numpy as np
import pytest
from numpy.testing import assert_allclose
from embryo.growing_profile_formation import Ensemble,daughter_draws,simulate,ARRAY_STATS
from embryo.formation_feedback_control import simulate as baseline_simulate
from embryo.noise_formation import cell_terms
from benchmarks.stage_response.growing_profile_formation import classify,paired,merge
ROOT=Path(__file__).parents[1]
CFG=json.loads((ROOT/'docs/growing_profile_formation_protocol.json').read_text())
BASE=json.loads((ROOT/'docs/formation_feedback_control_protocol.json').read_text())

def small():
    cfg=copy.deepcopy(CFG);cfg.update(cells=4,populations=2,duration=.2,division_time=.05,noise_stop=.1,fine_step=.0025,sample_interval=.01,readout_window=.02,readout_times=[.1,.15,.2])
    cfg['batches']=[dict(ids=[0,1],noise_seed=31,bridge_seed=93,branch_seed=47,branch_bridge_seed=119)]
    initial=dict(x=np.broadcast_to(cfg['initial_cell'],(2,4,4)).copy(),F=np.full((2,4),cfg['initial_ligand']),ids=np.arange(2));initial['initial_total']=initial['F'].sum(-1)
    return cfg,initial

def baseline_cfg(cfg):
    old=copy.deepcopy(BASE)
    for key in ['cells','populations','duration','noise_stop','fine_step','sample_interval','readout_window','readout_times']:old[key]=cfg[key]
    return old

def test_both_undivided_steps_replay_old_intact_bitwise_all_fields():
    cfg,initial=small();data=simulate(cfg,initial,cfg['batches'][0]);old=baseline_simulate(baseline_cfg(cfg),initial,cfg['batches'][0])
    for field in ['state','ligand','block_GN','production','degradation']:assert np.array_equal(np.concatenate([data['prefix_'+field],data['undivided_'+field]],axis=1),old[field][:,:,0]),field
    for field in ['window_GN','old_state','old_ligand']:assert np.array_equal(data['undivided_'+field],old[field][:,:,0]),field
    for field in ['hits','correction','upper_hits']:assert np.array_equal(data['undivided_'+field],old[field][:,0]),field
    assert np.array_equal(data['undivided_last_xi'],old['last_xi']);assert np.array_equal(data['temporal_bridge'],old['last_bridge'])

def test_event_exact_copy_and_every_mother_conservation_with_once_only_counters():
    cfg,initial=small();s=Ensemble(cfg,initial,[0,1]);s.step(.0025,np.full((2,4,3),-1000.),True);child=s.fork();V=child.V.reshape(4,2)
    assert np.array_equal(child.x,np.repeat(s.x,2,axis=1));assert np.array_equal(child.F,np.repeat(s.F,2,axis=1))
    assert_allclose((child.x.reshape(2,4,2,4)*V[None,:,:,None]).sum(2),s.x,atol=1e-14,rtol=0)
    assert_allclose((child.F.reshape(2,4,2)*V).sum(2),s.F,atol=1e-14,rtol=0)
    for field in ARRAY_STATS:assert np.array_equal(getattr(child,field),getattr(s,field)),field
    assert child.cell_steps==s.cell_steps and child.cell_time==s.cell_time
    assert not child.class_hits.any() and np.array_equal(child.class_capacities,[.45,.55])
    assert child.P is not s.P and child.initial_total is not s.initial_total

def test_orthogonal_rotation_is_unit_variance_and_preserves_capacity_maternal_increment():
    f=.45;basis=np.eye(2);matrix=np.array([[np.sqrt(f),np.sqrt(1-f)],[np.sqrt(1-f),-np.sqrt(f)]])
    assert_allclose(matrix@matrix.T,basis,atol=2e-16,rtol=0)
    maternal=np.arange(24.).reshape(2,4,3)/13;branch=np.flip(maternal,axis=1)+.3;draws=daughter_draws(maternal,branch,[f,1-f]);V=np.tile([f,1-f],4)
    increments=draws/np.sqrt(V)[None,:,None]
    weighted=(increments.reshape(2,4,2,3)*np.array([f,1-f])[None,None,:,None]).sum(2)
    assert_allclose(weighted,maternal,atol=5e-16,rtol=0)
    difference=increments[:,::2]-increments[:,1::2]
    assert_allclose(difference,branch/np.sqrt(f*(1-f)),atol=1e-15,rtol=0)

def test_volume_scaled_langevin_step_matches_manufactured_amount_increment():
    cfg,initial=small();s=Ensemble(cfg,initial,[0,1]);child=s.fork();old=child.x.copy();dt=1e-6;xi=np.full((2,4,3),.3);eta=np.full_like(xi,-.17)
    pg,dg,pn,dn,pr,dr,de=cell_terms(cfg['parameters'],*np.moveaxis(s.x,-1,0),s.F);prod=np.stack([pg,pn,pr],-1);loss=np.stack([dg,dn,dr],-1)
    s.step(dt,xi,True);child.step(dt,daughter_draws(xi,eta,cfg['daughter_fractions']),True)
    weighted=(child.x[...,:3].reshape(2,4,2,3)*np.array([.45,.55])[None,None,:,None]).sum(2)
    assert_allclose(weighted,s.x[...,:3],atol=5e-16,rtol=0)
    drift=dt*(prod-loss);expected=np.sqrt(dt*(prod+loss)/cfg['omega'])*eta/np.sqrt(.45*.55)
    assert_allclose(child.x[:,::2,:3]-child.x[:,1::2,:3],expected,atol=8e-16,rtol=0)
    assert_allclose((child.x[...,:3]-old[...,:3]-np.repeat(drift,2,axis=1))*child.V[None,:,None],np.sqrt(dt*(np.repeat(prod+loss,2,axis=1))*((1/cfg['omega'])*child.V)[None,:,None])*daughter_draws(xi,eta,cfg['daughter_fractions']),atol=2e-16,rtol=0)

def test_branch_draws_begin_after_event_and_reconstruct_last_noise_marker():
    cfg,initial=small();data=simulate(cfg,initial,cfg['batches'][0]);b=cfg['batches'][0];r=np.random.Generator(np.random.PCG64(b['noise_seed']));z=np.random.Generator(np.random.PCG64(b['bridge_seed']));e=np.random.Generator(np.random.PCG64(b['branch_seed']));ez=np.random.Generator(np.random.PCG64(b['branch_bridge_seed']))
    for k in range(1,round(cfg['noise_stop']/(2*cfg['fine_step']))+1):
        xi=r.standard_normal((2,4,3));zeta=z.standard_normal((2,4,3))
        if np.isclose(k*2*cfg['fine_step'],cfg['division_time']):assert np.array_equal(data['event_coarse_xi'],xi);assert np.array_equal(data['event_temporal_bridge'],zeta)
        if k*2*cfg['fine_step']>cfg['division_time']:eta=e.standard_normal((2,4,3));bridge=ez.standard_normal((2,4,3))
    assert np.array_equal(data['branch_xi'][0],eta);assert np.array_equal(data['branch_temporal_bridge'][0],bridge)
    assert np.array_equal(data['divided_last_xi'][1,0],daughter_draws(xi,eta,cfg['daughter_fractions']))
    assert np.array_equal(data['divided_last_xi'][0,0],daughter_draws((xi-zeta)/np.sqrt(2),(eta-bridge)/np.sqrt(2),cfg['daughter_fractions']))
    assert (data['branch_xi'][1:]==0).all()

def test_actual_opportunities_and_capacity_class_totals_never_duplicate_prefix():
    cfg,initial=small();data=simulate(cfg,initial,cfg['batches'][0])
    for arm,n in [('undivided',4),('divided',8)]:
        t=4*.05+n*.15;noise_t=4*.05+n*.05
        assert_allclose(data[arm+'_cell_time'],t,atol=5e-16,rtol=0);assert_allclose(data[arm+'_noise_cell_time'],noise_t,atol=2e-16,rtol=0)
        for field in ['hits','correction','noise_hits','noise_correction']:assert_allclose(data[arm+'_class_'+field].sum(2),data[arm+'_'+field]-data['prefix_'+field],atol=1e-14,rtol=0)
        assert_allclose(data[arm+'_class_cell_time'].sum(-1),n*.15,atol=5e-16,rtol=0)
    assert data['prefix_state'].shape==(2,5,2,4,4) and data['divided_state'].shape==(2,15,2,8,4)

def test_noiseless_copy_division_preserves_full_dynamics_and_budget():
    cfg,initial=small();initial['x']*=np.array([.7,1.05,.9,.8]);initial['x'][...,0]*=np.linspace(.8,1.2,4)
    data=simulate(cfg,initial,cfg['batches'][0],noise=False)
    for field in ['state','ligand','integral_GN']:assert_allclose(data['divided_'+field],np.repeat(data['undivided_'+field],2,axis=3),atol=3e-15,rtol=0)
    for arm in ['undivided','divided']:
        Q=(data[arm+'_ligand']*data['capacities_'+arm]).sum(-1);assert abs(Q-initial['initial_total']-data[arm+'_production']+data[arm+'_degradation']).max()<1e-15
        assert not data[arm+'_correction'].any()


def test_primary_capacity_rule_allows_mixed_families_and_preserves_coactive_fraction():
    cfg,initial=small();data=simulate(cfg,initial,cfg['batches'][0],noise=False);B=np.array([2.202,1.856])
    data['divided_window_GN'][:]=B*.4
    data['divided_window_GN'][:,:,:,[0,2,4,6]]=B*[.01,.99]
    data['divided_window_GN'][:,:,:,[1,3,5,7]]=B*[.99,.01]
    result=classify(cfg,data);d=result['readouts']['divided']
    # N capacity1.8<2 despite4N cells: rawcellcriterion cannot substitute for capacity.
    assert np.asarray(d['raw_opposing']).all() and not np.asarray(d['capacity_opposing']).any();assert not np.asarray(d['family_opposing']).any()
    assert not paired(np.zeros(24))['resolved'];assert paired(np.r_[np.ones(12),np.zeros(12)])['resolved']
    data['divided_window_GN'][:,:,:,:5]=B*[.01,.99];data['divided_window_GN'][:,:,:,5:]=B*[.99,.01]
    result=classify(cfg,data);d=result['readouts']['divided']
    assert not np.asarray(d['capacity_opposing']).any() # only1.55Gcapacity, stillvisible.


def test_temporal_and_spatial_bridge_commute():
    xi=np.arange(12.).reshape(1,4,3)/9;z=xi*.7+.2;eta=-xi+.3;ez=xi*.2-.4;f=[.45,.55]
    a=(daughter_draws(xi,eta,f)+daughter_draws(z,ez,f))/np.sqrt(2);b=daughter_draws((xi+z)/np.sqrt(2),(eta+ez)/np.sqrt(2),f)
    assert_allclose(a,b,atol=5e-16,rtol=0)


def test_invalid_event_or_clock_is_rejected_before_output():
    cfg,initial=small();cfg['division_time']=.051
    with pytest.raises(ValueError):simulate(cfg,initial,cfg['batches'][0])
    cfg,initial=small();cfg['readout_times'][0]=.05
    with pytest.raises(ValueError):simulate(cfg,initial,cfg['batches'][0])


def test_summary_workflow_qualifies_manufactured_pair_and_preserves_failed_replay():
    from embryo.formation_feedback_control import reference
    from benchmarks.stage_response.growing_profile_formation import summarize
    cfg,initial=small();batch=cfg['batches'][0];oldcfg=baseline_cfg(cfg);data=simulate(cfg,initial,batch);old=baseline_simulate(oldcfg,initial,batch)
    off={k:v.copy() for k,v in initial.items()};off['x']*=np.array([.7,1.05,.9,.8]);off['x'][...,0]*=np.linspace(.8,1.2,4);det=simulate(cfg,off,batch,noise=False)
    refs=[reference(oldcfg,off,pi,'intact',method) for pi in [0,1] for method in ['BDF','Radau']]
    # The shortened decimal clock has equivalent float representations; actual study clocks are integers.
    for row in refs:row['times']=np.r_[0.,data['prefix_times'],data['post_times']].tolist()
    r=summarize(cfg,initial,data,off,det,refs,old);assert r['numerical_pass'],[c for c in r['checks'] if not c['passed']]
    changed={k:v.copy() for k,v in data.items()};changed['undivided_state'][0,0,0,0,0]+=1e-6
    failed=summarize(cfg,initial,changed,off,det,refs,old);assert not failed['numerical_pass'];assert not failed['baseline_replay']['state']
    absent=summarize(cfg,initial,data,off,det,[],old);assert not absent['numerical_pass'];assert any(c['name']=='reference_coverage' and not c['passed'] for c in absent['checks'])


def test_merge_keeps_population_axis_and_class_metadata_separate(tmp_path):
    cfg,initial=small();cfg['batches']=[dict(cfg['batches'][0],ids=[0]),dict(cfg['batches'][0],ids=[1])]
    for i,batch in enumerate(cfg['batches']):np.savez_compressed(tmp_path/f'batch-{i}.npz',**simulate(cfg,initial,batch))
    merged=merge(tmp_path,cfg);assert merged['prefix_state'].shape==(2,5,2,4,4);assert merged['divided_class_hits'].shape==(2,2,2,4)
    assert np.array_equal(merged['ids'],[0,1]);assert np.array_equal(merged['divided_class_capacities'],[[.45,.55],[.45,.55]])


def test_mixed_families_can_form_primary_pattern_at_fixed_capacity():
    cfg,initial=small();cfg['cells']=16;initial['x']=np.broadcast_to(cfg['initial_cell'],(2,16,4)).copy();initial['F']=np.full((2,16),cfg['initial_ligand']);initial['initial_total']=initial['F'].sum(-1)
    data=simulate(cfg,initial,cfg['batches'][0],noise=False);B=np.array([2.202,1.856]);data['divided_window_GN'][:]=B*.4
    data['divided_window_GN'][:,:,:,0:10:2]=B*[.01,.99];data['divided_window_GN'][:,:,:,1:10:2]=B*[.99,.01]
    d=classify(cfg,data)['readouts']['divided'];assert np.asarray(d['capacity_opposing']).all();assert not np.asarray(d['family_opposing']).any()
    assert (np.asarray(d['capacity_fractions'])[...,2]>0).all()
