import copy
import json
from pathlib import Path

import numpy as np
import pytest
from numpy.testing import assert_allclose,assert_array_equal

from benchmarks.stage_response import growing_identity_challenge_audit as audit


def config():
    cfg=json.loads(Path('docs/growing_identity_challenge_protocol.json').read_text());cfg.update(cells=3,populations=1)
    return cfg


def test_capacity_birth_copies_concentrations_but_not_counter_amounts():
    cfg=config();y,m=audit.initial_state(cfg);n=3
    y[7*n:10*n]=2.;y[10*n:13*n]=2.
    m['noise_amount'][:]=.1;m['projection_amount'][:]=.02;m['GNR_origin']-=.12
    audit.mark_amounts(y,m,100)
    z,c=audit.concentration_birth(cfg,y,m);nn=6
    assert_array_equal(z[:4*nn].reshape(n,2,4),np.repeat(y[:4*n].reshape(n,1,4),2,axis=1))
    assert_allclose(z[7*nn:10*nn].reshape(n,2,3).sum(1),2.)
    for key in ['GNR_origin','noise_amount','projection_amount','marker_amount100','production_origin100']:
        assert_allclose(c[key].reshape(n,2,3).sum(1),m[key])
    g,f=audit.normalized_budgets(z,c);assert abs(g).max()<1e-14 and abs(f).max()<1e-14
    broken=copy.deepcopy(c);broken['noise_amount'][:]=0
    assert abs(audit.normalized_budgets(z,broken)[0]).max()>.01


def test_daughter_noise_preserves_capacity_weighted_maternal_component():
    f=.45;rng=np.random.default_rng(7);a=rng.normal(size=(2,3,3));b=rng.normal(size=a.shape)
    child=audit.daughter_normals(a,b,f)
    assert_allclose(np.sqrt(f)*child[:,::2]+np.sqrt(1-f)*child[:,1::2],a,rtol=1e-15,atol=5e-16)
    assert_allclose(np.sqrt(1-f)*child[:,::2]-np.sqrt(f)*child[:,1::2],b,rtol=1e-15,atol=5e-16)


def test_noise_scales_with_inverse_capacity_and_amount_budget_is_exact():
    cfg=config();y,m=audit.initial_state(cfg);y,m=audit.concentration_birth(cfg,y,m)
    n=len(m['capacities']);xi=np.ones((n,3));step=audit.em_step(cfg,y,m,'local',.0001,xi,True)
    x=y[:4*n].reshape(n,4);P,D=audit.regulator_fluxes(cfg,x,y[4*n:5*n]);V=m['capacities']
    expected=np.sqrt(.0001*(P[:,:3]+D[:,:3])*V[:,None]/cfg['omega'])
    assert_allclose(step['noise'],expected,rtol=1e-15,atol=1e-18)
    nextmeta=copy.deepcopy(m);nextmeta['noise_amount']+=step['noise'];nextmeta['projection_amount']+=step['projection']
    g,f=audit.normalized_budgets(step['state'],nextmeta)
    assert abs(g).max()<1e-14 and abs(f).max()<1e-14


def test_receptor_cue_changes_signaling_without_injecting_physical_ligand():
    cfg=config();y,m=audit.initial_state(cfg);m['challenge_parent_index']=np.arange(3)
    a=audit.instantaneous(cfg,y,m,'local',1,False);b=audit.instantaneous(cfg,y,m,'local',1,True)
    assert_array_equal(b['signal'],a['signal']*[1,.25,1])
    assert b['rhs'][4*1+3]<a['rhs'][4*1+3]
    for lo,hi in [(4,5),(13,16)]:assert_array_equal(a['rhs'][lo*3:hi*3],b['rhs'][lo*3:hi*3])


def test_target_selection_intersects_both_windows_and_both_source_clocks():
    cfg=config();B=audit.bounds(cfg['parameters']);x=np.full((2,2,3,2),.5)*B[:2]
    x[:,0,0]=[.95*B[0],.02*B[1]];x[:,0,2]=[.9*B[0],.05*B[1]]
    y=x.copy();y[1,0,0]=[.5*B[0],.5*B[1]]
    target,mask=audit.targets_from_windows(cfg,x,y)
    assert target.tolist()==[2,-1] and mask.sum()==1
    with pytest.raises(ValueError):audit.targets_from_windows(cfg,x[0],y[0])


def test_capacity_opposition_and_external_neighbors_do_not_count_sisters_twice():
    cfg=config();y,m=audit.initial_state(cfg);_,m=audit.concentration_birth(cfg,y,m)
    assert audit.freeze_external_neighbors(m,0).tolist()==[5]
    assert audit.freeze_external_neighbors(m,1).tolist()==[2]
    assert audit.freeze_external_neighbors(m,-1).size==0
    B=audit.bounds(cfg['parameters']);W=np.array([[.95,.02],[.95,.02],[.02,.95],[.02,.95],[.5,.5],[.5,.5]])*B[:2]
    r=audit.opposing_capacity(cfg,W,m['capacities']);assert not r['opposing']
    assert r['G_capacity']==1 and r['N_capacity']==1


def observation_case(late='G'):
    cfg=config();B=audit.bounds(cfg['parameters']);x=np.array([[.95,.02],[.02,.95],[.02,.95]])*B[:2]
    prefix=dict(phase1_ancestor=np.arange(3),phase1_capacities=np.ones(3),phase1_path=np.full(3,''),
        phase1_parent_index=np.full(3,-1),phase1_generation=np.zeros(3),
        window_GN=np.broadcast_to(x,(2,2,2,1,3,2)).copy())
    y,m=audit.initial_state(cfg,np.c_[x,np.ones(3),np.full(3,.2)])
    m['challenge_parent_index']=np.arange(3)
    for t in [100,125,150]:audit.mark_amounts(y,m,t)
    sham=dict(task=dict(context='local',population='undivided',target_parent=0),windows=[])
    for _ in range(3):sham['windows'].append(dict(GN=x.copy(),GNRE=y[:12].reshape(3,4).copy(),state=y.copy(),target=np.arange(3)==0,**copy.deepcopy(m)))
    pulse=copy.deepcopy(sham)
    for wi,w in enumerate(pulse['windows']):
        if wi==0 or late=='N':w['GN'][0]=[.02*B[0],.95*B[1]];w['GNRE'][0,:2]=w['GN'][0]
        w['state'][7*3:10*3]=1000.
    return cfg,prefix,sham,pulse


def test_instruction_requires_actual_opposite_state_and_causal_sham():
    cfg,prefix,sham,pulse=observation_case();B=audit.bounds(cfg['parameters'])
    out=audit.case_pair_observation(cfg,prefix,0,0,sham,pulse)
    assert out['eligible'] and out['effective_instruction'] and out['recovered']
    pulse['windows'][0]['GN'][0]=[.4*B[0],.4*B[1]]
    assert not audit.case_pair_observation(cfg,prefix,0,0,sham,pulse)['opposing_response']
    pulse['windows'][0]['GN'][0]=[.01*B[0],.98*B[1]]
    sham['windows'][0]['GN'][0]=[.09*B[0],.85*B[1]]
    out=audit.case_pair_observation(cfg,prefix,0,0,sham,pulse)
    assert out['opposing_response'] and not out['sham_G150'] and not out['effective_instruction']


def test_inherited_production_and_late_sham_failure_do_not_establish_recovery():
    cfg,prefix,sham,pulse=observation_case();B=audit.bounds(cfg['parameters'])
    for w in pulse['windows'][1:]:w['production_origin150'][:]=1000.
    out=audit.case_pair_observation(cfg,prefix,0,0,sham,pulse)
    assert out['profile_return'] and not out['regenerated_G'] and not out['recovered']
    sham['windows'][2]['GN'][0]=[.02*B[0],.95*B[1]]
    out=audit.case_pair_observation(cfg,prefix,0,0,sham,pulse)
    assert out['eligible'] and out['late_sham_loss'] and not out['recovered']


def test_persistent_instruction_context_alignment_is_descriptive_and_tracks_current_neighbors():
    cfg,prefix,sham,pulse=observation_case(late='N')
    out=audit.case_pair_observation(cfg,prefix,0,0,sham,pulse)
    assert out['persistent_instruction'] and out['context_alignment']
    assert out['fixed_neighbor_current_indices']==[2,1]
    assert 'internal instruction memory' in out['context_alignment_interpretation']


def test_two_registered_report_count_routes_reject_false_values():
    correct=dict(prefix_observations={'shared-undivided':{'rows':[{'capacity_opposing_count':0}]}},grouped_rows=[{'recovered_count':0}])
    routes=[['prefix_observations','shared-undivided','rows',0,'capacity_opposing_count'],['grouped_rows',0,'recovered_count']]
    for route in routes:
        false=copy.deepcopy(correct);value=false
        for k in route[:-1]:value=value[k]
        value[route[-1]]+=1
        book=audit.CheckBook();audit.compare(book,'reported',false,correct)
        expected='reported/'+'/'.join(map(str,route))
        assert any(r['name']==expected for r in book.receipt()['failed_checks'])


def test_top_audit_reports_both_integrity_and_output_failures_without_solves(monkeypatch,tmp_path):
    (tmp_path/'registration.json').write_text(json.dumps(dict(scope='manufactured')))
    (tmp_path/'result.json').write_text('{}')
    def bad(*args):raise ValueError('manufactured malformed metadata')
    called=[]
    def output(*args):called.append(True);raise KeyError('missing saved output')
    monkeypatch.setattr(audit,'provenance',bad);monkeypatch.setattr(audit,'audit_outputs',output)
    out=audit.audit(tmp_path)
    assert called and not out['qualified'] and out['new_integrations']==out['new_root_searches']==0
    assert any('provenance/exception' in r['name'] for r in out['failed_checks'])
    assert any('outputs/exception' in r['name'] for r in out['failed_checks'])


def test_independent_source_inventory_covers_actual_dynamic_freeze(tmp_path):
    from benchmarks.stage_response.growing_identity_challenge import source_names
    cfg=config();(tmp_path/'precheck.json').write_text('{}')
    class Finished(Exception):pass
    for paths in [cfg['registration_paths'],dict(protocol='docs/new-cohort.json',precheck='docs/new-check.json',method='docs/new-method.md')]:
        cfg['registration_paths']=paths
        (tmp_path/'sources.json').write_text(json.dumps({name:'0'*64 for name in source_names(**paths)}))
        observed=[]
        def check(name,value,*args):
            if name=='provenance/source_coverage':observed.append(bool(value));raise Finished
        with pytest.raises(Finished):audit.provenance(cfg,tmp_path,check)
        assert observed==[False]
