import copy
import json
from pathlib import Path

import numpy as np
import pytest
from numpy.testing import assert_allclose

from benchmarks.stage_response import communication_identity_audit as audit


def protocol():
    return json.loads(Path('docs/communication_identity_protocol.json').read_text())


def test_classifier_thresholds_and_nonidentity_coexpression():
    B = np.array([2.,3.])
    assert np.array_equal(audit.bands(np.array([[0.,3.],[2.,0.],[1.,1.5],[.2,.3]]),B),[0,1,2,3])


def test_checkbook_aggregates_without_hiding_failed_location():
    book = audit.CheckBook()
    book('causal/c0-01-mode/phase0_rhs',1e-13,1e-10)
    book('causal/c1-23-mode/phase4_rhs',2e-13,1e-10)
    book('reported/robust_rows/0/count',1,0)
    result = book.receipt()
    assert result['check_count'] == 3 and len(result['checks']) == 2
    assert result['checks'][0]['performed_count'] == 2
    assert result['failed_checks'][0]['name'] == 'reported/robust_rows/0/count'
    assert not result['passed']
    book('nan',np.nan,1.)
    assert not book.receipt()['checks'][-1]['passed']


def test_effects_use_twenty_four_preparations_not_cell_count():
    a = np.r_[np.ones(6,bool),np.zeros(18,bool)]; b = np.zeros(24,bool)
    row = audit.effect_row(a,b)
    assert row['paired_mean'] == .25 and row['resolved'] and row['decision'] == 1
    assert row['gained_ids'] == list(range(6))
    a[5] = False
    assert not audit.effect_row(a,b)['resolved']
    with pytest.raises(ValueError): audit.effect_row([True],[False])


def test_older_state_map_receipt_requires_every_explicit_replay_field():
    result = dict(complete=True,numerical_pass=True)
    old = dict(passed=True)
    verified = dict(passed=True,scientific_replay_exact=True,live_and_snapshot_hashes_match=True)
    assert audit.reference_qualified('state_map',result,old,verified)
    for name in verified:
        assert not audit.reference_qualified('state_map',result,old,dict(verified,**{name:False}))
    with pytest.raises(KeyError): audit.reference_qualified('fresh',result,old,verified)
    with pytest.raises(KeyError): audit.reference_qualified('state_map',result,old,dict(passed=True))
    assert audit.reference_qualified('fresh',result,dict(qualified=True),verified)


@pytest.mark.parametrize('context',['shared','local','autocrine','common'])
def test_formation_saved_update_budgets_and_tamper_rejection(context):
    from embryo.communication_formation import simulate
    cfg = protocol(); f = dict(cfg['formation'],**{k:cfg[k] for k in ['parameters','ligand_parameters','initial_cell','common_signal']})
    f.update(cells=3,populations=2,duration=2.,fine_step=.00625,noise_stop=1.,
             sample_interval=.125,readout_times=[1.,1.5,2.],readout_window=.25,
             batches=[dict(ids=[0,1],noise_seed=17,bridge_seed=18)])
    data = simulate(f,f['batches'][0],context)
    limits = dict(cfg['formation_limits'],fine_coarse_band_fraction=1.,fine_coarse_mean_GN=1.,
                  retained_fraction_step_difference=1.,projection_hit_fraction=1.,normalized_projection_rate=1.)
    book = audit.CheckBook(); audit.audit_formation(f,data,context,book,limits)
    assert book.receipt()['passed'],book.receipt()['failed_checks']
    broken = {k:v.copy() for k,v in data.items()}
    broken['sample_last_xi'][0,1,0,0,0] += 1.
    book = audit.CheckBook(); audit.audit_formation(f,broken,context,book,limits)
    assert not book.receipt()['passed']
    assert any('/random/' in r['name'] for r in book.receipt()['failed_checks'])


@pytest.mark.parametrize('mode',['local_replay','local_mean_replay','local_floor_replay','shared_replay'])
def test_paired_causal_rates_and_conservative_physical_receiver(mode):
    from embryo.ligand_context_mechanism import Equations,initialize
    cfg = protocol(); c = dict(cfg['causal'],**{k:cfg[k] for k in ['parameters','ligand_parameters','initial_cell','common_signal']})
    c.update(cells=3,limits=cfg['causal_limits'])
    x = np.array([[.8,1.2,2.,.2],[.9,1.1,2.1,.21],[.7,1.3,1.9,.19]])
    F = np.array([.05,.065,.08]); V = np.array([.8,1.,1.2])
    y,meta = initialize(x,F,V); eq = Equations(c,meta,mode)
    y[16*3:16*3+12] *= .97
    expected = audit.paired_rates(c,y,V,mode)
    assert_allclose(eq.rhs(0.,y),expected,rtol=2e-14,atol=1e-14)
    assert abs(expected[15*3:16*3].sum()) < 1e-15
    assert abs(expected[-3:].sum()) < 1e-15
    altered = y.copy(); altered[16*3:] *= .98
    assert_allclose(audit.paired_rates(c,altered,V,mode)[:16*3],expected[:16*3],rtol=0,atol=0)


def test_manufactured_causal_save_contract_and_ligand_tamper():
    from embryo.ligand_context_mechanism import solve_case
    cfg = protocol(); c = dict(cfg['causal'],**{k:cfg[k] for k in ['parameters','ligand_parameters','initial_cell','common_signal']})
    c.update(cells=3,populations=1,duration=2.,division_times=[.5,1.25],rewire_start=.75,
             rewire_end=1.,segments=[0.,.5,.75,1.,1.25,2.],readout_times=[.4,1.,1.5,2.],
             readout_window=.1,sample_interval=.05,permutation=[2,0,1],limits=cfg['causal_limits'])
    x = np.array([[.8,1.2,2.,.2],[.9,1.1,2.1,.21],[.7,1.3,1.9,.19]])
    initial = dict(x=x[None,None],F=np.full((1,1,3),.062),capacities=np.array([.8,1.,1.2]))
    task = dict(source_clock=0,pi=0,context='local_mean_replay',count='undivided',solver='Radau',key='c0-00-local_mean_replay-undivided-Radau')
    data,_ = solve_case(c,initial,0,0,task['context'],'undivided','Radau')
    book = audit.CheckBook(); audit.audit_causal_case(c,initial,task,data,book,cfg['causal_limits'])
    assert book.receipt()['passed'],book.receipt()['failed_checks']
    broken = copy.deepcopy(data); broken['phase0_signal'][0,0] += .001
    book = audit.CheckBook(); audit.audit_causal_case(c,initial,task,broken,book,cfg['causal_limits'])
    assert not book.receipt()['passed']
    assert any(r['name'].endswith('phase0_signal') for r in book.receipt()['failed_checks'])


def test_full_manufactured_formation_stage_reconstructs_readouts_references_and_tamper(tmp_path,monkeypatch):
    from tests.test_communication_formation import fixture
    from tests.test_communication_formation_readouts import InlinePool
    from embryo.fresh_identity_formation import simulate as parent_simulate
    from benchmarks.stage_response import communication_formation as producer
    cfg,batch = fixture(); top = protocol()
    parent = tmp_path/'parent'; parent.mkdir()
    np.savez_compressed(parent/'formation.npz',**parent_simulate(cfg,batch))
    ref = dict(root=str(parent),hashes={'formation.npz':audit.sha(parent/'formation.npz')})
    top['references']['fresh'] = ref
    top['formation'] = {k:v for k,v in cfg.items() if k not in ['parameters','ligand_parameters','initial_cell','common_signal']}
    top['formation'].update(batches=[batch],workers=1,root_reference=ref)
    for field in ['parameters','ligand_parameters','initial_cell','common_signal']: top[field] = cfg[field]
    flat = audit.flat_config(top,'formation')
    monkeypatch.setattr(producer,'ProcessPoolExecutor',InlinePool)
    root = tmp_path/'study'; root.mkdir(); producer.produce_stage(flat,root)
    book = audit.CheckBook(); result = audit.audit_formation_stage(top,root,book)
    assert result['complete'] and book.receipt()['passed'],book.receipt()['failed_checks']
    path = root/'formation'/'result.json'; bad = json.loads(path.read_text())
    bad['robust_rows'][0]['retained_both_clocks_count'] += 1
    path.write_text(json.dumps(bad))
    book = audit.CheckBook(); audit.audit_formation_stage(top,root,book)
    assert any(r['name'] == 'formation/reported/robust_rows/0/retained_both_clocks_count' for r in book.receipt()['failed_checks'])
    bad.pop('observations'); bad['numerical_pass'] = False
    bad['checks'].append(dict(name='manufactured_failure',value=1.,limit=0.,passed=False))
    path.write_text(json.dumps(bad))
    book = audit.CheckBook(); failed = audit.audit_formation_stage(top,root,book)
    assert failed['complete'] and not failed['producer_pass'] and not book.receipt()['passed']
    assert any(r['name'].endswith('/present') for r in book.receipt()['failed_checks'])


def test_floor_jacobian_uses_recorded_second_order_one_sided_probes_at_kink():
    from embryo.ligand_context_mechanism import Equations,initialize
    cfg = protocol(); c = audit.flat_config(cfg,'causal'); c['cells'] = 3
    x = np.array([[.8,1.2,2.,.2],[.9,1.1,2.1,.21],[.7,1.3,1.9,.19]])
    step = 1e-6*c['common_signal']; F = c['signal_floor']+np.array([0.,.25*step,-.25*step])
    y,meta = initialize(x,F,np.ones(3)); eq = Equations(c,meta,'local_floor_replay')
    finite,notes = audit.paired_physical_jacobian(c,y,np.ones(3),'local_floor_replay')
    indices = np.r_[np.arange(15),48+np.arange(15)]
    expected = eq.jacobian(0.,y).toarray()[np.ix_(indices,indices)]
    assert_allclose(finite,expected,rtol=0,atol=c['limits']['independent_jacobian'])
    assert [r['side'] for r in notes] == ['left','right','left']
    assert notes[0]['inactive_at_equality'] and notes[0]['distance'] == 0.
    assert all(r['order'] == 2 and r['distance'] <= r['step'] for r in notes)
