import copy
import json
from pathlib import Path

import numpy as np
import pytest

from embryo import growing_identity_prefix as prefix
from embryo import growing_identity_challenge as kernel
from benchmarks.stage_response import growing_identity_challenge as runner
from benchmarks.stage_response import growing_identity_challenge_readouts as readouts
from benchmarks.stage_response import growing_identity_challenge_audit as audit


def config():
    cfg=json.loads(Path('docs/growing_identity_challenge_protocol.json').read_text())
    cfg.update(cells=3,populations=2,fine_step=.03125,workers=1,maximum_case_paths=64,maximum_segments=192)
    cfg['batches']=[dict(ids=[0],noise_seed=51,bridge_seed=52,branch_seed=53,branch_bridge_seed=54),
        dict(ids=[1],noise_seed=55,bridge_seed=56,branch_seed=57,branch_bridge_seed=58)]
    return cfg


@pytest.fixture(scope='module')
def batches():
    cfg=config();return cfg,[prefix.simulate(cfg,batch) for batch in cfg['batches']]


def test_registered_path_inventory_is_dynamic():
    names=runner.source_names(False,protocol='docs/other.json',precheck='docs/other-precheck.json',method='docs/other.md')
    assert 'docs/other.json' in names and 'docs/other.md' in names
    assert runner.PROTOCOL not in names and runner.PRECHECK not in names
    assert 'docs/other-precheck.json' not in names
    assert len(names)==len(set(names))


def test_all_batch_axes_merge_and_event_stays_exact(tmp_path,batches):
    cfg,outputs=batches;runner.validate(cfg)
    for bi,data in enumerate(outputs):
      for (context,count),out in data.items():np.savez_compressed(tmp_path/f'prefix-{context}-{count}-batch-{bi}.npz',**out)
    for context in cfg['contexts']:
     for count in cfg['counts']:
        merged=runner.merge_prefix(cfg,tmp_path,context,count)
        assert merged['phase0_state'].shape[3]==merged['phase1_state'].shape[3]==2
        assert merged['phase1_first_xi'].shape[1]==2
        assert merged['phase0_first_old_state'].shape[2]==2
        assert merged['window_GN'].shape[3]==2
        for bi,data in enumerate(outputs):
            out=data[(context,count)]
            assert np.array_equal(merged['phase1_state'][:,:,:,bi:bi+1],out['phase1_state'])
        book=audit.CheckBook();audit.audit_prefix(cfg,merged,context,count,book)
        # This intentionally large synthetic step can exceed the registered
        # projection opportunity gate. It must fail transparently, while every
        # receipt, stream, event and conservation check remains valid.
        failures=book.receipt()['failed_checks']
        assert all('projection' in row['name'] for row in failures),failures
        gates=runner.prefix_checks(cfg,merged)
        # Coarse fixture is not qualified scientific data. Structural receipts,
        # exact updates and budgets must still pass at this deliberately large h.
        mandatory=[g for g in gates if any(s in g['name'] for s in ['/sample_','/birth/','budget','/window/','initial_'])]
        assert mandatory and all(g['passed'] for g in mandatory),[g for g in mandatory if not g['passed']]


def test_vectorized_receipt_matches_independent_em_formula():
    cfg=config();n=3;x=np.array(cfg['initial_cell'])[None]*np.array([.9,1.,1.1])[:,None]
    F=cfg['initial_ligand']*np.array([1.1,1.,.9]);y,meta=kernel.initialize(x,F)
    xi=np.arange(9.).reshape(n,3)/9;V=meta['capacities']
    for context in cfg['contexts']:
        geometry=audit.geometry(cfg,V,context)
        for noisy in [True,False]:
            independent=audit.em_step(cfg,y,meta,context,.001,xi,noisy)
            actual,W,C=runner.expected_step(cfg,y,.001,xi,V,geometry['edge_conductances'],context,noisy)
            np.testing.assert_allclose(actual,independent['state'],atol=1e-14)
            np.testing.assert_allclose(W,independent['noise'],atol=1e-14)
            np.testing.assert_allclose(C,independent['projection'],atol=1e-14)


def test_target_uses_both_clocks_both_windows_and_current_indices(batches):
    cfg,outputs=batches;d=copy.deepcopy(outputs[0][('local','growing')]);B=np.array([2.202,1.856])
    d['window_GN'][...]=[.4*B[0],.4*B[1]]
    d['window_GN'][:,:,0,0,2]=[.95*B[0],.02*B[1]]
    d['window_GN'][:,:,0,0,4]=[.95*B[0],.02*B[1]]
    assert readouts.prefix_observation(cfg,d)['targets'].tolist()==[2]
    d['window_GN'][1,0,0,0,2]=[.4*B[0],.4*B[1]]
    assert readouts.prefix_observation(cfg,d)['targets'].tolist()==[4]


def test_saved_cases_only_retains_readout_arrays(tmp_path):
    row=dict(context='shared',population='undivided',source_clock=0,pi=0,cue='sham',solver='BDF',file='case.npz')
    np.savez_compressed(tmp_path/'case.npz',context=np.array('shared'),population=np.array('undivided'),
        target_parent=np.array(-1),w0_GN=np.ones((3,2)),phase2_internal_state=np.ones((100,48)))
    saved=runner.SavedCases(tmp_path,[row]);assert 'phase2_internal_state' in next(saved.items())[1]
    observed=next(iter(saved.observations().values()))
    assert set(observed)=={'context','population','target_parent','w0_GN'}


def test_bounded_paths_and_stream_collision_are_checked():
    cfg=config();runner.validate(cfg)
    bad=copy.deepcopy(cfg);bad['maximum_case_paths']-=1
    with pytest.raises(ValueError):runner.validate(bad)
    bad=copy.deepcopy(cfg);bad['batches'][0]['branch_seed']=bad['batches'][0]['noise_seed']
    with pytest.raises(ValueError):runner.validate(bad)
