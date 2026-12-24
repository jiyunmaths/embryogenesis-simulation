"""Finite coverage, immutable-parent and manufactured producer-path tests."""
import copy
import json
from pathlib import Path

import numpy as np
import pytest
from numpy.testing import assert_array_equal

from embryo import growing_identity_challenge as held
from benchmarks.stage_response import identity_next as runner


def config():
    return json.loads(Path('docs/identity_next_protocol.json').read_text())


def test_registered_task_coverage_is_fixed_and_keeps_empty_targets():
    cfg = config(); runner.validate(cfg)
    targets = {context: np.full(24, -1) for context in cfg['contexts']}
    rows = runner.tasks(cfg, targets)
    assert len(rows) == len({row['key'] for row in rows}) == 1440
    assert {panel: sum(row['panel'] == panel for row in rows) for panel in ('replay', 'inheritance', 'reverse')} == dict(replay=768, inheritance=288, reverse=384)
    assert sum(len(cfg[row['panel']]['segments'])-1 for row in rows) == 2496
    assert all(row['target_parent'] == -1 for row in rows if row['panel'] == 'reverse')
    assert {row['pi'] for row in rows if row['panel'] == 'inheritance'} == set(range(6))
    with pytest.raises(ValueError, match='first6'):
        runner.validate(dict(cfg, inheritance=dict(cfg['inheritance'], preparations=list(range(1, 7)))))
    with pytest.raises(ValueError, match='reciprocal'):
        runner.validate(dict(cfg, reverse=dict(cfg['reverse'], cue_offset=.24)))


def test_sealed_parent_rejects_mutated_inventory_and_unqualified_evidence(tmp_path, monkeypatch):
    repo, parent = tmp_path/'repo', tmp_path/'parent'; repo.mkdir(); parent.mkdir()
    monkeypatch.setattr(runner, 'REPO', repo)
    (repo/'physics.py').write_text('fixed physics\n')
    (parent/'source').mkdir(); (parent/'source'/'physics.py').write_text('fixed physics\n')
    cfg = config(); cfg['parent'] = dict(root=str(parent), hashes={})
    runner.write(parent/'registration.json', {key: cfg[key] for key in ('parameters', 'ligand_parameters', 'common_signal', 'diffusivity', 'division_fractions')})
    runner.write(parent/'sources.json', {'physics.py': runner.sha(repo/'physics.py')})
    runner.write(parent/'result.json', dict(complete=True, numerical_pass=True))
    for name in ('independent_audit.json', 'verification.json', 'documentation_review.json'):
        runner.write(parent/name, dict(passed=True))
    (parent/'observations.txt').write_text('sealed\n')
    runner.write(parent/'manifest.json', dict(files={'observations.txt': runner.sha(parent/'observations.txt')}))
    cfg['parent']['hashes'] = {'registration.json': runner.sha(parent/'registration.json'), 'manifest.json': runner.sha(parent/'manifest.json')}
    runner.assert_parent(cfg, full_inventory=True)
    (parent/'observations.txt').write_text('changed\n')
    with pytest.raises(ValueError, match='inventory'): runner.assert_parent(cfg, full_inventory=True)
    (parent/'observations.txt').write_text('sealed\n')
    runner.write(parent/'verification.json', dict(passed=False))
    with pytest.raises(ValueError, match='independent evidence'): runner.assert_parent(cfg)


@pytest.fixture
def manufactured_parent(tmp_path):
    parent = tmp_path/'parent'; parent.mkdir()
    cfg = config(); cfg['parent'] = dict(root=str(parent), hashes={})
    old = json.loads(Path('docs/growing_identity_challenge_protocol.json').read_text()); old['cells'] = 3
    x = np.array([[2., .01, 3., .4], [.01, 1.85, 2., .1], [.8, .5, 2., .2]])
    state, meta = held.initialize(x, [.06, .07, .065])
    state, meta = held.divide_concentrations(old, state, meta)
    GN = state[:24].reshape(6, 4)[:, :2]
    source = dict(state=state, accepted_state=state.copy(), meta=meta, GN90=GN.copy(), GN100=GN.copy())
    index, manifest, arrays = [], {}, {}
    for cue in ('sham', 'pulse'):
        out, diag = held.solve_case(old, source, dict(context='local', population='growing',
                      cue=cue, solver='BDF', target_parent=0, key='manufactured'))
        path = parent/(cue+'.npz'); np.savez_compressed(path, **out); arrays[cue] = out
        row = dict(context='local', population='growing', source_clock=0, pi=0,
                   cue=cue, solver='BDF', file=path.name, sha256=runner.sha(path))
        index.append(row); manifest[path.name] = row['sha256']
    p = {f'phase1_{name}': value.copy() for name, value in meta.items()
         if name in ('capacities', 'ancestor', 'path', 'parent_index', 'generation')}
    p['phase1_state'] = np.broadcast_to(state, (2, 1, 2, 1, len(state))).copy()
    p['window_GN'] = np.broadcast_to(GN, (2, 2, 2, 1, 6, 2)).copy()
    for name in ('GNR_origin', 'F_origin'):
        p['phase1_'+name] = np.broadcast_to(meta[name], (2, 2, 1)+meta[name].shape).copy()
    for name in ('noise_amount', 'projection_amount'):
        p['phase1_'+name] = np.broadcast_to(meta[name], (2, 1, 2, 1)+meta[name].shape).copy()
    np.savez_compressed(parent/'prefix-local-growing.npz', **p)
    manifest['prefix-local-growing.npz'] = runner.sha(parent/'prefix-local-growing.npz')
    runner.write(parent/'case_index.json', index); runner.write(parent/'manifest.json', dict(files=manifest))
    return cfg, parent, arrays


def test_reverse_selection_uses_both_past_windows_and_clocks(manufactured_parent):
    cfg, parent, _ = manufactured_parent
    cfg['contexts'] = ['local']; cfg['preparations'] = [0]
    assert runner.select_reverse_targets(cfg)['local'].tolist() == [2]
    path = parent/'prefix-local-growing.npz'; data = runner.load(path)
    # Remove eligibility only in the coarse clock's earlier window. A future
    # pulse result or a fine-only endpoint cannot rescue the target.
    data['window_GN'][1, 0, 0, 0, 2:4] = [.8, .8]
    np.savez_compressed(path, **data)
    manifest = json.loads((parent/'manifest.json').read_text()); manifest['files'][path.name] = runner.sha(path)
    runner.write(parent/'manifest.json', manifest)
    runner._parent_index.cache_clear(); runner._cached_prefix.cache_clear()
    assert runner.select_reverse_targets(cfg)['local'].tolist() == [-1]


@pytest.mark.parametrize('panel', ['replay', 'inheritance', 'reverse'])
def test_actual_case_worker_runs_full_state_without_mutating_parent_or_overwriting(manufactured_parent, tmp_path, panel):
    cfg, parent, arrays = manufactured_parent; root = tmp_path/'output'; root.mkdir()
    (root/'cases').mkdir(); (root/'case_receipts').mkdir()
    pins = {p.name: runner.sha(p) for p in parent.iterdir() if p.is_file()}
    task = dict(panel=panel, test=panel, context='local', source_clock=0, pi=0, solver='BDF')
    if panel == 'replay': task.update(origin='pulse', arm='sham', receiver_origin='pulse', donor_origin='sham')
    elif panel == 'inheritance': task.update(origin='pulse', arm='replayed_birth')
    else: task.update(origin='none', arm='pulse', cue='pulse', target_parent=2)
    task['key'] = runner.case_key(task)
    receipt = runner.case_worker(cfg, root, task)
    assert receipt['numerical_pass'], [row for row in receipt['checks'] if not row['passed']]
    saved = runner.load(root/receipt['file']); assert receipt['sha256'] == runner.sha(root/receipt['file'])
    assert [row['cells'] for row in receipt['segments']] == ([12] if panel == 'replay' else [12, 24] if panel == 'inheritance' else [6, 12, 12])
    if panel == 'replay':
        assert_array_equal(saved['checkpoint_state'], arrays['pulse']['boundary2_state_after'])
        assert_array_equal(saved['d_checkpoint_state'], arrays['sham']['boundary2_state_after'])
        assert saved['receptor'] == 'donor'
    elif panel == 'inheritance':
        assert_array_equal(saved['phase1_replay_index'], np.repeat(np.arange(12), 2))
        assert saved['phase1_path'].dtype.itemsize >= np.dtype('U3').itemsize
        assert saved['phase1_generation'].tolist() == [3]*24
    else:
        assert_array_equal(saved['phase0_beta'], .12*(np.arange(6) == 2))
        assert_array_equal(saved['phase2_beta'], np.zeros(12))
        assert_array_equal(saved['phase1_target'], np.repeat(np.arange(6) == 2, 2))
    assert {p.name: runner.sha(p) for p in parent.iterdir() if p.is_file()} == pins
    pin = runner.sha(root/receipt['file'])
    with pytest.raises(FileExistsError): runner.case_worker(cfg, root, task)
    assert runner.sha(root/receipt['file']) == pin


def test_streaming_accessor_rejects_duplicate_keys_and_does_not_cache_paths(tmp_path):
    task = dict(panel='reverse', context='local', source_clock=0, pi=0, origin='none', arm='sham', solver='BDF', file='one.npz')
    np.savez_compressed(tmp_path/'one.npz', value=np.array([1.]))
    cases = runner.SavedCases(tmp_path, [task]); first = cases[runner.key(task)]
    first['value'][0] = 9.
    assert cases[runner.key(task)]['value'][0] == 1.
    with pytest.raises(ValueError, match='Duplicate'): runner.SavedCases(tmp_path, [task, task])


def test_failed_pool_cancels_pending_and_only_stops_its_owned_processes():
    events = []
    class Future:
        def cancel(self): events.append('cancel')
    class Process:
        def is_alive(self): return True
        def terminate(self): events.append('terminate_owned')
    class Pool:
        _processes = {1: Process(), 2: Process()}
        def shutdown(self, **kwargs): events.append(kwargs)
    runner.stop_failed_pool(Pool(), [Future(), Future()])
    assert events == ['cancel', 'cancel', 'terminate_owned', 'terminate_owned', dict(wait=True, cancel_futures=True)]
