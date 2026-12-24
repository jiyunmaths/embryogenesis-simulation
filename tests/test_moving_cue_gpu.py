"""Pure-CPU adapter registration/metadata checks; no implied GPU qualification."""
import copy
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
import torch

from embryo import moving_cue_gpu as M
from embryo.regulatory_checkpoint import pack_regulation
from embryo.regulatory_torch import OnlineRegulatoryState


ADDRESSES = [format(i, '05b') for i in range(32)]
CHEMISTRY = dict(eta=.1, theta=.5, alpha=10., K=.9, tau_g=.1, tau_f=.1, length_squared=.4)
SPEC = dict(onset=24., withdrawal=27., reservoir_capacity_ratio=1000.,
            reservoir_concentration=8., exchange_rate=200., delivery_start=25.)


def parent(time=24., active=False):
    p = M.MemoryProliferationGpu.__new__(M.MemoryProliferationGpu)
    p.ids = np.arange(32, dtype=np.int64)
    p.time = time; p.device = torch.device('cpu'); p.original_spatial = False
    p.config = SimpleNamespace(max_cells=64, feedback=False, differentiation=False,
        signal_partition_noise=0., division_orientation='shape', polarity_enabled=True)
    p.addresses = dict(enumerate(ADDRESSES))
    p.host = SimpleNamespace(config=p.config, ids=p.ids, divisions={0: {'retained': True}} if active else {},
        fate=np.zeros(32, dtype=int), due=np.linspace(16.5, 19.6, 32))
    due = M.schedule(ADDRESSES)
    p.post_spec = dict(condition='division' if active else 'no_division', selected=ADDRESSES.copy(),
        starting_addresses=ADDRESSES.copy(), origin=16.2, source='old', source_sha256='a'*64, division_due=due)
    v = torch.linspace(.9, 1.1, 32, dtype=torch.float64)
    g = .02*(torch.ones((32, 32), dtype=torch.float64)-torch.eye(32, dtype=torch.float64))
    y = torch.tensor([[[2.]*32, [.7]*32, [3.]*32]], dtype=torch.float64)
    p.regulatory = OnlineRegulatoryState(time, list(range(32)), v, g, y, CHEMISTRY)
    p.native_epochs = [[(time, p.regulatory.ids.copy(), v.numpy().copy(), g.numpy().copy())]]
    p.random_marker = np.random.default_rng(1203).bit_generator.state
    return p


def seed(monkeypatch, tmp_path, p, case='high', **kwargs):
    source = tmp_path/'source.npz'; source.write_bytes(b'raw immutable source')
    monkeypatch.setattr(M, '_source', lambda path, device: (p, M.ProliferationGpu.numerical_backend))
    return M.MovingCueGpu.from_source(source, kwargs.pop('condition', 'division'), SPEC,
                                     case=case, device='cpu', **kwargs)


def test_import_rebases_only_declared_schedule_and_adds_explicit_reservoir(monkeypatch, tmp_path):
    p = parent(); native = pack_regulation(p.regulatory)
    config, geometry, random_state, old_post = p.config, copy.deepcopy(p.native_epochs), copy.deepcopy(p.random_marker), copy.deepcopy(p.post_spec)
    sim = seed(monkeypatch, tmp_path, p)
    assert isinstance(sim, M.MovingCueGpu)
    assert sim.config is config and sim.random_marker == random_state
    np.testing.assert_array_equal(sim.native_epochs[0][0][2], geometry[0][0][2])
    np.testing.assert_array_equal(sim.native_epochs[0][0][3], geometry[0][0][3])
    for key, value in native.items():
        np.testing.assert_array_equal(pack_regulation(sim.regulatory)[key], value, err_msg=key)
    assert sim.speed_variant == 'combined'
    assert sim.post_spec['origin'] == 24.
    assert sim.post_spec['division_due'] == M.schedule(ADDRESSES, first=24.3)
    assert sim.movingcue_assay['original_post_spec'] == old_post
    assert sim.movingcue_assay['source_backend'] == M.ProliferationGpu.numerical_backend
    for i in range(32):
        assert sim.host.due[i] == sim.post_spec['division_due'][sim.addresses[i]]
    assert sim.cue_events == []


def test_no_division_sham_keeps_every_timer_infinite(monkeypatch, tmp_path):
    sim = seed(monkeypatch, tmp_path, parent(), case='sham', condition='no_division')
    assert np.isinf(sim.host.due).all()
    assert sim.regulatory.cue_case == 'sham'
    assert sim.movingcue_assay['condition'] == 'no_division'


def test_active_validation_import_retains_schedule_without_intervention(monkeypatch, tmp_path):
    p = parent(time=19.5, active=True); old_post = copy.deepcopy(p.post_spec); old_due = p.host.due.copy()
    source = tmp_path/'active.npz'; source.write_bytes(b'original active full checkpoint')
    monkeypatch.setattr(M, '_source', lambda path, device: (p, M.MemoryProliferationGpu.numerical_backend))
    cue = dict(SPEC, onset=19.5, withdrawal=19.51, delivery_start=19.5)
    sim = M.MovingCueGpu.from_source(source, 'division', cue, device='cpu', validation_preserve_schedule=True)
    assert sim.post_spec == old_post
    np.testing.assert_array_equal(sim.host.due, old_due)
    assert sim.host.divisions == {0: {'retained': True}}
    assert sim.movingcue_assay['origin'] == 19.5
    assert sim.movingcue_assay['validation_preserve_schedule']


def test_source_dispatch_accepts_only_explicit_registered_backends(monkeypatch, tmp_path):
    called = []
    for cls in (M.ProliferationGpu, M.MemoryProliferationGpu, M.Candidate):
        monkeypatch.setattr(cls, 'restore', classmethod(lambda cls, path, device: called.append(cls.numerical_backend) or SimpleNamespace(speed_variant='combined')))
        source = tmp_path/(cls.numerical_backend+'.npz')
        np.savez(source, numerical_backend=cls.numerical_backend)
        _, backend = M._source(source, 'cpu')
        assert called[-1] == backend == cls.numerical_backend
    source = tmp_path/'unknown.npz'; np.savez(source, numerical_backend='diagnostic')
    with pytest.raises(ValueError, match='Undeclared'):
        M._source(source, 'cpu')


def test_original_arithmetic_flag_dispatches_full_original_step(monkeypatch):
    calls = []
    monkeypatch.setattr(M.MemoryProliferationGpu, 'step', lambda sim: calls.append('all-original'))
    monkeypatch.setattr(M.Candidate, 'step', lambda sim: calls.append('combined'))
    sim = M.MovingCueGpu.__new__(M.MovingCueGpu)
    sim.original_spatial = False; sim.step()
    sim.original_spatial = True; sim.step()
    assert calls == ['combined', 'all-original']


def test_fingerprint_covers_transfer_stock_correction_delivery_and_protocol(monkeypatch, tmp_path):
    sim = seed(monkeypatch, tmp_path, parent())
    monkeypatch.setattr(M, 'parent_fingerprint', lambda sim: {'retained_native': True})
    first = M.fingerprint(sim)
    assert first['retained_native']
    assert first['numerical_backend'] == M.BACKEND
    assert len(first['cue_arrays']) == 10
    sim.regulatory.reservoir_corrections[1][0] = 1e-15
    second = M.fingerprint(sim)
    assert first['cue_arrays']['cue_reservoir_corrections_1'] != second['cue_arrays']['cue_reservoir_corrections_1']
    sim.regulatory.delivery[1]['connected_stage_samples'] = 1
    assert second['cue_state'] != M.fingerprint(sim)['cue_state']
    sim.movingcue_assay['validation_preserve_schedule'] = True
    assert second['movingcue_assay'] != M.fingerprint(sim)['movingcue_assay']
    json.dumps(M.fingerprint(sim), allow_nan=False)


@pytest.mark.parametrize('bad', ['backend', 'missing', 'variant', 'schema'])
def test_restore_rejects_incomplete_evidence_before_any_gpu_allocation(tmp_path, bad):
    metadata = dict(schema=1, condition='division', origin=24., source='source', source_sha256='0'*64,
        source_backend=M.ProliferationGpu.numerical_backend, original_post_spec={},
        division_due={}, validation_preserve_schedule=False, cue_case='high', cue_spec=SPEC)
    data = dict(numerical_backend=M.BACKEND, movingcue_assay=np.array(json.dumps(metadata)),
                cue_events=np.array('[]'), speed_variant=np.array('combined'))
    if bad == 'backend': data['numerical_backend'] = M.Candidate.numerical_backend
    elif bad == 'missing': del data['cue_events']
    elif bad == 'variant': data['speed_variant'] = np.array('projection')
    else:
        metadata['schema'] = 100
        data['movingcue_assay'] = np.array(json.dumps(metadata))
    path = tmp_path/'bad.npz'; np.savez(path, **data)
    with pytest.raises(ValueError): M.MovingCueGpu.restore(path, 'cpu')


def test_provenance_is_distinct_and_pins_the_new_adapter_state_and_candidate():
    p = M.provenance()
    assert p['backend'] == M.BACKEND != M.Candidate.numerical_backend
    assert set(p['files']) == {'moving_cue_gpu.py', 'moving_cue_state.py', 'proliferation_memory_validation.py'}
    assert p['candidate'] == M.speed.provenance()
    assert M.BENCHMARK == Path(__file__).parents[1]/'archive/benchmarks/2026-11-06-development-speed'
