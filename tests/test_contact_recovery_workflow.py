"""Registration, saved-state handoff and failure gates for contact recovery."""
import copy
import importlib.util
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

REPO = Path(__file__).resolve().parents[1]
SOURCE = REPO/'archive/study-runs/2026-11-07-contact-recovery/run.py'
_spec = importlib.util.spec_from_file_location('contact_recovery_workflow', SOURCE)
workflow = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(workflow)


def config():
    return json.loads((REPO/'docs/contact_recovery_config.json').read_text())


def test_registered_panel_has_six_shams_eight_signed_recoveries_and_matching_clocks():
    c = config()
    records = workflow.jobs(c)
    assert len(records) == len({j['key'] for j in records}) == 14
    baseline = [j for j in records if j['phase'] == 'baseline']
    recovery = [j for j in records if j['phase'] == 'recovery']
    assert len(baseline) == 6 and len(recovery) == 8
    assert sum(j['kind'] == 'single' for j in baseline) == 2
    for job in records:
        s = workflow.specification(c, job)
        assert s['end'] == 21 and s['interval'] == .15
        assert s['checkpoint_time'] == 15
        assert s['start'] == (3 if job['phase'] == 'baseline' else 15)
        assert s['dt'] == c['clocks'][s['clock']]
        if job['kind'] == 'single':
            assert s['field_sample_times'] == []
        else:
            expected = [20.4, 20.55, 20.7, 20.85, 21.]
            if job['phase'] == 'baseline':
                expected = [14.4, 14.55, 14.7, 14.85, 15.] + expected
            assert s['field_sample_times'] == expected
        if job['phase'] == 'recovery':
            parent = next(j for j in baseline if j['key'] == job['parent'])
            assert (parent['clock'], parent['preparation']) == (job['clock'], job['preparation'])
            assert parent['source_key'] == job['source_key']
    for parent in baseline:
        children = [j for j in recovery if j['parent'] == parent['key']]
        assert sorted(j['direction'] for j in children) == ([] if parent['kind'] == 'single' else [-1, 1])


@pytest.mark.parametrize('change', [dict(grid=120), dict(clocks={'coarse': .00375, 'fine': .001875}),
                                  dict(preparations=['tangent'])])
def test_panel_does_not_silently_change_registered_scope(change):
    with pytest.raises(ValueError):
        workflow.jobs(dict(config(), **change))


def test_duration_and_sample_windows_must_land_on_physical_clock():
    assert workflow.integer_steps(.15, .0009375, 'Interval') == 160
    for duration in (0, -.1, .1501):
        with pytest.raises(ValueError):
            workflow.integer_steps(duration, .0009375, 'Interval')
    c = config()
    c['limits']['late_window'] = .61
    with pytest.raises(ValueError):
        workflow.specification(c, next(j for j in workflow.jobs(c) if j['kind'] == 'doublet'))


class TinyPassive:
    """Workflow fixture; numerical kernel/checkpoint physics are tested separately."""
    def __init__(self, dt=.001875, count=2):
        self.config = SimpleNamespace(dt=2*dt, surface_tension=2.)
        self.physical_dt, self.interface_mobility = dt, 2.
        self.step_number = round(3/dt)
        self.time, self.interface_scaled_time = 3., 12.
        self.phi = np.full((count, 3, 3, 3), .3, dtype=np.float32)
        self.phase_carry = np.full(self.phi.shape, 1e-10, dtype=float)
        self.target = np.full(count, 4*np.pi*.2**3/3)
        self.ids = np.arange(count)
        self.dx, self.clipped_fraction = .014, 0.
        self.compaction_setup = dict(fixture=True)
        self.contact_recovery_source = dict(key='original_source', fixture=True)

    def mechanical_step(self):
        pass

    def volumes(self):
        return self.target.copy()


class TinyState:
    def __init__(self):
        self.saved = {}

    def load_source(self, root, key):
        return TinyPassive(count=1 if key.startswith('single') else 2)

    def save_checkpoint(self, path, sim, metadata):
        path = Path(path)
        with path.open('x') as stream:
            json.dump(dict(time=sim.time, step=sim.step_number, metadata=metadata), stream)
        self.saved[str(path)] = copy.deepcopy(sim)
        return path

    def load_checkpoint(self, path):
        return copy.deepcopy(self.saved[str(path)])

    def translate_pair(self, sim, direction):
        sim.phi = sim.phi.copy()
        sim.phase_carry = sim.phase_carry.copy()
        return dict(direction=direction, total_delta=direction*2*sim.dx)


def tiny_observation(sim):
    return dict(time=sim.time, volumes=sim.volumes().tolist(), max_volume_error=0.,
        boundary_occupancy=0., min_radius_voxels=14., clipped_fraction=sim.clipped_fraction,
        components=[1]*len(sim.ids), interface_voxels=3., marker='unchanged_observer_contract')


def prepare_tiny(tmp_path, monkeypatch):
    c = config()
    c.update(source_root=str(tmp_path/'source'), checkpoint_time=3.01125,
             end=3.01875, interval=.00375)
    c['limits']['late_window'] = .00375
    records = workflow.jobs(c)
    baseline = next(j for j in records if j['key'] == 'baseline_doublet_tangent_g160_coarse')
    recovery = next(j for j in records if j['parent'] == baseline['key'] and j['direction'] == 1)
    selected = [baseline, recovery]
    (tmp_path/'specs').mkdir(); (tmp_path/'cases').mkdir()
    for job in selected:
        workflow.write(tmp_path/job['spec'], workflow.specification(c, job))
    pins = {str(tmp_path/j['spec']):workflow.sha(tmp_path/j['spec']) for j in selected}
    workflow.write(tmp_path/'protocol.json', dict(config=c, jobs=selected, pinned_sha256=pins))
    fixture = TinyState()
    monkeypatch.setattr(workflow, 'state_module', lambda:fixture)
    monkeypatch.setattr(workflow, 'install_numba', lambda sim, threads:None)
    monkeypatch.setattr(workflow, 'observe', tiny_observation)
    monkeypatch.setattr(workflow, 'stationarity', lambda history, **kw:dict(candidate_equilibrium=False))
    return c, selected, fixture


def test_worker_saves_declared_windows_and_uses_verified_parent_checkpoint(tmp_path, monkeypatch):
    c, (baseline, recovery), state = prepare_tiny(tmp_path, monkeypatch)
    first = workflow.worker(tmp_path, baseline['key'])
    assert first['complete'] and first['passed']
    assert first['endpoint']['time'] == c['end']
    assert first['observations'] == 6
    assert first['stationarity']['candidate_equilibrium'] is False
    base_dir = tmp_path/'cases'/baseline['key']
    assert first['field_samples'] == {
        '3.007': 'field_t3.007.npz', '3.011': 'checkpoint_t15.npz',
        '3.015': 'field_t3.015.npz', '3.019': 'endpoint.npz'}
    for name, digest in first['saved_sha256'].items():
        assert workflow.sha(base_dir/name) == digest
    second = workflow.worker(tmp_path, recovery['key'])
    assert second['passed'] and second['translation']['direction'] == 1
    assert second['parent']['checkpoint_sha256'] == workflow.sha(base_dir/'checkpoint_t15.npz')
    assert second['observations'] == 3
    assert second['field_samples']['3.019'] == 'endpoint.npz'
    assert 'checkpoint_t15.npz' not in second['saved_sha256']
    with pytest.raises(FileExistsError):
        workflow.worker(tmp_path, baseline['key'])


def test_recovery_rejects_modified_parent_even_if_parent_said_passed(tmp_path, monkeypatch):
    _, (baseline, recovery), _ = prepare_tiny(tmp_path, monkeypatch)
    workflow.worker(tmp_path, baseline['key'])
    checkpoint = tmp_path/'cases'/baseline['key']/'checkpoint_t15.npz'
    checkpoint.write_text('changed')
    with pytest.raises(ValueError, match='Baseline artifact changed'):
        workflow.worker(tmp_path, recovery['key'])
    assert (tmp_path/'cases'/recovery['key']/'failure.json').exists()


def test_numerical_failure_is_not_hidden_by_physical_nonstationarity(tmp_path, monkeypatch):
    _, (baseline, _), _ = prepare_tiny(tmp_path, monkeypatch)
    def bad_observe(sim):
        row = tiny_observation(sim)
        row['clipped_fraction'] = .0001
        return row
    monkeypatch.setattr(workflow, 'observe', bad_observe)
    with pytest.raises(FloatingPointError, match='Initial recovery numerical gate'):
        workflow.worker(tmp_path, baseline['key'])
    output = tmp_path/'cases'/baseline['key']
    assert not (output/'result.json').exists()
    assert workflow.read(output/'progress.json')['state'] == 'failed'


def test_coordinator_refuses_partial_outputs_and_live_gpu_visibility(tmp_path, monkeypatch):
    _, (baseline, _), _ = prepare_tiny(tmp_path, monkeypatch)
    monkeypatch.setenv('CUDA_VISIBLE_DEVICES', '0')
    with pytest.raises(ValueError, match='hide all GPUs'):
        workflow.run(tmp_path)
    monkeypatch.setenv('CUDA_VISIBLE_DEVICES', '')
    (tmp_path/'cases'/baseline['key']).mkdir()
    with pytest.raises(FileExistsError, match='never overwritten'):
        workflow.run(tmp_path)


def test_coordinator_finishes_baseline_phase_before_dispatching_recovery(tmp_path, monkeypatch):
    _, (baseline, recovery), _ = prepare_tiny(tmp_path, monkeypatch)
    monkeypatch.setenv('CUDA_VISIBLE_DEVICES', '')
    calls = []
    def execute(arguments, **kwargs):
        calls.append(arguments[arguments.index('--key')+1])
        assert kwargs['env']['NUMBA_NUM_THREADS'] == '2'
        assert kwargs['env']['OPENBLAS_NUM_THREADS'] == '1'
        return SimpleNamespace(returncode=0)
    monkeypatch.setattr(workflow.subprocess, 'run', execute)
    monkeypatch.setattr(workflow, '_load', lambda *args:SimpleNamespace(
        review=lambda root:dict(complete=True, passed=True, physical_outcomes='separate')))
    workflow.run(tmp_path)
    assert calls == [baseline['key'], recovery['key']]
    status = workflow.read(tmp_path/'status.json')
    assert status['state'] == 'complete' and status['passed']
    assert status['completed'] == calls and status['failed'] == []


def test_numerically_failed_baseline_blocks_dependent_phase(tmp_path, monkeypatch):
    _, (baseline, _), _ = prepare_tiny(tmp_path, monkeypatch)
    monkeypatch.setenv('CUDA_VISIBLE_DEVICES', '')
    calls = []
    def execute(arguments, **kwargs):
        calls.append(arguments[arguments.index('--key')+1])
        return SimpleNamespace(returncode=1)
    monkeypatch.setattr(workflow.subprocess, 'run', execute)
    with pytest.raises(FloatingPointError, match='dependent recovery phase'):
        workflow.run(tmp_path)
    assert calls == [baseline['key']]
    status = workflow.read(tmp_path/'status.json')
    assert status['state'] == 'failed' and status['failed'] == calls


def test_pin_verification_and_json_nonfinite_are_fail_closed(tmp_path):
    source = tmp_path/'input.json'
    source.write_text('{"ok": true}')
    protocol = dict(pinned_sha256={str(source):workflow.sha(source)})
    workflow.verify(protocol)
    source.write_text('{"ok": false}')
    with pytest.raises(ValueError, match='input changed'):
        workflow.verify(protocol)
    source.write_text('{"value": NaN}')
    with pytest.raises(ValueError, match='Nonfinite'):
        workflow.read(source)
