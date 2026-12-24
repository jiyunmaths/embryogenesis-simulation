"""Actual spawned-worker regression and immutable recovery protocol checks."""
import copy
import importlib.util
from multiprocessing import get_context
from pathlib import Path
import pickle

import numpy as np
import pytest
from scipy.optimize import brentq

from embryo.response_recovery_workers import coordinator, ReferencePool, FrozenPool


def reference_fixture(root):
    run = coordinator()
    root.mkdir()
    job = dict(key='control_fixture', group='control', names=['patterned'], indices=[1])
    folder = root/job['key']
    folder.mkdir()
    c = dict(alpha=10., K=.9, tau_g=.1, tau_f=.1, theta=.5, eta=.1, length_squared=.453)
    n = brentq(lambda x: 10/(1+(x*x/(.9**2*(1+x*x)))**2)-x, 1e-12, 10)
    initial = np.array([[n, n], [n/(1+n*n)]*2, [n, n]])
    volumes = np.array([1., 2.])
    times = np.array([0., .01875, .0375])
    np.savez(folder/'native-geometry.npz', times_0=times, ids_0=np.array([7, 9]),
             volumes_0=np.repeat(volumes[None], 3, axis=0),
             graphs_0=np.repeat(np.array([[[0., .1], [.1, 0.]]]), 3, axis=0))
    formation = root/'formation.npz'
    np.savez(formation, Radau=np.stack((initial.ravel(), initial.ravel())))
    p = dict(config=dict(origin=0., workers=2), chemistry=c,
             chemistry_limits=dict(chemical_log=.001, continuous_budget=1e-8,
                 event_budget=1e-10, birth_log=1e-10, event_volume_adjustment=1e-7, solver_log=1e-5),
             original=dict(formation=str(formation)))
    run.write(root/'protocol.json', p)
    history = [dict(elapsed=float(t), ids=[7, 9], q=(.1*volumes).tolist(), u=(.05*volumes).tolist(),
                    paths={str(k):dict(concentrations=[initial.tolist()]) for k in (1, 2)}) for t in times]
    run.write(folder/'history.json', history)
    for name in ('events.json', 'mechanical-events.json'):
        run.write(folder/name, [])
    run.write(folder/'result.json', dict(files={name:run.sha(folder/name) for name in
              ('native-geometry.npz', 'history.json', 'events.json', 'mechanical-events.json')}))
    (root/'pairs').mkdir()
    return p, job


def test_real_spawn_reference_group_matches_serial_solvers(tmp_path, monkeypatch):
    run = coordinator()
    with pytest.raises(pickle.PicklingError):
        pickle.dumps(run.AUDIT.solve_job)
    p, job = reference_fixture(tmp_path/'parallel')
    _, serial_job = reference_fixture(tmp_path/'serial')
    monkeypatch.setattr(run.AUDIT, 'ProcessPoolExecutor', ReferencePool)
    # Exercises the unchanged review_group's actual map dispatch under spawn.
    result = run.AUDIT.review_group(tmp_path/'parallel', p, [job])
    assert result['passed'] and len(result['cases']) == 2
    for tolerance in ('original', 'tighter'):
        direct = run.AUDIT.solve_job((str(tmp_path/'serial'), serial_job, 0, tolerance))
        assert direct['passed']
        for method in ('Radau', 'BDF'):
            relative = Path(job['key'])/'reference'/f'patterned_{tolerance}'/f'{method}.npz'
            with np.load(tmp_path/'parallel'/relative) as a, np.load(tmp_path/'serial'/relative) as b:
                assert a.files == b.files
                for key in a.files:
                    np.testing.assert_array_equal(a[key], b[key])


def test_spawned_reference_failure_is_propagated(tmp_path):
    run = coordinator()
    p, job = reference_fixture(tmp_path/'failure')
    (tmp_path/'failure'/job['key']/'native-geometry.npz').unlink()
    with ReferencePool(max_workers=1, mp_context=get_context('spawn')) as pool:
        with pytest.raises(FileNotFoundError, match='native-geometry'):
            list(pool.map(run.AUDIT.solve_job, [(str(tmp_path/'failure'), job, 0, 'original')]))


def test_real_spawn_frozen_task_matches_serial_arrays(tmp_path):
    run = coordinator()
    volumes = np.array([1., 2., 1.2, 1.8])
    concentrations = np.array([[9., 8., .1, .2], [.01, .02, 3., 2.], [3., 4., 5., 6.]])
    snapshot = dict(volumes=volumes.tolist(), conductance=(.02*(np.ones((4, 4))-np.eye(4))).tolist(),
        secretion=(.1*volumes).tolist(), uptake=(.05*volumes).tolist(), ids=[30, 31, 32, 33],
        ancestry=[[10, -1], [11, -1], [12, -1], [13, -1]],
        config=dict(eta=.1, theta=.5, alpha=10., K=.9, tau_g=.1, tau_f=.1, length_squared=.4),
        amounts=(concentrations*np.array([volumes, volumes, .1*volumes])).tolist())
    frozen = dict(duration=.05, interval=.025, early_window=.025, pulse_fraction=.2, max_step=.025,
        tolerances=dict(original=[1e-9, 1e-11], tighter=[1e-10, 1e-12]),
        limits=dict(budget=1e-8, solver_log=1e-5))
    for name in ('parallel', 'serial'):
        root = tmp_path/name
        (root/'snapshots').mkdir(parents=True)
        (root/'mothers').mkdir()
        run.write(root/'protocol.json', dict(config=dict(frozen=frozen),
                  selected=dict(N_high=dict(mother=10), G_high=dict(mother=12))))
        run.write(root/'snapshots/mothers_control_fine.json', snapshot)
    args = ('mothers', 'control', 'fine', 'N_high', 'crossed', 1)
    with FrozenPool(max_workers=1, mp_context=get_context('spawn')) as pool:
        parallel = pool.submit(run.frozen_task, (str(tmp_path/'parallel'), *args)).result(timeout=60)
    serial = run.frozen_task((str(tmp_path/'serial'), *args))
    assert parallel['passed'] and serial['passed']
    with np.load(parallel['file']) as a, np.load(serial['file']) as b:
        assert a.files == b.files
        for key in a.files:
            np.testing.assert_array_equal(a[key], b[key])


def recovery_module():
    path = Path(__file__).resolve().parents[1]/'archive/study-reviews/2026-10-29-daughter-response/recovery.py'
    spec = importlib.util.spec_from_file_location('daughter_recovery_test', path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.mark.parametrize('changed', ['dose', 'horizon', 'selection', 'limits'])
def test_recovery_allows_storage_changes_but_rejects_scientific_changes(changed):
    module = recovery_module()
    original = dict(config=dict(root='/old', duration=12, frozen=dict(pulse_fraction=.2)),
                    selected=dict(N_high=30), pair_limits=dict(chemical_log_max=.01),
                    pinned_sha256={}, created_utc='original')
    recovered = copy.deepcopy(original)
    recovered.update(recovery=dict(reason='workers'), pinned_sha256={'new':'hash'}, created_utc='new')
    recovered['config']['root'] = '/new'
    module.assert_same_design(original, recovered)
    if changed == 'dose': recovered['config']['frozen']['pulse_fraction'] = .5
    if changed == 'horizon': recovered['config']['duration'] = 24
    if changed == 'selection': recovered['selected']['N_high'] = 31
    if changed == 'limits': recovered['pair_limits']['chemical_log_max'] = .1
    with pytest.raises(ValueError, match='scientific protocol'):
        module.assert_same_design(original, recovered)


def test_reused_files_require_original_link_and_content(tmp_path):
    module = recovery_module()
    source = tmp_path/'original'; source.write_text('accepted')
    root = tmp_path/'recovered'; root.mkdir()
    (root/'result').symlink_to(source)
    p = dict(recovery=dict(reused_files={'result':str(source)}),
             pinned_sha256={str(source):coordinator().sha(source)})
    module.verify_reuse(root, p)
    source.write_text('changed')
    with pytest.raises(ValueError, match='Changed recovery input'):
        module.verify_reuse(root, p)
