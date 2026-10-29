from types import SimpleNamespace
import numpy as np
import pytest

from embryo import moving_crossed_age_response as moving
from embryo.qualify_development_gpu import write, digest


@pytest.mark.parametrize('sign', [-1, 0, 1])
def test_cross_age_copy_preserves_environment_and_accounts_amounts(sign):
    u = np.array([[.2, .3, .4], [.5, .6, .7]])
    e = np.full_like(u, 1e-18)
    donor = u*3
    de = e*-2
    v = np.array([2., 3., 4.])
    after, carry, transfer, pulse = moving.cross_age_preparation(u, e, donor, de, 1, 2, v, .01, sign)
    np.testing.assert_array_equal(after[:, [0, 2]], u[:, [0, 2]])
    np.testing.assert_array_equal(carry[:, [0, 2]], e[:, [0, 2]])
    np.testing.assert_allclose(after[:, 1], donor[:, 2]+np.array([sign*.01/3, 0]))
    np.testing.assert_allclose(transfer[:, 1], [2.7, 4.5])
    assert not transfer[:, [0, 2]].any()
    expected = np.zeros_like(u)
    expected[0, 1] = sign*.01
    np.testing.assert_allclose(pulse, expected, atol=1e-14)
    if sign == 0:
        np.testing.assert_array_equal(carry[:, 1], de[:, 2])


def test_unsafe_transferred_state_dose_rejected():
    u = np.ones((2, 3))
    with pytest.raises(ValueError, match='Unsafe'):
        moving.cross_age_preparation(u, u*0, u*.001, u*0, 1, 2, np.ones(3), .01, 1)


@pytest.mark.parametrize('origin', [18., 78.])
@pytest.mark.parametrize('dt', [.001875, .0009375])
def test_short_adapter_preserves_start_and_sets_physical_endpoint(monkeypatch, origin, dt):
    sim = SimpleNamespace(config=SimpleNamespace(validate=lambda: None), marker=object())
    monkeypatch.setattr(moving.timing, 'start', lambda j: sim)
    assert moving.start(dict(origin=origin, dt=dt)) is sim
    assert sim.config.steps*dt == origin+6
    source = moving.adapted_source()
    assert 'len(history)!=41' in source
    assert "sim.time-j['origin']" in source
    assert 'len(history)!=161' in moving.timing.adapted_source()


def test_observation_grid_rejects_truncated_or_shifted_history():
    h = [dict(time=18+t, elapsed=t) for t in moving.TIMES]
    moving.check_grid(h, 18.)
    with pytest.raises(ValueError):
        moving.check_grid(h[:-1], 18.)
    with pytest.raises(AssertionError):
        moving.check_grid(h, 78.)


def test_below_floor_is_valid_and_clock_disagreement_is_not():
    below = np.full((41, 2), .005)
    above = np.full((41, 2), .5)
    assert not moving.classify_effect(below, below, .01)['resolved']
    assert moving.classify_effect(above, above, .01)['resolved']
    with pytest.raises(FloatingPointError, match='classification'):
        moving.classify_effect(np.full((41, 2), .011), np.full((41, 2), .0095), .01)
    with pytest.raises(FloatingPointError, match='Nonfinite'):
        moving.classify_effect(above*np.nan, above, .01)


def test_completed_resume_requires_exact_job_and_evidence(tmp_path):
    j = dict(key='job', origin=18.)
    write(tmp_path/'protocol.json', dict(registered=True))
    folder = tmp_path/'job'
    folder.mkdir()
    assert not moving.completed_path(tmp_path, j)
    h = [dict(time=18+t, elapsed=t) for t in moving.TIMES]
    write(folder/'history.json', h)
    r = dict(passed=True, job=j, final_time=24., protocol_sha256=digest(tmp_path/'protocol.json'),
             evidence_sha256={str(folder/'history.json'): digest(folder/'history.json')})
    write(folder/'result.json', r)
    assert moving.completed_path(tmp_path, j)
    with pytest.raises(ValueError, match='identity'):
        moving.completed_path(tmp_path, dict(j, sign=1))
    write(folder/'history.json', h[:-1])
    with pytest.raises(ValueError, match='drift'):
        moving.completed_path(tmp_path, j)
    write(folder/'failure.json', dict(error='numerical gate'))
    with pytest.raises(ValueError, match='numerical failure'):
        moving.completed_path(tmp_path, j)


def test_resumed_coordinator_retains_complete_and_archives_partial(monkeypatch, tmp_path):
    jobs = [dict(key='a_fine', seed=1101), dict(key='a_refined', seed=1101)]
    p = dict(jobs=jobs, gpu_uuid='gpu', backend_provenance='backend')
    write(tmp_path/'protocol.json', p)
    write(tmp_path/'status.json', dict(state='running', protocol_sha256=digest(tmp_path/'protocol.json')))
    partial = tmp_path/'a_refined'
    partial.mkdir()
    (partial/'partial.txt').write_text('preserve this')
    monkeypatch.setenv('CUDA_VISIBLE_DEVICES', 'gpu')
    monkeypatch.setattr(moving, 'HISTORIES', (1101,))
    monkeypatch.setattr(moving, 'verify', lambda p: None)
    monkeypatch.setattr(moving.q, 'provenance', lambda: 'backend')
    monkeypatch.setattr(moving, 'completed_path', lambda root, j: j['key'] == 'a_fine')
    calls = []
    monkeypatch.setattr(moving, 'run_path', lambda root, j, p: calls.append(j['key']))
    monkeypatch.setattr(moving, 'pair_gate', lambda *args: None)
    monkeypatch.setattr(moving, 'assess', lambda *args: None)
    moving.run(tmp_path, resume=True)
    assert calls == ['a_refined']
    assert len(list(tmp_path.glob('interrupted/*/a_refined/partial.txt'))) == 1
    assert moving.read(tmp_path/'status.json')['state'] == 'completed_pending_review'


def test_resume_cannot_override_failed_status(tmp_path):
    write(tmp_path/'protocol.json', {})
    write(tmp_path/'status.json', dict(state='failed', protocol_sha256=digest(tmp_path/'protocol.json')))
    with pytest.raises(ValueError, match='numerical failures'):
        moving.run(tmp_path, resume=True)
