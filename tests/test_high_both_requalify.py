import json

import numpy as np

from benchmarks.stage_response import high_both_progenitor as H
from benchmarks.stage_response import high_both_requalify as R


def test_forced_tolerances_reach_solve_ivp_and_are_restored(monkeypatch):
    seen = []

    def fake_solve_ivp(*args, **kw):
        seen.append((kw['rtol'], kw['atol'], kw['max_step'], kw['method']))
        raise RuntimeError('stop')
    monkeypatch.setattr(H, 'solve_ivp', fake_solve_ivp)
    monkeypatch.setattr(H, 'run_batch', lambda *a, **k: ([], np.zeros((2, 1, 1, 4*H.N0+1))))
    try:
        R.reference_at(('gain', 50.), 1e-12, 1e-14)
    except RuntimeError:
        pass
    assert seen == [(1e-12, 1e-14, 1., 'BDF')]
    assert H.solve_ivp is fake_solve_ivp            # restored after the call


def test_v1_reference_uses_the_v1_tolerances():
    import inspect
    src = inspect.getsource(H.reference)
    assert 'rtol=1e-9, atol=1e-11' in src and (R.V1_RTOL, R.V1_ATOL) == (1e-9, 1e-11)
    assert src.count('solve_ivp(') == 1
    other = inspect.getsource(H).replace(src, '')
    assert other.count('solve_ivp(') == 0           # tolerances touch only the reference


def test_compare_arrays_detects_bitwise_change(tmp_path):
    rng = np.random.default_rng(0)
    arrs = dict(cls=rng.integers(0, 5, (2, 3, 4, 16)).astype(np.int8),
                GN=rng.random((2, 3, 4, 16, 2)).astype(np.float32), F=rng.random((2, 3, 4)),
                histories=np.arange(4), taus=rng.random((4, 16)), gains=rng.random((4, 16)), delays=rng.random((4, 16)))
    arrs['GN'][0, 0, 0, 0] = np.nan
    np.savez_compressed(tmp_path/'a.npz', **arrs)
    np.savez_compressed(tmp_path/'b.npz', **arrs)
    assert R.compare_arrays(tmp_path/'a.npz', tmp_path/'b.npz') == []
    sub = {k: (v[:, :, [1, 2]] if k in ('cls', 'GN', 'F') else v[[1, 2]]) for k, v in arrs.items()}
    np.savez_compressed(tmp_path/'s.npz', **sub)
    assert R.compare_arrays(tmp_path/'s.npz', tmp_path/'b.npz', index=[1, 2]) == []
    arrs['F'] = arrs['F'].copy(); arrs['F'][1, 2, 3] = np.nextafter(arrs['F'][1, 2, 3], 2.)
    np.savez_compressed(tmp_path/'c.npz', **arrs)
    assert R.compare_arrays(tmp_path/'c.npz', tmp_path/'b.npz') == ['F']


def test_compare_rows_ignores_only_time_and_hash():
    v1 = [dict(task=['sync', 50., 0, 'sham'], seconds=1., sha='a', levels=[dict(end_G=[0.1])])]
    same = [dict(task=['sync', 50., 0, 'sham'], seconds=9., sha='b', levels=[dict(end_G=[0.1])])]
    diff = [dict(task=['sync', 50., 0, 'sham'], seconds=1., sha='a', levels=[dict(end_G=[0.1000000001])])]
    assert R.compare_rows(same, v1) == []
    assert R.compare_rows(diff, v1) == [['sync', 50., 0, 'sham']]


def test_batch_rows_roundtrip_through_json_unchanged():
    rows = H.run_batch('async', 50., 'sham', [0], horizon=2)
    assert R.compare_rows(rows, json.loads(json.dumps(rows))) == []


def test_run_refuses_without_protocol(tmp_path, monkeypatch):
    monkeypatch.setattr(R, 'PROTOCOL', tmp_path/'missing.json')
    try:
        R.main(['--mode', 'run', '--output', str(tmp_path/'out')])
    except SystemExit as e:
        assert 'not registered' in str(e)
    else:
        raise AssertionError('ran without protocol')
