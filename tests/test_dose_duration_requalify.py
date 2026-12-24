import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

from benchmarks.stage_response import receptor_split_plasticity as B
from benchmarks.stage_response import self_activation_plasticity as S
from benchmarks.stage_response import dose_duration_clamp as D
from benchmarks.stage_response import dose_duration_requalify as Q

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope='module')
def ref():
    return B.reference_state()[0]


@pytest.fixture
def installed(monkeypatch):
    for mod, names in ((B, ('make_cell', 'shared_model', 'VARIANTS', 'integrate', 'KW')), (S, ('make_cell', 'ARMS'))):
        for n in names:
            monkeypatch.setattr(mod, n, getattr(mod, n))
    old = dict(B.KW)
    Q.install()
    return old


def test_install_tightens_tolerances_only(installed, ref):
    assert installed == {'rtol': 1e-10, 'atol': 1e-12, 'max_step': 1.}
    assert B.KW == {'rtol': 1e-12, 'atol': 1e-14, 'max_step': 1.}
    model = B.shared_model(D.ARM, ref, 0.)
    y0 = B.parent_state('alternating_plus', 'BDF')
    t, tight = D.integrate(model, y0, 0., 5., 'BDF')
    B.KW = installed
    _, loose = D.integrate(model, y0, 0., 5., 'BDF')
    d = np.max(np.abs(tight[:, :4*B.N+1]-loose[:, :4*B.N+1]))
    assert t[-1] == 5. and 0 < d < 1e-6  # the integrators read B.KW at call time


def test_no_clamp_tasks_and_grid_unchanged():
    grid = D.d_grid_tasks()
    assert len(grid) == 444 and {t[0] for t in grid} == {'free'}


def _b(lo, hi):
    return {'lo': lo, 'hi': hi, 'monotone': True}


def test_reproduction_rule():
    def dm(shift, never_at=None):
        rows = {}
        for s in D.S_GRID:
            rows[str(s)] = {'refined_bracket': _b(600, None) if never_at is not None and s >= never_at
                            else _b(1+s+shift, 1.01+s+shift)}
        return {p: {'rows': rows, 's_crit': {'lo': .8+shift, 'hi': .802+shift}} for p in D.STARTS}
    assert Q.reproduction(dm(0., .85), dm(.001, .85))['holds']
    assert not Q.reproduction(dm(0., .85), dm(.005, .85))['holds']  # s_crit brackets (width .002) move apart
    assert not Q.reproduction(dm(0., .85), dm(.02, .85))['holds']  # brackets move apart
    assert not Q.reproduction(dm(0., .85), dm(0., .9))['holds']    # 'never' vs finite at s = 0.85


def test_interpret_d_matches_registered_rules():
    def start(scale, sc, near):
        rows = {str(s): {'refined_bracket': _b(.5*scale*(1+s), .51*scale*(1+s))} for s in D.S_GRID}
        for s in near:
            x = sc[0]+.001-s
            rows[str(s)] = {'refined_bracket': _b(2*x**-.5/1.01, 2*x**-.5)}
        return {'rows': rows, 's_crit': {'lo': sc[0], 'hi': sc[1]}, 'hi_persistent': True, 'near_critical_s': near}
    dm = {'alternating_plus': start(1., (.84, .842), [.837, .83, .81, .74]),
          'long_plus': start(1.6, (.8, .802), [.797, .79, .77, .69])}
    cont = {'alternating_plus': {'s_f': .842}, 'long_plus': {'s_f': .78}}
    cm = {f'{c}-{p}': {'config': c, 'profile': p, 'level': None if c == 'own' else D.LEVELS[int(c[5:])],
                       'denominator': 8, 'refined_bracket': _b(.5, .51)} for c, p in D.c_configs()}
    full = D.interpret(dm, cm, cont, True)
    mine = Q.interpret_d(dm, cont, True)
    assert set(mine) == {k for k in full if not k.startswith('C')}
    assert all(json.dumps(mine[k], default=str) == json.dumps(full[k], default=str) for k in mine)


@pytest.mark.skipif(not (D.V1/'cases.json').exists(), reason='replication source not available')
def test_tolerance_consistency_on_v1_files(tmp_path, ref, installed):
    (tmp_path/'cases').mkdir()
    idx = {}
    for t in D.replication_tasks():
        (tmp_path/'cases'/f'{D.key(t)}.npz').symlink_to(D.V1/'cases'/D.v1_name(t))
        idx[t] = json.loads((D.V1/'cases'/D.v1_name(t).replace('.npz', '.json')).read_text())
    assert Q.tolerance_consistency(tmp_path, ref, idx) == {'compared': 48, 'max_normalized_difference': 0.,
                                                            'box_disagreements': 0}


def test_refuses_without_protocol(tmp_path):
    if Q.PROTOCOL.exists():
        return
    p = subprocess.run([sys.executable, '-m', 'benchmarks.stage_response.dose_duration_requalify',
                        '--output', str(tmp_path/'x')], cwd=ROOT, capture_output=True, text=True,
                       env={'PYTHONPATH': str(ROOT), 'PATH': '/usr/bin:/bin'})
    assert p.returncode != 0 and 'register' in (p.stdout+p.stderr) and not (tmp_path/'x').exists()
