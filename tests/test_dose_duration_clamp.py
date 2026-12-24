import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

from benchmarks.stage_response import receptor_split_plasticity as B
from benchmarks.stage_response import self_activation_plasticity as S
from benchmarks.stage_response import exposure_threshold as E
from benchmarks.stage_response import dose_duration_clamp as D

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope='module')
def ref():
    return B.reference_state()[0]


@pytest.fixture
def installed(monkeypatch):
    for mod, names in ((B, ('make_cell', 'shared_model', 'VARIANTS', 'integrate')), (S, ('make_cell', 'ARMS'))):
        for n in names:
            monkeypatch.setattr(mod, n, getattr(mod, n))
    D.install()


def test_task_grids():
    d, c = D.d_grid_tasks(), D.c_grid_tasks()
    assert len(d) == 444 and len(set(d)) == 444
    assert len(D.c_configs()) == 12 and len(c) == 236 and len(set(c)) == 236
    assert {t[0] for t in d} == {'free'} and 'free' not in {t[0] for t in c}
    assert ('clamp1', 'long_plus') in D.c_configs() and ('clamp5', 'long_plus') in D.c_configs()
    assert D.LEVELS[1] == D.F88 and D.LEVELS[5] == D.F511


def test_v1_names_cover_replication():
    tasks = D.replication_tasks()
    assert len(tasks) == 48 and all(t in set(D.d_grid_tasks()) for t in tasks)
    names = {D.v1_name(t) for t in tasks}
    assert 'g1_n3_L-alternating_plus-inhibit-0.25-BDF.npz' in names
    assert 'g1_n3_L-long_plus-inhibit_s0.5-100-Radau.npz' in names and 'g1_n3_L-long_plus-sham-0-BDF.npz' in names
    if (D.V1/'cases').exists():
        assert all((D.V1/'cases'/n).exists() for n in names)


def test_segments_clamp_placement(installed, ref):
    _, free = D.segments(('free', 'long_plus', 'inhibit', .5, 2, 'BDF'), ref)
    _, own = D.segments(('own', 'long_plus', 'inhibit', 0., 2, 'BDF'), ref)
    _, cl = D.segments(('clamp3', 'long_plus', 'inhibit', 0., 2, 'BDF'), ref)
    assert [s[3] for s in free] == [False]*3 and [s[3] for s in own] == [False, True, True] and all(s[3] for s in cl)
    assert free[1][2].cell.erk_scale == .5 and own[1][2].cell.erk_scale == 0. and free[2][2].cell.erk_scale == 1.
    assert free[1][:2] == (600., 602.)


def test_clamp_freezes_pool_and_decouples_cells(installed, ref):
    model = B.shared_model(D.ARM, ref)
    y0 = B.parent_state('alternating_plus', 'BDF')
    y1 = y0.copy()
    y1[1] *= .9  # perturb cell 0's NANOG only (it drives ligand production)
    t, A = D.integrate(model, y0, 0., 20., 'BDF', clamp=True)
    _, Bt = D.integrate(model, y1, 0., 20., 'BDF', clamp=True)
    k = 4*B.N
    assert t[-1] == 20. and np.all(A[:, k] == y0[k]) and np.all(Bt[:, k] == y0[k])
    assert np.max(np.abs(A[:, 4:k]-Bt[:, 4:k])) < 1e-8  # other cells unaffected up to solver tolerance
    # each clamped cell follows the lone-cell equation at the fixed pool value
    from scipy.integrate import solve_ivp
    for i in (0, 5):
        lone = solve_ivp(lambda _, x: model.cell.rhs(x, y0[k]), (0., 20.), y0[4*i:4*i+4], t_eval=t, method='BDF',
                         jac=lambda _, x: model.cell.jacobian(x, y0[k]), **B.KW)
        assert np.max(np.abs(lone.y.T-A[:, 4*i:4*i+4])) < 1e-8
    _, Af = D.integrate(model, y0, 0., 20., 'BDF', clamp=False)
    assert np.ptp(Af[:, k]) > 0  # the free pool moves


def test_search_rules():
    sr = D.Search(('D',), lambda x, m: (x, m), .5, 1, 'geom')
    while not sr.done():
        x = sr.mid()
        sr.update(x, 1. if x >= .574 else 0.)
    assert sr.hi/sr.lo <= 1.02 and sr.lo < .574 <= sr.hi and len(sr.steps) <= 8
    sr = D.Search(('S',), lambda x, m: (x, m), .8, .85, 's')
    while not sr.done():
        x = sr.mid()
        sr.update(x, 1. if x < .8375 else 0.)
    assert sr.hi-sr.lo <= .002 and sr.lo < .8375 <= sr.hi
    sr = D.Search(('C',), lambda x, m: (x, m), 3, 5, 'arith')
    while not sr.done():
        x = sr.mid()
        sr.update(x, 1. if x >= 4.1 else 0.)
    assert len(sr.steps) == 8 and sr.hi-sr.lo <= .01 and sr.lo < 4.1 <= sr.hi
    assert sr.task(2., 'Radau') == (2., 'Radau')


def test_s_crit_rule():
    assert D.s_crit({0.: 1., .5: 1., .9: 0.}) == {'lo': .5, 'hi': .9}
    assert D.s_crit({0.: 0., .5: 0.}) == {'lo': None, 'hi': 0.}
    assert D.s_crit({0.: 1., .95: 1.}) == {'lo': .95, 'hi': 1.}


def test_follow_finds_a_known_fold():
    f = lambda z, s: np.array([s-z[0]**2])
    J = lambda z, s: np.array([[-2*z[0]]])
    targets = [round(1-.05*i, 10) for i in range(1, 31)]  # down to -0.5
    pts, fold = D.follow(f, J, np.array([1.]), 1., targets, np.array([1.]))
    assert fold is not None and 0. <= fold['last_s'] < 1e-4 and fold['reason'] in ('no nearby solution', 'det sign change')
    assert all(abs(z[0]-np.sqrt(s)) < 1e-6 for s, z in pts)
    pts, fold = D.follow(f, J, np.array([1.]), 1., [.9, .5], np.array([1.]))
    assert fold is None and pts[-1][0] == .5


def test_reduced_system_matches_full(installed, ref):
    y = B.parent_state('long_plus', 'BDF')[:4*B.N+1]
    groups = np.where(np.arange(B.N) % 3 == 0, 1, -1)
    cells = y[:4*B.N].reshape(B.N, 4)
    z = np.r_[cells[groups == 1].mean(0), cells[groups == -1].mean(0), y[4*B.N]]
    nG, nN = int((groups == 1).sum()), int((groups == -1).sum())
    for s in (1., .6, 0.):
        m = B.shared_model(D.ARM, ref, s)
        full = m.rhs(0., D.expand(z, groups))
        red = D.reduced_rhs(m, z, nG, nN)
        iG, iN = int(np.flatnonzero(groups == 1)[0]), int(np.flatnonzero(groups == -1)[0])
        assert np.allclose(red, np.r_[full[4*iG:4*iG+4], full[4*iN:4*iN+4], full[-1]], rtol=0, atol=1e-14)
        Jr, h = D.reduced_jacobian(m, z, nG, nN), 1e-7
        fd = np.column_stack([(D.reduced_rhs(m, z+h*e, nG, nN)-D.reduced_rhs(m, z-h*e, nG, nN))/(2*h) for e in np.eye(9)])
        assert np.max(np.abs(Jr-fd)) < 1e-6


def _row(lo, hi):
    return {'refined_bracket': {'lo': lo, 'hi': hi, 'monotone': True}}


def test_interpretation_on_synthetic_report():
    def start(scale, sc, near):
        rows = {str(s): _row(.5*scale*(1+s), .51*scale*(1+s)) for s in D.S_GRID}
        for s in near:
            x = sc[0]+.001-s
            rows[str(s)] = _row(2*x**-.5/1.01, 2*x**-.5)
        return {'rows': rows, 's_crit': {'lo': sc[0], 'hi': sc[1]}, 'hi_persistent': True, 'near_critical_s': near}
    dm = {'alternating_plus': start(1., (.84, .842), [.837, .83, .81, .74]),
          'long_plus': start(1.6, (.8, .802), [.797, .79, .77, .69])}
    cont = {'alternating_plus': {'s_f': .842}, 'long_plus': {'s_f': .78}}
    cm = {}
    for config, p in D.c_configs():
        lv = None if config == 'own' else D.LEVELS[int(config[5:])]
        b = _row(.5, .51) if config == 'own' and p == 'alternating_plus' else \
            _row(.88, .89) if config == 'own' else _row(10*lv-.1, 10*lv-.09)
        cm[f'{config}-{p}'] = {'config': config, 'profile': p, 'level': lv, 'denominator': 8, **b}
    out = D.interpret(dm, cm, cont, True)
    assert out['D1_critical_dose_inside_grid'] and out['D2_monotone'] and out['D3_eight_eight_below_at_every_s']
    assert out['s_crit_eight_eight_above']
    assert out['D4']['alternating_plus']['class'] == 'ghost_limited' and out['D4']['long_plus']['class'] == 'separatrix_limited'
    assert not out['D4_ghost_limited_both']
    assert out['D5']['alternating_plus']['in_range'] and abs(out['D5']['alternating_plus']['slope']+.5) < .05
    assert out['C1_monotone_in_F'] and out['C3_swap_overlaps_both']
    assert out['C2']['same_order_nonoverlap'] and out['C4_dynamic_feedback_some_start']


@pytest.mark.skipif(not (D.V1/'cases.json').exists(), reason='replication source not available')
def test_replication_function_on_v1_files(tmp_path, ref, installed):
    (tmp_path/'cases').mkdir()
    for t in D.replication_tasks():
        (tmp_path/'cases'/f'{D.key(t)}.npz').symlink_to(D.V1/'cases'/D.v1_name(t))
    assert D.replication(tmp_path, ref) == {'compared': 48, 'max_normalized_difference': 0.}


def test_refuses_without_protocol(tmp_path):
    if D.PROTOCOL.exists():
        return
    p = subprocess.run([sys.executable, '-m', 'benchmarks.stage_response.dose_duration_clamp',
                        '--output', str(tmp_path/'x')], cwd=ROOT, capture_output=True, text=True,
                       env={'PYTHONPATH': str(ROOT), 'PATH': '/usr/bin:/bin'})
    assert p.returncode != 0 and 'register' in (p.stdout+p.stderr) and not (tmp_path/'x').exists()
