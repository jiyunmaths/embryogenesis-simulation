import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

from benchmarks.stage_response import receptor_split_plasticity as B
from benchmarks.stage_response import self_activation_plasticity as S
from benchmarks.stage_response import ligand_rescaled_self_activation as L
from benchmarks.stage_response import dose_duration_clamp as D
from benchmarks.stage_response import heterogeneity_noise_plasticity as H
from benchmarks.stage_response import heterogeneity_noise_corrected as C

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope='module')
def ref():
    return B.reference_state()[0]


@pytest.fixture
def configured(monkeypatch):
    for mod, names in ((B, ('make_cell', 'shared_model', 'VARIANTS', 'integrate', 'KW')), (S, ('make_cell', 'ARMS')),
                       (H, ('SEED', 'HOLDS', 'COMPLETE', 'n_branches', 'RELAX', 'FOLLOW', 'SHAM_END'))):
        for n in names:
            monkeypatch.setattr(mod, n, getattr(mod, n))
    C.configure()
    C.configure()  # idempotent: the arm ligand must not be rescaled twice


def relaxed_8_8():
    with np.load(H.REQUALIFY/'cases'/'free-alternating_plus-sham-1.0-0-BDF.npz') as f:
        return f['state'][int(np.argmin(np.abs(f['times']-H.RELAX)))]


def test_configuration_and_task_counts(configured, ref):
    H.arm_noise_parameters(ref)  # raises if Kaf was rescaled twice
    assert H.SEED == 20261122 and H.HOLDS == C.HOLDS and H.COMPLETE == ()
    h = H.h_tasks()
    assert len(h) == 1200 and len(set(h)) == 1200 and sum(t[7] == 'Radau' for t in h) == 240
    assert sum(t[4] == 'inhibit' and t[7] == 'BDF' for t in h) == 864
    for p in H.STARTS:
        br = H.n_branches(p)
        assert len(br) == 22 and br[0] == ('sham', 1., 0.) and br[-2:] == [('inhibit', 0., 2.), ('inhibit', 0., 5.)]
        lo, hi = C.FREE_STEP[p]
        assert lo in C.D_FINE[p] and hi in C.D_FINE[p] and lo < C.BRACKET[p][0] < C.BRACKET[p][1] <= hi
    assert C.D_FINE[D.EIGHT_EIGHT][0] == .3 and C.D_FINE[D.EIGHT_EIGHT][-1] == 1.2
    assert C.D_FINE[D.FIVE_ELEVEN][0] == .55 and C.D_FINE[D.FIVE_ELEVEN][-1] == 1.45
    assert len(C.n_jobs()) == 6 and len(C.free_jobs()) == 2


def test_requalify_bracket_matches(configured):
    got, ok = C.requalify_bracket_check()
    assert ok, got


def test_sign_table_and_random_check(configured, ref):
    J = np.where(C.SIGNS != 0, C.SIGNS*.5, 0.)+np.diag([-1., -1., -1., -1.])
    assert C.sign_violations(J) == 0
    J[0, 2] = 1e-3
    assert C.sign_violations(J) == 1
    out = C.random_sign_check(ref, n=300)
    assert out['states_with_sign_violation'] == 0 and out['states_with_e_violation'] == 0


def test_pool_production_matches_relaxed_steady_state(configured, ref):
    y = relaxed_8_8()
    _, lig = H.arm_noise_parameters(ref)
    q = C.production(lig, y[1:4*B.N:4])
    model = B.shared_model(H.ARM, ref)
    assert np.allclose(q, model.production(y[:4*B.N+1]), rtol=0, atol=1e-15)
    assert abs(q.mean()-lig['kdf']*y[4*B.N]) < 1e-6  # relaxed pool is at its steady level


def test_lone_cell_exit_above_and_below_fold(configured, ref):
    y = relaxed_8_8()
    box = B.boxes(y[:4*B.N:4], y[1:4*B.N:4])
    i = int(np.flatnonzero(box == 1)[0])
    x0, F = y[4*i:4*i+4], y[4*B.N]
    e_for = lambda ratio: ratio*H.U_F_KNOWN*(F+H.kd())/F
    assert C.lone_exit_time(L.make_cell(H.ARM, ref, e_for(1.05)), x0, F, 600.) == float('inf')
    T = C.lone_exit_time(L.make_cell(H.ARM, ref, e_for(.9)), x0, F, 600.)
    assert 0 < T < 600


def test_race_predict_rescues_late_cell(configured):
    kd, u_f = H.kd(), .0277
    F0 = .07
    g = np.ones(B.N)
    g[0], g[1] = .90, .99
    s = u_f/(F0/(F0+kd))  # u0 = u_f * g
    race = {'q_relaxed': [F0*.0825]*B.N, 'q_Nhigh': 10*F0*.0825, 'F_relaxed': F0, 'kdf': .0825, 'hold': 600.,
            'T_exit': [5.]+[200.]+[None]*(B.N-2)}
    pred = C.race_predict(race, g, s, u_f, [0, 1])
    assert pred == {0: False, 1: True}
    race['q_Nhigh'] = F0*.0825  # no pool rise: both convert
    assert C.race_predict(race, g, s, u_f, [0, 1]) == {0: False, 1: False}
    race['T_exit'][1] = None    # never exits within the hold: stays G-high
    assert C.race_predict(race, g, s, u_f, [0, 1])[1] is True


def test_run_c_h_short_path(configured, ref, tmp_path, monkeypatch):
    monkeypatch.setattr(H, 'RELAX', 10.)
    monkeypatch.setattr(H, 'FOLLOW', 10.)
    (tmp_path/'cases').mkdir()
    B._init(str(tmp_path), ref.tolist())
    row = C.run_c_h(('H', .2, 0, 'alternating_plus', 'inhibit', .5, 20, 'BDF'))
    assert set(row['race']) >= {'u0', 'T_exit', 'computed', 'q_relaxed', 'q_Nhigh', 'F_relaxed'}
    assert row['sign_check']['violations'] == 0 and row['sign_check']['states'] > 0
    assert row['challenge_min_F_ratio'] > 0
    sham = C.run_c_h(('H', .2, 0, 'alternating_plus', 'sham', 1., 0, 'BDF'))
    assert 'race' not in sham


def test_classify_and_interpretation():
    br = C.BRACKET
    assert C.classify([.5, .56], br[D.EIGHT_EIGHT]) == 'shorter'
    assert C.classify([.58, .6], br[D.EIGHT_EIGHT]) == 'longer'
    assert C.classify([.56, .58], br[D.EIGHT_EIGHT]) == 'indistinguishable'
    assert C.classify(None, br[D.EIGHT_EIGHT]) == 'indistinguishable'
    d50 = {D.EIGHT_EIGHT: {'1000': {'d50': .57, 'ci95': [.565, .575]}, '300': {'d50': .55, 'ci95': [.54, .56]},
                           '100': {'d50': .53, 'ci95': [.5, .56]}},
           D.FIVE_ELEVEN: {'1000': {'d50': .89, 'ci95': [.888, .895]}, '300': {'d50': .92, 'ci95': [.91, .93]},
                           '100': {'d50': .95, 'ci95': [.93, .97]}}}
    out = C.n_c_interpret(d50, {p: {'d50': .6} for p in H.STARTS})
    assert not out['N5c_holds'] and out['N5L_holds'] and out['N5m_holds']
    d50[D.FIVE_ELEVEN]['100']['d50'] = None
    assert not C.n_c_interpret(d50, {p: {'d50': .6} for p in H.STARTS})['N5m_holds']


def test_free_step_and_widths():
    p = D.EIGHT_EIGHT
    pd = {str(d): (0. if d <= .55 else 1.) for d in C.D_FINE[p]}
    assert C.free_step(pd, p)[0]
    pd[str(.6)] = 0.
    assert not C.free_step(pd, p)[0]
    ds = [.3, .4, .5, .6]
    assert C.widths({'0.3': 0., '0.4': .2, '0.5': .8, '0.6': 1.}, ds) == pytest.approx(.55-.35, abs=1e-12)
    assert C.widths({'0.3': 0., '0.4': .5, '0.5': .5, '0.6': .5}, ds) is None


def test_d50_bootstrap_synthetic(tmp_path, monkeypatch):
    (tmp_path/'cases').mkdir()
    P, cells = 20, B.N
    ds = [.3, .4, .5]
    rel = np.zeros((P, cells, 2))
    rel[..., 0], rel[..., 1] = 2., 0.          # all G-high in relaxation
    end = np.zeros((4, P, cells, 2))
    end[..., 0], end[..., 1] = 2., 0.
    frac = {1: 0., 2: .5, 3: 1.}               # branch index -> converted fraction (sham at 0)
    for j, f in frac.items():
        k = int(f*cells)
        end[j, :, :k, 0], end[j, :, :k, 1] = 0., 2.
    arrays = {f'{lv}_{n}': v for lv in ('fine', 'coarse') for n, v in
              (('relaxed_GN', rel), ('end_GN', end), ('challenge_end_GN', end), ('relaxed_F', np.zeros(P)))}
    np.savez(tmp_path/'cases'/'N-x-300.0.npz', **arrays)
    row = {'task': ['N', 'x', 300.], 'branches': [['sham', 1., 0.]]+[['inhibit', 0., d] for d in ds]}
    out = C.d50_bootstrap(tmp_path, row, ds)
    assert out['d50'] == pytest.approx(.4) and out['ci95'] == pytest.approx([.4, .4]) and out['undefined_resamples'] == 0


def test_refuses_without_protocol(tmp_path):
    if C.PROTOCOL.exists():
        return
    p = subprocess.run([sys.executable, '-m', 'benchmarks.stage_response.heterogeneity_noise_corrected',
                        '--output', str(tmp_path/'x')], cwd=ROOT, capture_output=True, text=True,
                       env={'PYTHONPATH': str(ROOT), 'PATH': '/usr/bin:/bin'})
    assert p.returncode != 0 and 'register' in (p.stdout+p.stderr) and not (tmp_path/'x').exists()
