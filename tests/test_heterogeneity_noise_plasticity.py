import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

from benchmarks.stage_response import receptor_split_plasticity as B
from benchmarks.stage_response import self_activation_plasticity as S
from benchmarks.stage_response import ligand_rescaled_self_activation as L
from benchmarks.stage_response import heterogeneity_noise_plasticity as H

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope='module')
def ref():
    return B.reference_state()[0]


@pytest.fixture
def installed(monkeypatch):
    for mod, names in ((B, ('make_cell', 'shared_model', 'VARIANTS', 'integrate', 'KW')), (S, ('make_cell', 'ARMS'))):
        for n in names:
            monkeypatch.setattr(mod, n, getattr(mod, n))
    H.install()


def test_arm_drift_matches_receptor_variant_circuit(installed, ref):
    p = L.arm_parameters(H.ARM)
    rng = np.random.default_rng(0)
    for e in (1., .6, 0.):
        cell = L.make_cell(H.ARM, ref, e)
        for _ in range(5):
            x = rng.uniform(0, 1, 4)*np.r_[3, 5, 2, 1]
            F = rng.uniform(.01, .2)
            pG, dG, pN, dN, pR, dR, dE = H.arm_terms(p, *x, F, e)
            assert np.allclose([pG-dG, pN-dN, pR-dR, dE], cell.rhs(x, F), rtol=0, atol=1e-13)


def test_cell_depends_on_e_and_F_only_through_u(installed, ref):
    x = B.parent_state('long_plus', 'BDF')[:4]
    kd = H.kd()
    for e, F in ((1., .0676), (.6, .0929), (.85, .2)):
        u = e*F/(F+kd)
        F2 = .5
        e2 = u*(F2+kd)/F2
        a = L.make_cell(H.ARM, ref, e).rhs(x, F)
        b = L.make_cell(H.ARM, ref, e2).rhs(x, F2)
        assert np.allclose(a, b, rtol=0, atol=1e-14)


def test_heterogeneous_pool_reduces_to_shared_pool_and_jacobian(installed, ref):
    y = B.parent_state('alternating_plus', 'BDF')[:4*B.N+1]
    base = B.shared_model(H.ARM, ref, .7)
    hom = H.hetero_model(ref, np.ones(B.N), .7)
    assert np.array_equal(hom.rhs(0., y), base.rhs(0., y)) and np.array_equal(hom.jacobian(0., y), base.jacobian(0., y))
    het = H.hetero_model(ref, H.gains(.2, 3), .7)
    J, h = het.jacobian(0., y), 1e-7
    fd = np.column_stack([(het.rhs(0., y+h*e)-het.rhs(0., y-h*e))/(2*h) for e in np.eye(len(y))])
    assert np.max(np.abs(J-fd)) < 1e-6
    assert [c.erk_scale for c in het.cells] == pytest.approx(list(.7*H.gains(.2, 3)))


def test_gains_are_paired_across_cv():
    assert np.array_equal(H.gains(0., 5), np.ones(B.N))
    a, b = H.gains(.05, 2), H.gains(.2, 2)
    assert np.array_equal(np.argsort(a), np.argsort(b))
    big = np.exp(np.sqrt(np.log(1.04))*np.random.default_rng(1).standard_normal(200000)-np.log(1.04)/2)
    assert abs(big.mean()-1) < .005 and abs(big.std()/big.mean()-.2) < .005  # the lognormal law gives mean 1, CV 0.2


def test_task_counts():
    h = H.h_tasks()
    assert len(h) == 1560 and len(set(h)) == 1560
    assert sum(t[7] == 'Radau' for t in h) == 312
    assert len(H.zero_tasks()) == 4 and len(H.n_jobs()) == 6
    br = H.n_branches('alternating_plus')
    assert len(br) == 10 and br[0] == ('sham', 1., 0.) and ('inhibit', .9, 100.) in br and ('inhibit', 0., .25) in br
    assert ('inhibit', .57, 100.) in H.n_branches('long_plus')


def test_noise_free_em_step_matches_drift(installed, ref):
    p, lig = H.arm_noise_parameters(ref)
    y = B.parent_state('alternating_plus', 'BDF')
    pool = H.NoisyPool(y[:4*B.N].reshape(1, 1, B.N, 4), np.full((1, 1), y[4*B.N]), 0., p, lig)
    pool.step(1e-3, np.ones((1, B.N, 3)), .6)
    f = B.shared_model(H.ARM, ref, .6).rhs(0., y[:4*B.N+1])
    em = np.r_[pool.x[0, 0].ravel(), pool.F[0, 0]]
    assert np.allclose(em, y[:4*B.N+1]+1e-3*f, rtol=0, atol=1e-14) and pool.clips == 0


def test_run_n_short(installed, ref, tmp_path, monkeypatch):
    for name, v in (('RELAX', .1), ('FOLLOW', .1), ('HORIZON', .2), ('WINDOW', .05), ('N_COMPLETE', (.05,)), ('PARTIAL_D', .05)):
        monkeypatch.setattr(H, name, v)
    (tmp_path/'cases').mkdir()
    B._init(str(tmp_path), ref.tolist())
    row = H.run_n(('N', 'long_plus', 100.), populations=3)
    arr = np.load(tmp_path/'cases'/'N-long_plus-100.0.npz')
    assert row['populations'] == 3 and len(row['branches']) == 4
    assert arr['fine_end_GN'].shape == (4, 3, B.N, 2) and arr['coarse_relaxed_GN'].shape == (3, B.N, 2)
    assert np.all(arr['fine_end_GN'] >= 0)
    assert set(row['large_clips']) == {'fine', 'coarse'} and len(row['component_clips']['fine']) == 4


def test_clip_accounting_separates_near_zero_from_large(installed, ref):
    p, lig = H.arm_noise_parameters(ref)
    y = B.parent_state('alternating_plus', 'BDF')
    x = y[:4*B.N].reshape(1, 1, B.N, 4).copy()
    x[0, 0, 0, 0], x[0, 0, 1, 0] = 1e-4, .5  # one near-zero G, one large G
    pool = H.NoisyPool(x, np.full((1, 1), y[4*B.N]), 1., p, lig)
    xi = np.zeros((1, B.N, 3))
    xi[0, 0, 0] = xi[0, 1, 0] = -1e6  # force both below zero
    pool.step(1e-3, xi, 1.)
    assert pool.component_clips[0] == 2 and pool.large_clips == 1 and pool.x[0, 0, 0, 0] == 0.


def test_h_assessment_on_synthetic_population():
    g = np.array([.7, .8, .9, 1., 1.1, 1.2]+[1.]*10)
    start = np.array([1]*6+[-1]*10)
    sham = {'readouts': {'start': {'box': start.tolist()}, 'relaxed': {'box': start.tolist()}}}
    idx = {('H', .1, 0, 'alternating_plus', 'sham', 1., 0, 'BDF'): sham}
    u_f, F = .0277, .07
    s = .85
    u = g*s*F/(F+2)
    ce = np.where((u > u_f) & (start == 1), 1, -1)
    end = np.where(np.arange(16) < 2, -1, start)  # two lowest-gain cells convert
    idx[('H', .1, 0, 'alternating_plus', 'inhibit', s, H.HOLD_D, 'BDF')] = {'readouts': {
        'gains': g.tolist(), 'relaxed': {'F': F}, 'u_challenge_end': u.tolist(),
        'challenge_end': {'box': ce.tolist()}, 'end': {'box': end.tolist()}}}
    idx[('H', .1, 0, 'alternating_plus', 'inhibit', 0., 1, 'BDF')] = {'readouts': {
        'gains': g.tolist(), 'end': {'box': end.tolist()}}}
    out = H.h_assess(idx, H.h_masks(idx), u_f)
    assert out['H1']['accuracy'] == 1. and out['H4']['partial_cases'] == 1 and out['H4']['holds']
    predicted = int(((g*s*F/(F+2) <= u_f) & (start == 1)).sum())
    assert out['H3']['holds'] == (2 < predicted)


def test_n_interpretation_and_interpolation():
    assert H.interp_d([1, 2, 3], [0., .5, 1.], .9) == pytest.approx(2.8)
    assert H.interp_d([1, 2], [0., None], .5) is None
    curves = {1000.: [0, 0, .5, 1, 1, 1, 1], 300.: [0, .55, .8, 1, 1, 1, 1], 100.: [.05, .6, .85, .95, 1, 1, 1]}
    res = {}
    for p in H.STARTS:
        for w, sham in ((1000., 0.), (300., .02), (100., .1)):
            br = {'sham-1.0-0.0': {'p': sham}}
            for d, v in zip(H.N_COMPLETE, curves[w]):
                br[f'inhibit-0.0-{float(d)}'] = {'p': float(v)}
            for s in H.PARTIAL[p]:
                br[f'inhibit-{s}-{float(H.PARTIAL_D)}'] = {'p': .3 if w == 100. else 0.}
            res[f'{p}-{w:g}'] = {'branches': br}
    out = H.n_interpret(res)
    assert out['N1_holds'] and out['N2_holds'] and out['N3_holds'] and out['N4_holds'] and out['N5_holds']


def test_refuses_without_protocol(tmp_path):
    if H.PROTOCOL.exists():
        return
    p = subprocess.run([sys.executable, '-m', 'benchmarks.stage_response.heterogeneity_noise_plasticity',
                        '--output', str(tmp_path/'x')], cwd=ROOT, capture_output=True, text=True,
                       env={'PYTHONPATH': str(ROOT), 'PATH': '/usr/bin:/bin'})
    assert p.returncode != 0 and 'register' in (p.stdout+p.stderr) and not (tmp_path/'x').exists()
