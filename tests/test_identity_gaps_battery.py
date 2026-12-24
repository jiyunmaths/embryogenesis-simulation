import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

from benchmarks.stage_response import receptor_split_plasticity as B
from benchmarks.stage_response import self_activation_plasticity as S
from benchmarks.stage_response import heterogeneity_noise_plasticity as H
from benchmarks.stage_response import identity_gaps_battery as X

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
    X.C.configure()


def test_cluster_bound_matches_formula():
    G = np.r_[np.full(8, 2.), np.zeros(8)]
    N = np.r_[np.zeros(8), np.full(8, 3.8)]
    box = B.boxes(G, N)
    assert X.cluster_bound(G, N, box) == pytest.approx(-0.752941, abs=1e-6)
    G5 = np.r_[np.full(5, 2.), np.zeros(11)]
    N5 = np.r_[np.zeros(5), np.full(11, 3.8)]
    assert X.cluster_bound(G5, N5, B.boxes(G5, N5)) == pytest.approx(-0.647059, abs=1e-6)


def test_rho_ties_and_random_within_cluster():
    G = np.r_[np.full(8, 2.), np.zeros(8)]
    N = np.r_[np.zeros(8), np.full(8, 3.8)]
    assert X.rho((G+1e-4)*(1+1e-12*np.arange(16)), (N+1e-4)*(1-1e-12*np.arange(16))) == -1.
    assert X.rho((G+1e-4)*(1+1e-7*np.arange(16)), (N+1e-4)*(1-1e-7*np.arange(16))) == pytest.approx(-1.)
    assert X.rho((G+1e-4)*(1+1e-7*np.arange(16)), (N+1e-4)*(1+1e-7*np.arange(16)), 1e-6) == -1.
    rng = np.random.default_rng(0)
    vals = [X.rho((G+.01)*X.lognormal(rng, .1, 16), (N+.05)*X.lognormal(rng, .1, 16)) for _ in range(400)]
    assert np.mean(vals) == pytest.approx(-0.7529, abs=.02)
    assert X.rho(np.ones(16), N) is None


def test_pool_matches_heterogeneous_model(configured, ref):
    y = B.parent_state('alternating_plus', 'BDF')
    g = X.lognormal(np.random.default_rng(1), .1, 16)
    pool = X.Pool([X.make_cell(ref, gi) for gi in g], X.lig_params(ref))
    het = H.hetero_model(ref, g, 1.)
    assert np.allclose(pool.rhs(0., y)[:65], het.rhs(0., y[:65]), rtol=0, atol=1e-14)
    J = pool.jac(0., y)
    h = 1e-7
    num = np.column_stack([(pool.rhs(0., y+h*e)-pool.rhs(0., y-h*e))/(2*h) for e in np.eye(y.size)])
    assert np.max(np.abs(J-num)) < 1e-5


def test_factor_draws_and_capacity_cell(configured, ref):
    g, a, b = X.draw_factors('capacity', .1, 'long_plus', 3)
    assert np.all(g == 1) and np.array_equal(a, b) and not np.allclose(a, 1)
    g, a, b = X.draw_factors('two_axis', .1, 'long_plus', 3)
    assert not np.allclose(a, b)
    g2, _, _ = X.draw_factors('gain', .1, 'long_plus', 3)
    assert not np.allclose(g2, 1) and np.array_equal(g2, X.draw_factors('gain', .1, 'long_plus', 3)[0])
    c = X.make_cell(ref, 1., 1.5, .5)
    p = X.arm_params()
    assert c.parameters['vsg2'] == pytest.approx(1.5*p['vsg2']) and c.parameters['vsn2'] == pytest.approx(.5*p['vsn2'])


def test_perturb_remove_and_add(configured, ref):
    X0 = np.array([[2., .05, 4.6, .4], [0., 3.8, .3, .03]]*8)
    cells = [X.make_cell(ref) for _ in range(16)]
    nc, Xn, keep, box = X.perturb(cells, X0, .07, 'remove_N', 3, ref)
    assert len(nc) == 13 and Xn.shape == (13, 4) and list(keep[:3]) == [0, 2, 4] and 1 not in keep
    nc, Xn, keep, box = X.perturb(cells, X0, .07, 'add_G', 4, ref)
    assert len(nc) == 20 and np.allclose(Xn[-1], X0[0])
    assert X.perturb(cells, X0, .07, 'remove_G', 9, ref) is None


def test_task_counts_and_fold_design():
    assert len(X.t1_tasks()) == 3*3*2*(16+4)
    assert len(X.t2_tasks()) == 2*20
    assert len(X.t3_tasks()) == 21*(2+2*(16+2))
    assert len(X.t4_tasks()) == 6
    assert X.f_after('alternating_plus', 'remove_N', 3) == pytest.approx(5/13)
    fold = X.F_FOLD_FRACTION
    assert X.f_after('alternating_plus', 'remove_N', 1) > fold+.01 and X.f_after('long_plus', 'remove_N', 8) < fold-.01
    assert X.f_after('alternating_plus', 'add_G', 4) < fold-.01 and X.f_after('long_plus', 'add_G', 12) < fold-.01


def test_short_t3_path(configured, ref, tmp_path, monkeypatch):
    monkeypatch.setattr(X, 'RELAX', 20.)
    monkeypatch.setattr(X, 'T3_END', 140.)
    (tmp_path/'cases').mkdir()
    B._init(str(tmp_path), ref.tolist())
    row = X.run_t3(('T3', 'alternating_plus', .1, 0, 'remove_N', 3, 'BDF'))
    assert row['n_after'] == 13 and row['budget_relative'] < 1e-9 and row['physical_slack'] < 1e-9


def test_refuses_without_protocol(tmp_path):
    if X.PROTOCOL.exists():
        return
    p = subprocess.run([sys.executable, '-m', 'benchmarks.stage_response.identity_gaps_battery',
                        '--output', str(tmp_path/'x')], cwd=ROOT, capture_output=True, text=True,
                       env={'PYTHONPATH': str(ROOT), 'PATH': '/usr/bin:/bin'})
    assert p.returncode != 0 and 'register' in (p.stdout+p.stderr) and not (tmp_path/'x').exists()
