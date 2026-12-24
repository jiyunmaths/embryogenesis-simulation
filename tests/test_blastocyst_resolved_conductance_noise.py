"""Unit tests for the resolved-conductance/noise runner.  Synthetic fixtures only: no archived history is read."""
import numpy as np
import pytest

from benchmarks import blastocyst_resolved_conductance_noise as rc
from benchmarks import blastocyst_power_network as pn
from benchmarks.blastocyst_hydraulics import VSTAR


def toy(n_p=6, n_v=5, seed=0):
    """Small sealed pocket/vertex network with the fields the runner uses."""
    rng = np.random.default_rng(seed)
    b = np.zeros((n_p, n_v))
    for p in range(n_p):
        vs = rng.choice(n_v, size=3, replace=False)
        b[p, vs] = 1.0 / 3.0
    lap = np.zeros((n_v, n_v))
    for u in range(n_v):
        w = (u + 1) % n_v
        g = pn.G_PJ * rng.uniform(0.5, 2.0)
        lap[u, u] += g; lap[w, w] += g; lap[u, w] -= g; lap[w, u] -= g
    pos = rng.normal(size=(n_p, 3))
    return dict(n_contacts=n_p, n_foam_vertices=n_v, B_pv=b, L_pj=lap, areas_p=rng.uniform(0.5, 1.5, n_p),
                positions=pos, center0=np.zeros(3), r_env=2.0, exposed=np.zeros(n_p, bool),
                pairs=[(i, i + 1) for i in range(n_p)], ids=np.arange(100, 100 + n_p + 1),
                feedback_spec=dict(cg=0.25, n_star=1.0), n_conc=np.exp(rng.normal(size=n_p + 1)))


def test_conductance_scaling_is_exact():
    emb = toy()
    k1 = rc.sealed_keff(emb)
    for s in (1e-1, 1e-4, rc.S_NARROW):
        direct = rc.sealed_keff(emb, g_port=s * pn.G_PORT, l_pj=s * emb['L_pj'])
        assert np.allclose(direct, s * k1, rtol=1e-10, atol=1e-300)
    assert np.allclose(k1.sum(axis=1), 0.0, atol=1e-9 * np.abs(k1).max())
    assert np.all(np.diag(k1) > 0)


def test_slit_ratios():
    assert rc.S_NARROW == pytest.approx(5.0e-7)
    assert rc.S_WIDE == pytest.approx(2.15e-6)


def test_noise_volumes_deterministic_and_conserving():
    a = rc.noise_volumes(50, 1e-2, 3, 7)
    assert np.array_equal(a, rc.noise_volumes(50, 1e-2, 3, 7))
    assert not np.array_equal(a, rc.noise_volumes(50, 1e-2, 3, 8))
    assert not np.array_equal(a, rc.noise_volumes(50, 1e-2, 4, 7))
    assert a.sum() == pytest.approx(50 * VSTAR, rel=1e-13)
    assert np.std(a / VSTAR) == pytest.approx(1e-2, rel=0.3)


def test_area_seed_matches_v3_formula():
    emb = toy()
    assert np.allclose(rc.area_seed_volumes(emb, 0), VSTAR)
    v = rc.area_seed_volumes(emb, 1)
    assert v.sum() == pytest.approx(6 * VSTAR)
    assert np.argmax(v) == np.argmax(emb['areas_p'])


def test_tension_reversal_mirrors():
    emb = toy()
    g, r = rc.tension(emb, 'ng'), rc.tension(emb, 'ng_reversed')
    assert np.allclose(g + r, 4.0)
    assert np.allclose(rc.tension(emb, 'uniform'), 2.0)


def test_dominance_rule():
    t = np.arange(6) * 0.2
    tot = np.ones(6)
    sh = np.array([[.5, .5], [.85, .15], [.85, .15], [.7, .3], [.9, .1], [.9, .1]])
    assert rc.dominance_time(t, sh, tot) is None
    sh[3] = [.81, .19]
    assert rc.dominance_time(t, sh, tot) == pytest.approx(0.2)


def test_solve_budget_and_decoupled_limit():
    emb = toy()
    k1 = rc.sealed_keff(emb)
    v0 = rc.noise_volumes(6, 1e-2, 0, 0)
    gam = rc.tension(emb, 'uniform')
    r = rc.solve(k1, 1.0, v0, gam, 6.0, 'fine')
    assert r['water_budget_error'] < 1e-7
    # with no exchange every pocket only pumps, so the initial ordering is kept
    r0 = rc.solve(k1, 0.0, v0, gam, 6.0, 'fine')
    assert np.array_equal(np.argsort(r0['end_volume']), np.argsort(v0))
    assert r0['largest_share'] < 0.2
    tiny = rc.solve(k1, rc.S_NARROW, v0, gam, 6.0, 'fine')
    assert np.allclose(tiny['end_volume'], r0['end_volume'], rtol=1e-3)


def test_equal_pockets_stay_equal():
    emb = toy()
    k1 = rc.sealed_keff(emb)
    r = rc.solve(k1, 1.0, np.full(6, VSTAR), rc.tension(emb, 'uniform'), 6.0, 'fine')
    assert np.ptp(r['end_volume']) / VSTAR < 1e-8


def test_rank_and_arm_c_rule():
    assert rc.rank_of(np.array([3.0, 9.0, 5.0]), 2) == 2

    def hist(dom):  # dom: set of s values that dominate
        return {f's={s:.3e}|T=36': dict(primary=dict(dominance_from=(1.0 if s in dom else None))) for s in rc.S_LADDER}
    all_dom = {i: hist({1.0, 1e-1, 1e-2, 1e-3, 1e-4}) for i in range(7)}
    assert rc.arm_c_conductance(all_dom) == 1e-2          # fallback
    mixed = {i: hist({1.0} if i < 5 else {1.0, 1e-1}) for i in range(7)}
    assert rc.arm_c_conductance(mixed) == 1e-1


def _fake_results(dominate_at_slit=False, unqualified=False):
    def row(win=0, dom=None, share=0.003, rank=5, ecc=0.7):
        return dict(qualified=not unqualified, primary=dict(
            winner=win, dominance_from=dom, largest_share=share, winner_rank_initial_volume=rank,
            winner_eccentricity=ecc, winner_position=[0.0, 0.0, 0.0], winner_local_pair=[0, 1]))
    ab = {}
    for t in rc.HISTORIES:
        arm_a = {}
        for s in rc.S_LADDER:
            for hz in rc.HORIZONS:
                big = s >= 1e-1 or (dominate_at_slit and s < 1e-5)
                arm_a[f's={s:.3e}|T={hz:g}'] = row(dom=5.0 if big else None, share=0.99 if big else 0.003)
        arm_b = {'sigma=0.01': [row(win=i % 16, dom=9.0) for i in range(rc.N_SEEDS)],
                 'sigma=1e-06': [row(win=i % 4, dom=9.0) for i in range(rc.N_SEEDS)]}
        ab[t] = dict(arm_a=arm_a, arm_b=arm_b, reference=dict(median_ecc_all=0.69))
    d = {}
    for t in rc.NG_BRANCHES:
        runs = {}
        for law, n, pos in (('ng', [0.1, 0.2], [0, 0, 0]), ('ng_reversed', [2.0, 3.0], [1.0, 0, 0])):
            for sign in (0, 1):
                r = row()
                r['primary']['winner_position'] = pos
                r['winner_N'] = n
                runs[f'{law}|sign={sign}'] = r
        d[t] = dict(median_N=1.0, runs=runs)
    return dict(ab=ab, d=d, d_r_env={t: 1.4 for t in rc.NG_BRANCHES})


def test_scoring_hits_misses_and_voids():
    sc = rc.score(_fake_results())
    f = {k: v['outcome'] for k, v in sc['forecasts'].items()}
    assert f == dict(F1=True, F2=True, F3=True, F4=True, F5=True, F6=True, F7=True, F8=True, F9=True, F10=True, F11=True)
    assert sc['brier'] == pytest.approx(np.mean([(p - 1) ** 2 for p in rc.FORECASTS.values()]))
    f2 = {k: v['outcome'] for k, v in rc.score(_fake_results(dominate_at_slit=True))['forecasts'].items()}
    assert f2['F1'] is False and f2['F2'] is False and f2['F3'] is True
    void = rc.score(_fake_results(unqualified=True))
    assert void['n_scored'] == 0 and void['brier'] is None
