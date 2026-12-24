"""Unit tests for the contact-opening and pressure-limit runner.  Synthetic fixtures only:
no archived embryo is loaded and no registered outcome is computed here."""
import numpy as np
import pytest

from benchmarks import blastocyst_contact_opening_shell as co
from benchmarks import blastocyst_power_network as pn
from benchmarks import blastocyst_resolved_conductance_noise as rc
from benchmarks.blastocyst_hydraulics import VSTAR


def synthetic(n_p=12, n_v=9, seed=0):
    rng = np.random.default_rng(seed)
    b = np.zeros((n_p, n_v))
    for i in range(n_p):
        cols = rng.choice(n_v, size=3, replace=False)
        b[i, cols] = rng.dirichlet(np.ones(3))
    w = np.zeros((n_v, n_v))
    for v in range(n_v):                       # ring plus random chords: connected
        w[v, (v + 1) % n_v] = w[(v + 1) % n_v, v] = pn.G_PJ * rng.uniform(0.5, 1.5)
    for _ in range(n_v):
        i, j = rng.choice(n_v, size=2, replace=False)
        w[i, j] = w[j, i] = pn.G_PJ * rng.uniform(0.5, 1.5)
    l_pj = np.diag(w.sum(axis=1)) - w
    pos = rng.normal(size=(n_p, 3))
    emb = dict(B_pv=b, L_pj=l_pj, n_contacts=n_p, n_foam_vertices=n_v, areas_p=rng.uniform(0.05, 0.4, n_p),
               positions=pos, center0=np.zeros(3), r_env=float(np.linalg.norm(pos, axis=1).max()),
               exposed=rng.random(n_p) < 0.4, pairs=[(i, i + 1) for i in range(n_p)], ids=np.arange(n_p + 1))
    geo = dict(ecc=np.linalg.norm(pos, axis=1) / emb['r_env'], buried=~emb['exposed'])
    return emb, geo


def test_conditions_match_protocol_table():
    assert list(co.CONDITIONS) == [f'A{i}' for i in range(10)]
    c = co.CONDITIONS
    assert c['A0']['m'] == 0.0 and c['A1']['m'] == 2.11 and c['A5']['m'] == 0.70
    assert c['A4'] == co.cond(3.0, rc.S_WIDE, 64)
    assert c['A6']['slit'] == rc.S_NARROW and c['A7']['r_inf'] == 4
    assert c['A8']['two_way'] and not c['A1']['two_way']
    assert c['A9']['pj_scale'] == rc.S_WIDE and all(c[k]['pj_scale'] == 1.0 for k in c if k != 'A9')
    assert abs(rc.S_WIDE - 2.15e-6) < 1e-8 and abs(rc.S_NARROW - 5.0e-7) < 1e-12
    assert set(co.FORECASTS) == {f'G{i}' for i in range(1, 10)}


def test_opening_law_values_cap_and_derivative():
    c = co.cond(2.11, rc.S_WIDE, 16)
    v = VSTAR * np.array([1.0, 2.0, 16.0, 1e5])
    g, dg = co.port_conductance(v, c)
    assert np.isclose(g[0], rc.S_WIDE * pn.G_PORT)
    assert np.isclose(g[1] / g[0], 2.0 ** 2.11)
    assert g[3] == pn.G_PORT and dg[3] == 0.0
    h = 1e-6 * VSTAR
    fd = (co.port_conductance(v + h, c)[0] - co.port_conductance(v - h, c)[0]) / (2 * h)
    assert np.allclose(dg[:3], fd[:3], rtol=1e-6)
    g0, dg0 = co.port_conductance(v, co.CONDITIONS['A0'])
    assert np.all(g0 == rc.S_WIDE * pn.G_PORT) and np.all(dg0 == 0.0)


def test_port_flux_reduces_to_published_keff_and_conserves_water():
    emb, _ = synthetic()
    press = np.random.default_rng(1).uniform(0.5, 2.0, emb['n_contacts'])
    q, _, _ = co.port_flux(emb['B_pv'], emb['L_pj'], np.full(emb['n_contacts'], pn.G_PORT), press)
    k = rc.sealed_keff(emb)
    assert np.allclose(q, k @ (press - press[0]), rtol=1e-9, atol=1e-9)
    g = np.random.default_rng(2).uniform(1e-4, 10.0, emb['n_contacts'])
    q2, _, _ = co.port_flux(emb['B_pv'], emb['L_pj'], g, press)
    assert abs(q2.sum()) < 1e-10 * np.abs(q2).sum()


def test_closed_port_isolates_a_pocket():
    emb, _ = synthetic()
    g = np.full(emb['n_contacts'], 5.0)
    g[3] = 0.0
    q, _, _ = co.port_flux(emb['B_pv'], emb['L_pj'], g, np.linspace(0.5, 2.0, emb['n_contacts']))
    assert q[3] == 0.0


@pytest.mark.parametrize('label', ['A1', 'A4', 'A8', 'A9', 'A0'])
def test_jacobian_matches_finite_differences(label):
    emb, _ = synthetic()
    n_p = emb['n_contacts']
    c = dict(co.CONDITIONS[label], slit=1e-3)       # larger slit so every term is well above roundoff
    gam = np.full(n_p, 2.0)
    v = VSTAR * np.random.default_rng(3).uniform(0.6, 6.0, n_p)
    w0 = 0.5 * v.sum()                              # shell engaged
    rhs, jac = co.make_system(emb['B_pv'], emb['L_pj'], gam, c, w0)
    y = np.r_[v, 0.0]
    j = jac(0.0, y)
    fd = np.zeros_like(j)
    for k in range(n_p + 1):
        h = 1e-6 * max(abs(y[k]), 1.0)
        e = np.zeros(n_p + 1)
        e[k] = h
        fd[:, k] = (rhs(0.0, y + e) - rhs(0.0, y - e)) / (2 * h)
    assert np.allclose(j, fd, rtol=2e-5, atol=1e-7 * np.abs(fd).max())


def test_pump_reduction_stall_and_two_way():
    n = 5
    gam = np.full(n, 2.0)
    v = VSTAR * np.array([0.5, 1.0, 2.0, 4.0, 8.0])
    laws = pn.pv_laws(v, gam)
    q_off, _, shell_off = co.pump_terms(v, *laws, co.REDUCTION, v.sum())
    assert np.allclose(q_off, pn.J_PUMP * laws[2]) and not shell_off.any()
    c1 = co.cond(2.11, rc.S_WIDE, 4)
    q_start, _, _ = co.pump_terms(v, *laws, c1, v.sum())
    assert np.all(q_start > 0) and np.all(q_start < q_off)          # pocket pressure alone slows the pump
    w0 = v.sum() / 4.0                                                # W = R_inf * W0: shell at stall pressure
    q_one, _, _ = co.pump_terms(v, *laws, c1, w0)
    q_two, _, _ = co.pump_terms(v, *laws, dict(c1, two_way=True), w0)
    assert np.all(q_one == 0.0) and np.all(q_two < 0.0)


def test_shell_bounds_water_and_budget_closes():
    emb, _ = synthetic()
    n_p = emb['n_contacts']
    c = co.cond(3.0, 1e-3, 4)
    v0 = rc.area_seed_volumes(emb, +1)
    traj = co.solve(emb['B_pv'], emb['L_pj'], np.full(n_p, 2.0), c, v0, 'fine', horizon=400.0)
    ratio = traj['totals'] / traj['totals'][0]
    assert ratio.max() <= 4.0 + 1e-6 and ratio[-1] > 3.0
    assert traj['water_budget_error'] < 1e-7
    assert np.all(np.diff(traj['totals']) > -1e-9 * traj['totals'][0])   # one-way pump never removes water


def test_reduction_matches_previous_runner():
    emb, _ = synthetic()
    n_p = emb['n_contacts']
    gam = np.full(n_p, 2.0)
    v0 = rc.area_seed_volumes(emb, +1)
    old = rc.solve(rc.sealed_keff(emb), 1.0, v0, gam, 12.0, 'fine')
    new = co.solve(emb['B_pv'], emb['L_pj'], gam, co.REDUCTION, v0, 'fine', horizon=12.0)
    v_end = new['vols'][-1]
    assert int(np.argmax(v_end)) == old['winner']
    assert abs(v_end.max() / v_end.sum() - old['largest_share']) < 1e-5
    assert np.allclose(v_end, old['end_volume'], rtol=1e-4, atol=1e-6 * VSTAR)


def test_measure_and_gates_on_synthetic_network():
    emb, geo = synthetic()
    n_p = emb['n_contacts']
    c = co.cond(3.0, 1e-3, 4)
    v0 = rc.area_seed_volumes(emb, +1)
    co_read = co.READ_TIMES
    try:
        co.READ_TIMES = (36.0, 100.0)
        orig = co.HORIZON
        co.HORIZON = 100.0
        solve = co.solve
        co.solve = lambda *a, **k: solve(*a, **{**k, 'horizon': 100.0})
        row = co.paired(emb, geo, np.full(n_p, 2.0), c, v0, lsoda=True)
    finally:
        co.READ_TIMES, co.HORIZON, co.solve = co_read, orig, solve
    assert set(row['primary']['reads']) == {'T=36', 'T=100'}
    assert set(row['gates']) == {'budget', 'share', 'winner', 'lsoda'}
    assert row['gates']['budget']
    f = row['primary']['reads']['T=100']
    assert 0 < f['largest_share'] <= 1 and 1 <= f['winner_rank_initial_volume'] <= n_p
    assert f['total_water_ratio'] <= 4.0 + 1e-6


def _row(dominant, share=0.5, winner=0, open_pockets=30, ecc=0.5, qualified=True):
    read = dict(winner=winner, largest_share=share, dominant=dominant, open_pockets=open_pockets,
                winner_eccentricity=ecc, winner_rank_initial_volume=1, winner_buried=True)
    return dict(primary=dict(reads={'T=720': read}), qualified=qualified)


def _arm_a(dominant_by_label, share=0.003, qualified=True):
    return {t: dict(median_ecc_all=0.69, rows={k: _row(i < dominant_by_label.get(k, 0), share if k == 'A0' else 0.5,
                                                         qualified=qualified)
                                                for k in co.CONDITIONS})
            for i, t in enumerate(co.HISTORIES)}


def _arm_b(n_dom, distinct=12, ecc=0.55, qualified=True):
    return {(t, label): [_row(s < n_dom, winner=s % distinct, ecc=ecc, qualified=qualified) for s in range(co.N_SEEDS)]
            for t in co.HISTORIES for label in co.ENSEMBLE_CONDITIONS}


def test_score_hits_misses_and_brier():
    sc = co.score(_arm_a({'A4': 5}), _arm_b(n_dom=12))
    out = {k: v['outcome'] for k, v in sc['forecasts'].items()}
    assert out == dict(G1=True, G2=True, G3=True, G4=True, G5=True, G6=True, G7=True, G8=True, G9=True)
    assert np.isclose(sc['brier'], np.mean([(p - 1.0) ** 2 for p in co.FORECASTS.values()]))
    sc = co.score(_arm_a({'A1': 2, 'A3': 2, 'A4': 3, 'A8': 7, 'A9': 1, 'A0': 0}), _arm_b(n_dom=12, distinct=4, ecc=0.68))
    out = {k: v['outcome'] for k, v in sc['forecasts'].items()}
    assert out == dict(G1=True, G2=False, G3=False, G4=False, G5=True, G6=False, G7=False, G8=False, G9=False)


def test_score_void_rules():
    sc = co.score(_arm_a({'A4': 5}), _arm_b(n_dom=4))                 # too few seeds dominate
    assert sc['forecasts']['G8']['outcome'] is None and sc['forecasts']['G9']['outcome'] is None
    assert sc['n_scored'] == 7
    sc = co.score(_arm_a({'A4': 5}, qualified=False), _arm_b(n_dom=12, qualified=False))
    assert sc['n_scored'] == 0 and sc['brier'] is None
    assert co.score(_arm_a({}, share=0.05), _arm_b(n_dom=12))['forecasts']['G1']['outcome'] is False


def test_noise_seeds_are_deterministic_and_new():
    a = co.noise_volumes(50, 2, 5)
    assert np.array_equal(a, co.noise_volumes(50, 2, 5))
    assert not np.array_equal(a, co.noise_volumes(50, 2, 6))
    assert not np.allclose(a, rc.noise_volumes(50, 1e-2, 2, 5))       # not the previous study's draws
    assert np.isclose(a.sum(), 50 * VSTAR)
