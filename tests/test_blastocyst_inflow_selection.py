"""Unit tests for the inflow-selection runner.

Model tests use a small synthetic network, never a saved embryo, so they reveal no registered
outcome.  Scoring tests use synthetic rows."""
import numpy as np
import pytest

from benchmarks import blastocyst_inflow_selection as ins
from benchmarks import blastocyst_contact_opening_shell as cs
from benchmarks import blastocyst_power_network as pn
from benchmarks.blastocyst_hydraulics import VSTAR


def _network(n_p=6, n_v=4, seed=0):
    rng = np.random.default_rng(seed)
    b = np.zeros((n_p, n_v))
    for i in range(n_p):
        j, k = rng.choice(n_v, 2, replace=False)
        b[i, j] = b[i, k] = 0.5
    w = rng.uniform(1.0, 3.0, (n_v, n_v))
    w = np.triu(w, 1) + np.triu(w, 1).T
    lap = np.diag(w.sum(axis=1)) - w
    v0 = VSTAR * (1.0 + 0.05 * rng.standard_normal(n_p))
    return b, lap, np.full(n_p, 2.0), v0


def test_cell_strengths_by_rule():
    inner = np.zeros(64, bool)
    inner[:13] = True
    assert np.all(ins.cell_strengths('I0', inner, 0, 0) == 1.0) and np.all(ins.cell_strengths('I1', inner, 0, 0) == 1.0)
    s3, s4 = ins.cell_strengths('I3', inner, 0, 0), ins.cell_strengths('I4', inner, 0, 0)
    assert np.all(s3[inner] == ins.WEAK) and np.all(s3[~inner] == 1.0)
    assert np.all(s4[inner] == 1.0) and np.all(s4[~inner] == ins.WEAK)
    a, b, c = (ins.cell_strengths('I2', inner, h, d) for h, d in ((0, 0), (0, 0), (0, 1)))
    assert np.array_equal(a, b) and not np.array_equal(a, c) and np.all(a > 0)
    assert not np.array_equal(a, ins.cell_strengths('I2', inner, 1, 0))
    big = ins.cell_strengths('I2', np.zeros(200000, bool), 3, 5)
    assert big.mean() == pytest.approx(1.0, abs=0.01) and big.std() / big.mean() == pytest.approx(ins.CV, abs=0.01)
    with pytest.raises(ValueError):
        ins.cell_strengths('I9', inner, 0, 0)


def test_pocket_strength_is_the_mean_of_its_two_cells():
    s = np.array([1.0, 0.25, 2.0])
    assert np.allclose(ins.pocket_strengths(s, [(0, 1), (1, 2), (0, 2)]), [0.625, 1.125, 1.5])


def test_pump_without_stall_is_the_scaled_published_pump():
    _, _, gam, v0 = _network()
    press, dpress, pump_f, dpump = pn.pv_laws(v0, gam)
    a = np.linspace(0.5, 1.5, len(v0))
    q, diag, shell = ins.pump(v0, press, dpress, pump_f, dpump, a, 13.0, False, v0.sum())
    assert np.allclose(q, 13.0 * pn.J_PUMP * a * pump_f) and np.all(shell == 0.0)
    assert np.allclose(diag, 13.0 * pn.J_PUMP * a * dpump)


def test_pump_with_stall_matches_the_earlier_runner_at_unit_strength():
    _, _, gam, v0 = _network()
    v = 1.7 * v0
    press, dpress, pump_f, dpump = pn.pv_laws(v, gam)
    c = cs.cond(0.0, 1.0, ins.R_INF)
    ref = cs.pump_terms(v, press, dpress, pump_f, dpump, c, v0.sum())
    new = ins.pump(v, press, dpress, pump_f, dpump, np.ones(len(v)), 1.0, True, v0.sum())
    for x, y in zip(ref, new):
        assert np.allclose(x, y)


def test_stall_stops_inflow_at_the_water_limit():
    _, _, gam, v0 = _network()
    v = (ins.R_INF + 0.5) * v0
    press, dpress, pump_f, dpump = pn.pv_laws(v, gam)
    q, _, _ = ins.pump(v, press, dpress, pump_f, dpump, np.ones(len(v)), 13.0, True, v0.sum())
    assert np.all(q == 0.0)


def test_scaling_ports_and_backbone_scales_the_exchange():
    b, lap, gam, v0 = _network()
    press = pn.pv_laws(v0, gam)[0]
    g = np.full(len(v0), pn.G_PORT)
    q1 = cs.port_flux(b, lap, g, press)[0]
    q2 = cs.port_flux(b, 0.003 * lap, 0.003 * g, press)[0]
    assert np.allclose(q2, 0.003 * q1, rtol=1e-10, atol=1e-14) and abs(q1.sum()) < 1e-9 * np.abs(q1).sum()


@pytest.mark.parametrize('stall,mult', [(False, 1.0), (True, 0.9), (True, 1.2), (True, 3.0)])
def test_jacobian_matches_finite_differences(stall, mult):
    b, lap, gam, v0 = _network()
    a = np.linspace(0.6, 1.4, len(v0))
    rhs, jac = ins.make_system(b, lap, gam, a, 0.03, 13.0, stall, v0.sum())
    y = np.r_[mult * v0, np.zeros(len(v0))]
    j = jac(0.0, y)
    num = np.empty_like(j)
    for k in range(len(y)):
        h = 1e-6 * max(abs(y[k]), VSTAR)
        e = np.zeros(len(y))
        e[k] = h
        num[:, k] = (rhs(0.0, y + e) - rhs(0.0, y - e)) / (2 * h)
    assert np.allclose(j, num, rtol=1e-5, atol=1e-7 * np.abs(num).max())


def test_solve_conserves_water_and_tracks_inflow_per_pocket():
    b, lap, gam, v0 = _network()
    a = np.linspace(0.6, 1.4, len(v0))
    traj = ins.solve(b, lap, gam, a, 0.03, 13.0, True, v0, 'fine', horizon=4.0)
    assert traj['water_budget_error'] < 1e-8
    assert traj['pumped'].shape == traj['vols'].shape and np.all(np.diff(traj['pumped'], axis=0) >= -1e-12)
    closed = ins.solve(b, lap, gam, a, 1e-14, 13.0, True, v0, 'fine', horizon=4.0)      # negligible exchange
    assert np.allclose(closed['vols'][-1] - v0, closed['pumped'][-1], rtol=1e-6, atol=1e-9)


def test_transfer_fraction_is_zero_without_exchange_and_undefined_without_growth():
    b, lap, gam, v0 = _network()
    a = np.ones(len(v0))
    geo = dict(ecc=np.linspace(0, 1, len(v0)), buried=np.zeros(len(v0), bool))
    closed = ins.solve(b, lap, gam, a, 1e-14, 13.0, True, v0, 'fine', horizon=4.0)
    m = ins.measure(closed, geo, v0, a)
    assert set(m['reads']) == set()                                 # horizon shorter than both read times
    r = ins.read_at(closed, 4.0, geo, v0, a, None)
    assert r['transfer_fraction'] == pytest.approx(0.0, abs=1e-5) and r['coexisting'] >= 1 and not r['dominant']
    still = dict(times=np.array([0.0, 4.0]), vols=np.vstack([v0, v0]), totals=np.full(2, v0.sum()),
                 pumped=np.zeros((2, len(v0))))
    assert ins.read_at(still, 4.0, geo, v0, a, None)['transfer_fraction'] is None


def test_spearman():
    x = np.array([1.0, 2.0, 3.0, 4.0])
    assert ins.spearman(x, x ** 3) == pytest.approx(1.0) and ins.spearman(x, -x) == pytest.approx(-1.0)
    assert ins.spearman(x, np.ones(4)) is None


def test_conditions_cover_the_protocol():
    c = ins.conditions()
    assert len(c) == 40 and len({ins.key(*x) for x in c}) == 40
    assert ins.PRIMARY_S in ins.CONDUCTANCES and ins.PUMPS == (1.0, 13.0) and ins.HORIZON == 90.0
    assert len(ins.HISTORIES) == 7 and set(ins.FORECASTS) == {f'K{i}' for i in range(1, 10)}


def _row(qualified=True, share=0.003, dominant=False, transfer=0.0, coexist=300, rank_strength=1,
         started_largest=False, ecc=0.5):
    read = dict(leader=0, largest_share=share, second_share=share / 2, dominant=dominant,
                transfer_fraction=transfer, coexisting=coexist, leader_rank_strength=rank_strength,
                leader_started_largest=started_largest, leader_eccentricity=ecc)
    return dict(qualified=qualified, primary=dict(reads={'T=36': dict(read), 'T=90': dict(read)}))


def _arms(row_of=lambda rule, s, scale, tag: _row(), ens_row=lambda: _row()):
    a = {t: dict(median_ecc_all=0.7, rows={ins.key(*c): row_of(*c, t) for c in ins.conditions()}) for t in ins.HISTORIES}
    b = [dict(tag=t, pump=scale, rows=[ens_row() for _ in range(ins.N_DRAWS)]) for scale in ins.PUMPS for t in ins.HISTORIES]
    return a, b


def test_score_all_hits():
    def row(rule, s, scale, tag):
        return _row(ecc=0.9 if rule == 'I3' else 0.3)
    sc = ins.score(*_arms(row))
    assert {k: v['outcome'] for k, v in sc['forecasts'].items()} == {f'K{i}': True for i in range(1, 10)}
    assert sc['n_scored'] == 9 and sc['n_runs'] == 280 + 224 and sc['n_qualified'] == sc['n_runs']
    assert sc['brier'] == pytest.approx(np.mean([(p - 1) ** 2 for p in ins.FORECASTS.values()]))


def test_score_misses():
    def row(rule, s, scale, tag):
        return _row(share=0.9, dominant=True, transfer=0.6, coexist=1, ecc=0.3 if rule == 'I3' else 0.9)
    sc = ins.score(*_arms(row, lambda: _row(rank_strength=50, started_largest=True)))
    assert {k: v['outcome'] for k, v in sc['forecasts'].items()} == {f'K{i}': False for i in range(1, 10)}
    assert max(sc['dominant_by_condition'].values()) == 7


def test_score_voids_when_too_many_runs_are_unqualified():
    def row(rule, s, scale, tag):
        bad = rule == 'I1' and s == ins.PRIMARY_S and scale == 1.0 and tag == ins.HISTORIES[0]
        return _row(qualified=not bad)
    out = ins.score(*_arms(row))['forecasts']
    assert out['K2']['outcome'] is None and out['K2']['n_qualified'] == 6      # 1 of 7 exceeds 5%
    assert out['K4']['outcome'] is True and out['K3']['outcome'] is True       # 1 of 280 does not
    def row9(rule, s, scale, tag):
        return _row(qualified=not (rule == 'I4' and s == ins.PRIMARY_S and scale == 13.0 and tag == ins.HISTORIES[2]))
    assert ins.score(*_arms(row9))['forecasts']['K9']['outcome'] is None
    sc = ins.score(*_arms(ens_row=lambda: _row(qualified=False)))
    assert sc['forecasts']['K7']['outcome'] is None and sc['forecasts']['K8']['outcome'] is None
