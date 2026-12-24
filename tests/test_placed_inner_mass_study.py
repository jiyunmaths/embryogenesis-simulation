"""placed-inner-mass-v1: the arms; the placement step on a made-up geometry (moves, the veto, the pass-through after
release, the energies at the three tensions); in short CPU runs, a placement that never starts reproduces the lock
arm exactly, and one that starts shows the pump cut, the change of k, the placed set and the release; the readings
and the scorer on made-up tables (no outcome)."""
import numpy as np
import pytest

from benchmarks import placed_inner_mass as m
from benchmarks import engulfment_threshold as et
from benchmarks import trophectoderm_layer as tl
from benchmarks import blastocyst_dividing_zygote_cavitation as ref
from embryo import reference_model as rm


def kw(end):
    return dict(dt=.5, end=end, **{**m.SETTINGS, 'activate': 7.})


def test_arms():
    assert len(m.jobs()) == 20 and list(m.ARMS) == ['held', 'r_k07', 'r_k15', 'r_k30']
    assert m.ARMS['held'] == dict(k=m.K0, release=False) and m.ARMS['r_k30'] == dict(k=3., release=True)
    assert m.T_PLACE == 25.75 and m.T_RELEASE == 26.75 and m.on_step(25.75, .5) == 26. and m.on_step(26.75, .5) == 27.
    assert m.ENERGY_KS == (m.K0, 1.5, 3.) and set(m.FORECASTS) == {f'P{i}' for i in range(1, 14)}
    with pytest.raises(ValueError):
        m.PlacedCavity(rm.params(1316, **kw(9.)), place_at=5., release_at=5.)
    a = m.PlacedCavity(rm.params(1316, **kw(9.)), k_after=3., release=False)
    assert a.k == m.K0 and a.lock and a.k_after == 3. and not a.release and a.factor() == 1.
    a.pump_off = True
    assert a.factor() == 0.
    assert a.holding(25.75) and a.holding(30.) and not a.holding(25.625)
    b = m.PlacedCavity(rm.params(1316, **kw(9.)))
    assert b.holding(25.75) and b.holding(26.625) and not b.holding(26.75)


def fake(monkeypatch, cover_after=2, expose_body=False):
    """Three cells and one cavity.  A cell's outside face is 1 until its site has been moved `cover_after` times."""
    def constrain(sites, shares, origin, normals, offsets, weights, tol=1e-9):
        r = np.linalg.norm(np.asarray(sites)[:3], axis=1)
        walls = np.r_[np.where(r < .97**cover_after + 1e-12, 0., 1.), 1. if expose_body and r.min() < .96 else 0.]
        return dict(walls=walls, areas=np.zeros((4, 4)), weights=weights)
    monkeypatch.setattr(ref, 'constrain_compartments', constrain)
    monkeypatch.setattr(ref, 'adjoint_site_gradient', lambda sites, geom, normals, T, W: np.zeros_like(sites))
    model = m.PlacedCavity(rm.params(1316, **kw(9.)), k_after=1.5)
    model.addr, model.placed = ['a', 'b', 'c'], frozenset({'a', 'b'})
    model.pol_trace = [np.array([0., 0., 1.])]
    sites = np.r_[np.eye(3), np.zeros((1, 3))]
    geom = dict(walls=np.array([1., 1., 1., 0.]), areas=np.zeros((4, 4)), weights=np.zeros(4))
    wall = np.r_[ref.WALL_CELL * np.array([2.5, 2.5, 1.15]), 2.6]
    return model, sites, geom, wall


def test_placement_step(monkeypatch):
    model, sites, geom, wall = fake(monkeypatch)
    called = []
    new, g, rejected = model.relax(lambda *a: called.append(1), 25.75, 25.875, sites, geom, None, None, None, np.zeros((4, 4)), wall, 3, .1)
    row = model.place_log[-1]
    assert not called and rejected == 0 and row['holding'] and row['nudges'] == 2 and row['fails'] == row['blocked'] == 0
    assert row['placed'] == 2 and row['covered_before'] == 0 and row['covered_after'] == 2 and row['t'] == 25.875
    assert np.allclose(np.linalg.norm(new[:3], axis=1), [.97**2, .97**2, 1.]) and g['walls'].tolist() == [0., 0., 1., 0.]
    # the energies: outside faces only here; apolar cells cost 1 + k, the polar one 1.15
    assert abs(row['energy'] - (2.5 + 2.5 + 1.15) * ref.WALL_CELL) < 1e-12
    for k in m.ENERGY_KS:
        assert abs(row['energy_at'][str(k)] - (2 * (1. + k) + 1.15) * ref.WALL_CELL) < 1e-12
    # after the release the model's own step is used and nothing is moved
    out = model.relax(lambda *a: 'model step', 26.75, 26.875, sites, g, None, None, None, np.zeros((4, 4)), wall, 3, .1)
    row = model.place_log[-1]
    assert out == 'model step' and not row['holding'] and row['nudges'] == 0 and 'covered_after' not in row
    assert abs(row['energy_at'][str(m.K0)] - 1.15 * ref.WALL_CELL) < 1e-12 and model.nudges == 2


def test_placement_blocked_and_veto(monkeypatch):
    model, sites, geom, wall = fake(monkeypatch, cover_after=2, expose_body=True)
    new, g, _ = model.relax(None, 25.75, 25.875, sites, geom, None, None, None, np.zeros((4, 4)), wall, 3, .1)
    row = model.place_log[-1]
    assert row['nudges'] == 1 and row['blocked'] == 1 and row['covered_after'] == 0, 'a move that puts the cavity on the surface is undone'
    assert np.allclose(np.linalg.norm(new[:3], axis=1), [.97, .97, 1.]) and model.nudge_blocked == 1
    # the veto: a descent step that would re-expose a covered placed cell is refused
    model, sites, geom, wall = fake(monkeypatch, cover_after=1)
    monkeypatch.setattr(ref, 'adjoint_site_gradient', lambda sites, geom, normals, T, W: -np.r_[np.eye(3), np.zeros((1, 3))])
    new, g, _ = model.relax(None, 25.75, 25.875, sites, geom, None, None, None, np.zeros((4, 4)), wall, 3, .1)
    row = model.place_log[-1]
    assert row['covered_after'] == 2 and row['vetoes'] >= 1 and model.vetoes == row['vetoes']
    with pytest.raises(ValueError):
        model.addr = ['a']
        model.relax(None, 25.75, 25.875, sites, geom, None, None, None, np.zeros((4, 4)), wall, 3, .1)


def test_short_runs():
    ch = m.CH
    make = lambda cls, **more: cls(rm.params(1316, **kw(11.)), beta=ch['beta'], inherit=ch['inherit'], **more)
    lock = make(et.EngulfCavity, k=m.K0, lock=True)
    control = lock.run()
    never = make(m.PlacedCavity, k_after=3., place_at=50., release_at=51.)
    out = never.run()
    for x, y in zip(control['snapshots'], out['snapshots']):
        assert x['addresses'] == y['addresses'] and x['labels'] == y['labels'] and x['inner'] == y['inner'] and x['water'] == y['water']
    assert never.place_log == [] and never.placed is None and never.k == m.K0 and not never.pump_off
    # a placement inside the run: needs a cavity body and ICM-class cells at the placement step
    body_from = next(s['t'] for s in lock.shell if s['body'])
    tp = max(9.5, body_from)
    assert tp <= 10., 'the short run has no cavity body in time for the placement'
    model = make(m.PlacedCavity, k_after=1.5, place_at=tp, release_at=tp + .5)
    result = model.run()
    r = m.summarize(dict(arm='r_k15', clock=m.CLOCK, seed=1316), result, model, None, 'cpu', marks=(7., 9., 11.))
    assert r['k'] == 1.5 and r['k_after'] == 1.5 and r['lock'] and r['release'] and r['place_at'] == tp and r['release_at'] == tp + .5
    log = r['place_log']
    assert [x['t'] for x in log] == [tp + .5 * (i + 1) for i in range(len(log))] and log[-1]['t'] == 11.
    assert [x['holding'] for x in log] == [True] + [False] * (len(log) - 1)
    assert all(x['nudges'] == x['vetoes'] == 0 for x in log[1:]) and r['nudges'] == log[0]['nudges']
    s = next(x for x in r['layer_steps'] if abs(x['t'] - tp) < 1e-9)
    assert r['placed'] == sorted(a for a, c in zip(s['addresses'], s['cls']) if c == 'I') and log[0]['placed'] == len(r['placed']) > 0
    assert abs(log[0]['energy_at']['1.5'] / log[0]['energy'] - 1.) < 1e-9, 'the outside tensions are the model\'s'
    assert log[0]['energy_at']['3.0'] > log[0]['energy_at']['1.5'] > log[0]['energy_at'][str(m.K0)]
    water = [h['water_pl'] for h in r['history'] if h['t'] >= tp + .5 - 1e-9]
    before = next(h['water_pl'] for h in r['history'] if abs(h['t'] - tp) < 1e-9)
    assert before > 0. and max(water) - min(water) <= m.WATER * water[0], 'the cavity volume is fixed after the pump cut'
    grow = [h['water_pl'] for h in m.et.ecd.irv.summarize(dict(arm='x', clock=m.CLOCK, seed=1316), control, lock, None, 'cpu', marks=(11.,))['history']]
    assert grow[-1] > water[-1] * 1.05, 'without the cut the cavity keeps filling'
    for x, y in zip(control['snapshots'], result['snapshots']):                     # the same run up to the placement
        if x['t'] <= tp + 1e-9:
            assert x['addresses'] == y['addresses'] and x['inner'] == y['inner'] and x['water'] == y['water']
    assert max(x['gain'] for x in r['lock_log']) <= 1e-12
    assert m.covered(r, tp) is not None and m.covered(r, 3.) is None


# ----------------------------------------------------------------------------- the scorer on made-up tables
def made_run(arm, seed, *, placed=40, at_release=38, at_end=30, de=(.01, -.01, -.05), surface=0., labels=None, status=()):
    n = 128
    adr = [format(i, '07b') for i in range(n)]
    lab = list(labels or [x for x in [1] * 32 + [-1] * 32 for _ in range(2)])
    flags = lambda k: '1' * k + '0' * (n - k)
    steps = [(25.75, 0), (26.75, at_release), (26.875, at_release), (34.5, at_end)]
    e = lambda scale: {str(k): 100. * (1. + scale * d) for k, d in zip(m.ENERGY_KS, de)}
    return dict(job=dict(arm=arm, clock=m.CLOCK, seed=seed), reached=m.END, planned_end=m.END, status=list(status), surface_area_max=surface,
                rejected_steps=3, ledger=dict(influx=1., efflux=0., residual_abs=0.), envelope_vol_error=0., layer_aligned=True, water_steps=4,
                hold=None, held_from=None, step=.125, place_at=25.75, release_at=26.75, placed=adr[:placed], nudges=9, nudge_fails=0,
                nudge_blocked=0, vetoes=1,
                shell=[dict(t=t, body=True, pressure_pa=100., icm_side_cos=-.9, icm_exposed=1, thickness_low_um=4., thickness_median_um=5.) for t, k in steps],
                history=[dict(t=t, inner=k, water_pl=451., cells=n) for t, k in steps],
                layer_steps=[dict(t=t, addresses=adr, inner=flags(k), cls='I' * placed + 'T' * (n - placed)) for t, k in steps],
                cells=[dict(t=t, addresses=adr, labels=lab, inner=[i < 3 for i in range(n)]) for t in m.MARKS],
                place_log=[dict(t=25.875, energy_at=e(0.)), dict(t=26.875, energy_at=e(1.))])


def table(change=None):
    return {(a, m.CLOCK, k): made_run(a, k, **(change or (lambda a, k: {}))(a, k)) for a in m.ARMS for k in m.SEEDS}


def test_readings():
    r = made_run('r_k30', 1311)
    got = m.readings(r)
    assert got['placed'] == 40 and got['covered_place'] == 0 and got['covered_release'] == 38 and got['covered_end'] == 30
    assert abs(got['kept'] - 30 / 38) < 1e-12 and got['water_end'] == 451. and got['thickness_release'] == 5. and got['side_cos_end'] == -.9
    assert abs(got['energy_change'][str(m.K0)] - .01) < 1e-12 and abs(got['energy_change']['3.0'] + .05) < 1e-12
    assert m.readings(made_run('r_k30', 1311, at_release=5))['kept'] is None, 'too few cells covered at the release to give a share'
    r['place_log'] = r['place_log'][:1]
    assert m.energy_change(r, 3.) is None
    other = made_run('held', 1311)
    assert m.label_changes(r, other) == 0
    other['cells'][-1]['labels'] = [-x for x in other['cells'][-1]['labels']]
    assert m.label_changes(r, other) == 128


def test_scorer():
    def change(a, k):
        if a == 'held':
            return dict(at_release=38, at_end=37)
        return dict(r_k07=dict(at_end=5), r_k15=dict(at_end=10), r_k30=dict(at_end=30))[a]
    got = m.score(table(change))
    assert got['outcomes'] == dict(P1=True, P2=True, P3=True, P4=True, P5=False, P6=True, P7=True, P8=True, P9=True, P10=True, P11=True, P12=True,
                                   P13=True) and got['scored'] == 13
    assert got['stats']['r_k30_label_changes'] == [0] * 5 and [s['covered_end'] for s in got['stats']['r_k07']] == [5] * 5

    def failed(a, k):                                                    # the placement covers few cells; energies the other way
        return dict(at_release=4, at_end=2, de=(-.01, .01, .05), surface=.1 if (a, k) == ('held', 1312) else 0.)
    t = table(failed)
    got = m.score(t)['outcomes']
    assert got == dict(P1=True, P2=False, P3=False, P4=False, P5=False, P6=False, P7=False, P8=False, P9=False, P10=False, P11=False, P12=True,
                       P13=False)
    t['r_k15', m.CLOCK, 1311]['status'] = ['warning']
    del t['r_k30', m.CLOCK, 1313]
    got = m.score(t)['outcomes']
    assert got['P1'] is False and got['P4'] is False and all(got[x] is None for x in ('P6', 'P7', 'P11', 'P12', 'P13')) and got['P8'] is False
