"""guided-sign-v1: the felt-polarity mapping; the model's move gets the raw polarity before the first guided birth and
the felt one after; the run equals guided-division-v1's rule until that birth and differs after it; k = 0 changes
nothing; the measures and the scorer on made-up tables (no outcome)."""
import numpy as np

from benchmarks import guided_division as gd
from benchmarks import guided_sign as m
from embryo import pocket_body as pb
from embryo import reference_model as rm


def settings(end=7.5):
    kw = dict(dt=.5, end=end, **m.CLOCKS['early'])
    kw['activate'] = 9.
    return kw


def test_felt_mapping():
    tension = lambda p, k: 1. + .15 * m.felt(p, k)
    assert np.isclose(tension(1., m.K), 1.15) and np.isclose(tension(0., m.K), 1.725)
    assert np.isclose(tension(0., m.K) / tension(1., m.K), 1.5)
    assert np.isclose(tension(0., m.K_STRONG), 2.5) and np.isclose(tension(1., m.K_STRONG), 1.15)
    assert np.allclose(m.felt(np.array([0., .3, 1.]), 0.), [0., .3, 1.])


def test_move_receives_raw_then_felt_polarity(monkeypatch):
    seen = []
    monkeypatch.setattr(pb.BodyCavity, 'move', lambda self, *a: seen.append(np.array(a[8], float)) or 'moved')
    model = m.SignedGuided(rm.params(1316, **settings()), **m.ARMS['gs_half'])
    pol = np.array([0., .21, 1.])
    move = lambda: model.move(np.zeros((3, 3)), None, dict(walls=np.ones(3)), None, None, None, None, None, pol, .5, None)
    assert move() == 'moved' and np.array_equal(seen[-1], pol) and model.switch_time is None and model.felt_steps == 0
    model.guided.append(dict(mother='000', birth=6.))
    move()
    assert np.allclose(seen[-1], m.felt(pol, m.K)) and model.switch_time == 6. and model.k == m.K and model.felt_steps == 1
    assert all(np.array_equal(p, pol) for p in model.pol_trace)                    # the readout keeps the true polarity
    strong = m.SignedGuided(rm.params(1316, **settings()), **m.ARMS['gs_half_strong'])
    strong.guided.append(dict(mother='000', birth=6.))
    strong.move(np.zeros((3, 3)), None, dict(walls=np.ones(3)), None, None, None, None, None, pol, .5, None)
    assert np.allclose(seen[-1], m.felt(pol, m.K_STRONG))


def geometry(s):
    return [s['seal'], s['env_axis'], s['cell_axis'], s['contact_conductance']]


def test_prefix_equals_guided_rule_then_the_sign_acts_and_k0_changes_nothing():
    plain = gd.GuidedCavity(rm.params(1316, **settings()), strength=1., rounds=(3, 4), seal=False)
    a = plain.run()['snapshots']
    signed = m.SignedGuided(rm.params(1316, **settings()), **m.ARMS['gs_full'])
    b = signed.run()['snapshots']
    first = min(e['birth'] for e in signed.guided)
    assert signed.switch_time == first and signed.k == m.K and signed.felt_steps > 0
    pre = [(x, y) for x, y in zip(a, b) if x['t'] <= first + 1e-9]
    post = [(x, y) for x, y in zip(a, b) if x['t'] > first + 1e-9]
    assert len(pre) > 5 and len(post) >= 2
    for x, y in pre:
        assert x['addresses'] == y['addresses'] and x['labels'] == y['labels'] and geometry(x) == geometry(y)
        assert np.array_equal(np.array(x['state']), np.array(y['state']))
    assert any(geometry(x) != geometry(y) for x, y in post)
    zero = m.SignedGuided(rm.params(1316, **settings()), strength=1., rounds=(3, 4), k=0.)
    c = zero.run()['snapshots']
    assert len(c) == len(a) and zero.felt_steps == 0 and zero.switch_time == first
    for x, y in zip(a, c):
        assert x['addresses'] == y['addresses'] and geometry(x) == geometry(y) and np.array_equal(np.array(x['state']), np.array(y['state']))


# ----------------------------------------------------------------------------- made-up records
def run(i16=0, i32=10, i44=10, i64=5, iend=1, high=32, status=(), low=None):
    n = 64
    inner = dict(zip(m.MARKS, (i32, i44, i64, 2, iend)))
    guided = [dict(mother=f'{b:03b}', daughters=[f'{b:03b}0', f'{b:03b}1'], born=[.2, 1.], tilt=45., shares=[.1, .9],
                   birth=6., birth_outside=[True, True]) for b in range(8)]

    def cell(t):
        addresses = [f'{b:05b}' for b in range(32)] + [f'x{i}' for i in range(n - 32)] if t != m.T32 else [f'{b:05b}' for b in range(32)]
        size = len(addresses)
        k = inner[t]
        flags = [False] * size
        order = [i for i, a in enumerate(addresses) if a[3:4] == '0'] + [i for i, a in enumerate(addresses) if a[3:4] != '0']
        for i in order[:k]:
            flags[i] = True
        return dict(t=t, addresses=addresses, labels=[1] * min(high, size) + [-1] * (size - min(high, size)), inner=flags,
                    polarity=[0. if f else 1. for f in flags])
    history = [dict(t=7.5, inner=i16, cells=16, water_pl=0.)] + [dict(t=t, inner=inner[t], cells=n, water_pl=600.) for t in m.MARKS]
    return dict(reached=m.END, planned_end=m.END, status=list(status), envelope_vol_error=0., surface_area_max=0., opened=[9.3],
                ledger=dict(influx=10., efflux=0., residual_abs=0.), rejected_steps=0, polarity_aligned=True, divisions=[], axes=[],
                seal_steps=0, guided=guided, yap_pairs16=[], yap_min16=.3, k=m.K, switch_time=6., felt_steps=100,
                cells=[cell(t) for t in m.MARKS], history=history,
                cavity=[dict(t=m.END, bodies=1, depth=.05, near_um=5., far_um=30., radius_um=50., inner_side_cos=-1., inner_cells=2,
                             outer_cells=60, roundness=.9)])


def table(**by_arm):
    return {m.key(j): run(**by_arm.get(j['arm'], {})) for j in m.jobs()}


def old(**by_arm):
    base = dict(g_half=dict(i32=4, i44=6, i64=3, iend=0), g_full=dict(i32=12, i16=1), g_half8=dict(i32=4))
    return {a: {k: run(**{**base[a], **by_arm.get(a, {})}) for k in m.SEEDS} for a in m.COMPARE}


def test_measures():
    r = run(i16=2, i32=6)
    assert m.inner16(r) == 2 and m.lineage32(r) == dict(low=6, high=0, other=0) and m.inner_polarity32(r) == 0.
    assert m.lineage32(run(i32=20)) == dict(low=16, high=4, other=0)
    assert m.inner_polarity32(run(i32=0)) is None


def test_scorer_on_made_up_tables():
    s = m.score(table(gs_full=dict(i16=2, i32=12), gs_half=dict(i32=9, i44=9, i64=4, iend=1)), old=old())
    assert all(s['outcomes'].values()) and s['scored'] == 11
    assert s['stats']['comparison']['g_full']['inner_32'] == [12] * 5 and s['stats']['gs_half-early']['lineage_32'][0]['low'] == 9
    t = table(gs_half=dict(i32=4, i44=7, i64=3, iend=3, high=40), gs_half8=dict(i32=4), gs_half_strong=dict(i32=7), gs_full=dict(i32=11, i16=1))
    t['gs_half8', 'early', 1312]['status'] = ['event limit']
    assert not any(m.score(t, old=old())['outcomes'].values())
    t = table()
    del t['gs_half', 'early', 1313]
    out = m.score(t, old=old())['outcomes']
    assert out['H1'] is False and all(out[k] is None for k in ('H2', 'H3', 'H4', 'H9', 'H10', 'H11')) and out['H5'] is not None


def test_design():
    assert len(m.jobs()) == 20 and set(m.FORECASTS) == {f'H{i}' for i in range(1, 12)}
    assert m.ARMS['gs_half8']['rounds'] == (3,) and m.ARMS['gs_half_strong']['k'] == 1.5 and np.isclose(m.ARMS['gs_half']['k'], .725)
    assert all((m.OLD / 'runs' / f'{a}-early-{k}.json').exists() for a in m.COMPARE for k in m.SEEDS)
