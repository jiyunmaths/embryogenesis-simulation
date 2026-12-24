"""guided-division-v1: the guided rule rotates and splits as designed, conserves cell content, leaves the reference
untouched before it acts; the marker readout and pair rule; scorer on made-up tables (no outcome)."""
import numpy as np

from benchmarks import guided_division as m
from embryo import reference_model as rm


def test_rotate():
    native, apical = np.array([1., 0., 0.]), np.array([0., 1., 0.])
    half = m.rotate(native, apical, .5)
    assert np.isclose(np.degrees(np.arccos(half @ native)), 45.) and np.isclose(np.linalg.norm(half), 1.)
    assert np.allclose(m.rotate(native, -apical, 1.), -apical)                 # the smaller rotation keeps the sign
    assert np.allclose(m.rotate(np.array([0., -1., 0.]), apical, 1.), -apical)


def short(arm, end=7.):
    kw = dict(dt=.5, end=end, **m.CLOCKS['early'])
    kw['activate'] = 9.
    model = m.GuidedCavity(rm.params(1316, **kw), **m.ARMS[arm])
    return model, model.run(), kw


def test_guided_rule_acts_on_the_8_to_16_wave_and_leaves_the_prefix():
    model, out, kw = short('g_full')
    ref = rm.model(1316, **kw).run()
    first = min(e['birth'] for e in model.guided)
    for x, y in zip(ref['snapshots'], out['snapshots']):
        if x['t'] > first + 1e-9:
            break
        assert x['addresses'] == y['addresses'] and x['labels'] == y['labels'] and x['water'] == y['water']
        assert np.array_equal(np.array(x['state']), np.array(y['state']))
    assert len(model.guided) == 8 and all(len(e['mother']) == 3 for e in model.guided)
    assert all(e['tilt'] > 80. for e in model.guided)
    for e in model.guided:
        assert np.isclose(sum(e['shares']), 1.)
        assert np.allclose(e['born'], np.minimum(1., 2. * e['maternal'] * np.array(e['shares'])))
    assert len(model.exposure) == len(model.pol_trace) == len(out['snapshots'])


def test_readout_and_pair_rule():
    rows, pols, expo = [], [], []
    tree = [[''], ['0', '1'], ['00', '01', '10', '11'], [a + b for a in ('00', '01', '10', '11') for b in '01']]
    for t, addresses in zip((1., 2., 3., 4.), tree):
        rows.append(dict(t=t, addresses=addresses)); pols.append(np.ones(len(addresses))); expo.append(np.ones(len(addresses), bool))
    sixteen = [a + b for a in tree[3] for b in '01']
    for t in (6.5, 7.):
        rows.append(dict(t=t, addresses=sixteen))
        pols.append(np.array([0. if a == '0000' else 1. for a in sixteen])); expo.append(np.ones(16, bool))
    scores = m.readout(rows, pols, expo)
    assert scores[0]['yap'] == [1.] and scores[3]['cdx2'] == [0.] * 8                # before compaction: YAP 1, CDX2 0
    y = scores[4]['yap'][sixteen.index('0000')]
    assert np.isclose(y, np.exp(-2. / m.TAU_YAP))                                    # relaxed from 1 to 0 over t 4.5-6.5
    guided = [dict(mother='000', daughters=['0000', '0001'], birth=6.)]
    pairs, lowest = m.yap_pairs16(scores, guided)
    assert pairs == [dict(low='0000', high='0001', t=6.5)] and np.isclose(lowest, y * np.exp(-.5 / m.TAU_YAP))
    expo[4] = np.array([a != '0000' for a in sixteen])                                # buried at the first sample: not counted
    assert m.yap_pairs16(m.readout(rows, pols, expo), guided)[0] == []


def run(i32=10, iend=1, high=32, depth=.3, cos=-1., pairs=1, status=()):
    n = 64
    inner = dict(zip(m.MARKS, (i32, i32, 5, 2, iend)))
    cell = lambda t: dict(t=t, addresses=[str(i) for i in range(n)], labels=[1] * high + [-1] * (n - high),
                          inner=[True] * inner[t] + [False] * (n - inner[t]), polarity=[1.] * n)
    return dict(reached=m.END, planned_end=m.END, status=list(status), envelope_vol_error=0., surface_area_max=0., opened=[9.3],
                ledger=dict(influx=10., efflux=0., residual_abs=0.), rejected_steps=0, polarity_aligned=True, divisions=[], axes=[],
                seal_steps=0, guided=[dict(mother='000', tilt=45., shares=[.2, .8], birth_outside=[True, True])],
                yap_pairs16=[dict(low='0000', high='0001', t=6.5)] * pairs, yap_min16=.3,
                cells=[cell(t) for t in m.MARKS], history=[dict(t=t, inner=inner[t], cells=n, water_pl=600.) for t in m.MARKS],
                cavity=[dict(t=m.END, bodies=1, depth=depth, near_um=5., far_um=30., radius_um=50., inner_side_cos=cos, inner_cells=2,
                             outer_cells=60, roundness=.9)])


def table(**by_arm):
    return {m.key(j): run(**by_arm.get(j['arm'], {})) for j in m.jobs()}


def old():
    return dict(none={k: run(i32=3, iend=0) for k in m.SEEDS}, radial={k: run(i32=12, iend=0) for k in m.SEEDS})


def test_scorer_on_made_up_tables():
    s = m.score(table(g_full=dict(i32=11), g_half_seal=dict(iend=16)), old=old())
    assert all(s['outcomes'].values()) and s['scored'] == 12
    assert s['stats']['comparison']['radial']['inner_32'] == [12] * 5
    t = table(g_full=dict(i32=6, pairs=0, iend=5, high=40), g_half=dict(i32=5, pairs=0), g_half8=dict(i32=3), g_half_seal=dict(iend=10, depth=.05))
    t['g_half8', 'early', 1312]['status'] = ['event limit']
    assert not any(m.score(t, old=old())['outcomes'].values())


def test_design():
    assert len(m.jobs()) == 20 and set(m.FORECASTS) == {f'G{i}' for i in range(1, 13)}
    assert m.ARMS['g_half8']['rounds'] == (3,) and m.ARMS['g_half_seal']['seal'] and not m.ARMS['g_full']['seal']
