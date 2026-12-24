"""trophectoderm-layer-v2: the matched FGF4 rule keeps the total and is uniform; the icm rule is R(u); stored
capacities untouched; the layer is passive without a rule (both chassis, exact); the lineage position rule (a cell
that divides right after moving, already-matched cells, timed conversions, flickers, the end of the run); the scorer
on made-up tables (no outcome)."""
import numpy as np
import pytest

from benchmarks import oriented_division as od
from benchmarks import trophectoderm_layer as tl
from benchmarks import trophectoderm_layer_v2 as m
from embryo import pocket_body as pb
from embryo import reference_model as rm


def model(mode):
    out = m.LayerCavityV2(rm.params(1316, dt=.5, end=10.), fgf=mode)
    out.layer = {'0': (1., .8, 0.), '1': (0., 0., .8), '2': (.5, .3, .1)}
    out.grn_addresses = ['0', '1', '2']
    return out


def test_fgf_rules(monkeypatch):
    seen = []
    monkeypatch.setattr(pb.BodyCavity, 'grn_step', lambda self, vols, rates, g, cap, amounts, *a: seen.append(np.array(rates, float)) or 'stepped')
    rates, vols = np.array([[2., 1.], [4., 1.], [1., 1.]]), np.array([1., 2., 1.])
    amounts = np.array([[1., 0., 0.], [2., 0., 0.], [.5, 0., 0.]])                    # NANOG concentrations 1, 1, 0.5
    flux = np.array([2., 4., .5])
    r = tl.rep(np.array([.8, 0., .3]))
    matched = model('matched')
    assert matched.grn_step(vols, rates, None, None, amounts, None, 5., .5, None) == 'stepped'
    f = (flux @ r) / flux.sum()
    assert np.allclose(seen[-1][:, 0], rates[:, 0] * f) and np.allclose(seen[-1][:, 1], 1.)
    assert np.isclose(seen[-1][:, 0] @ np.array([1., 1., .5]), flux @ r)             # total secretion kept
    assert matched.matched_factors == [pytest.approx(f)] and matched.fgf_steps == 1
    icm = model('icm')
    icm.grn_step(vols, rates, None, None, amounts, None, 5., .5, None)
    assert np.allclose(seen[-1][:, 0], rates[:, 0] * r) and not icm.matched_factors
    plain = model(None)
    plain.grn_step(vols, rates, None, None, amounts, None, 5., .5, None)
    assert np.array_equal(seen[-1], rates) and plain.fgf_steps == 0
    assert np.array_equal(rates, [[2., 1.], [4., 1.], [1., 1.]])                     # stored capacities untouched
    with pytest.raises(ValueError):
        m.LayerCavityV2(rm.params(1316, dt=.5, end=10.), fgf='other')


def geometry(s):
    return [s['seal'], s['env_axis'], s['cell_axis'], s['contact_conductance']]


@pytest.mark.parametrize('chassis', ['ref', 'rad'])
def test_layer_is_passive(chassis):
    ch = m.CHASSIS[chassis]
    kw = dict(dt=.5, end=10., **m.CLOCKS[ch['clock']])
    if 'activate' in kw:
        kw['activate'] = round(kw['activate'] / .5) * .5
    plain = od.OrientedCavity(rm.params(1316, **kw), beta=ch['beta'], inherit=ch['inherit'], k=ch['k']).run()['snapshots']
    layered = m.LayerCavityV2(rm.params(1316, **kw), beta=ch['beta'], inherit=ch['inherit'], k=ch['k'], fgf=None).run()['snapshots']
    assert len(plain) == len(layered)
    for x, y in zip(plain, layered):
        assert x['addresses'] == y['addresses'] and x['labels'] == y['labels'] and geometry(x) == geometry(y)
        assert np.array_equal(np.array(x['state']), np.array(y['state']))


def steps(cells, t0=8., t1=17., dt=.125):
    """cells: {address: function t -> (present, inner, class)}; returns the per-step string records."""
    out = []
    for k in range(int(round((t1 - t0) / dt)) + 1):
        t = t0 + k * dt
        rows = [(a, f(t)) for a, f in cells.items()]
        rows = [(a, x[1], x[2]) for a, x in rows if x[0]]
        out.append(dict(t=t, addresses=[a for a, _, _ in rows], inner=''.join('1' if i else '0' for _, i, _ in rows),
                        cls=''.join(c for _, _, c in rows)))
    return out


def test_lineage_position_rule():
    cells = {
        # a: moves in at 10 already ICM, divides at 10.125, both daughters stay in: counted, already matched
        'a': lambda t: (t < 10.125, t >= 10., 'I'),
        'a0': lambda t: (t >= 10.125, True, 'I'), 'a1': lambda t: (t >= 10.125, True, 'I'),
        # b: moves in at 10, divides at 10.125, one daughter back out at 10.5: not counted
        'b': lambda t: (t < 10.125, t >= 10., 'I'),
        'b0': lambda t: (t >= 10.125, True, 'I'), 'b1': lambda t: (t >= 10.125, t < 10.5, 'I'),
        # c: inner but still TE, moves out at 10: already matched
        'c': lambda t: (True, t < 10., 'T'),
        # d: inner ICM, moves out at 10, turns TE at 14.5: converted after 4.5
        'd': lambda t: (True, t < 10., 'T' if t >= 14.5 else 'I'),
        # e: a one-step flicker out at 11: nothing counted
        'e': lambda t: (True, abs(t - 11.) > 1e-9, 'I'),
        # f: moves out at 16.5, too near the end (17) to see the hold: not counted
        'f': lambda t: (True, t < 16.5, 'I'),
        # g: moves out at 10, still ICM until 16.5: not converted within 6 units
        'g': lambda t: (True, t < 10., 'T' if t >= 16.5 else 'I'),
    }
    got = {(e['address'], e['inward']): (e['already'], e['converted']) for e in m.lineage_events(steps(cells))}
    assert got == {('a', True): (True, None), ('c', False): (True, None), ('d', False): (False, 4.5), ('g', False): (False, None)}, got


def made(n=64, n_in=20, icm_in=None, icm_n=3, icm_g=3, gata6=30, water=600., events=(), at32=None):
    def cells(t, kw):
        k_in = kw.get('n_in', n_in)
        i_in = kw.get('icm_in', k_in if icm_in is None else icm_in)
        icm = [i < i_in for i in range(k_in)] + [False] * (n - k_in)
        labels, left_n, left_g = [], kw.get('icm_n', icm_n), kw.get('icm_g', icm_g)
        other_g = max(0, gata6 - left_g)
        for x in icm:
            if x and left_n:
                labels.append(1); left_n -= 1
            elif x and left_g:
                labels.append(-1); left_g -= 1
            elif x:
                labels.append(0)
            elif other_g:
                labels.append(-1); other_g -= 1
            else:
                labels.append(1)
        return dict(t=t, addresses=[f'{i:06b}' for i in range(n)], inner=[i < k_in for i in range(n)], labels=labels,
                    u=[0. if x else .8 for x in icm], v=[.8 if x else 0. for x in icm], y=[0.] * n)
    marks = {t: (at32 if (at32 and abs(t - m.T32) < 1e-9) else {}) for t in m.MARKS}
    return dict(reached=m.END, planned_end=m.END, status=[], envelope_vol_error=0., surface_area_max=0.,
                ledger=dict(influx=10., efflux=0., residual_abs=0.), layer_aligned=True, fgf_steps=1, matched_factor=None,
                layer_cells=[cells(t, kw) for t, kw in marks.items()], events=list(events), opened=[9.3],
                history=[dict(t=t, inner=n_in, cells=n, water_pl=water) for t in m.MARKS],
                cavity=[dict(t=m.END, bodies=1, depth=.05, inner_side_cos=-1., inner_cells=2)])


def table(**by_arm):
    return {m.key(j): made(**by_arm.get(j['arm'], {})) for j in m.jobs()}


def event(t, converted, already=False, inward=False):
    return dict(address='x', t=t, inward=inward, start='U', already=already, converted=converted)


def test_scorer_on_made_up_tables():
    good = table(rad_layer=dict(at32=dict(n_in=10, icm_in=2)), rad_icm=dict(icm_n=6, icm_g=2), rad_matched=dict(icm_n=9, icm_g=1),
                 ref_layer=dict(events=[event(10., 4.5), event(12., None, already=True), event(8., None)]),
                 ref_icm=dict(gata6=10, water=620.), ref_matched=dict(gata6=20))
    s = m.score(good)
    assert all(s['outcomes'].values()) and s['scored'] == 11, s['outcomes']
    assert s['stats']['ref_layer']['outward_after_32'] == dict(needing_conversion=5, converted=5, already=5)   # pooled, 5 histories
    bad = table(rad_layer=dict(icm_in=10, icm_g=1, at32=dict(n_in=10, icm_in=8)), rad_icm=dict(icm_n=0, icm_g=0),
                ref_layer=dict(events=[event(10., None), event(12., 1., already=True)]), ref_icm=dict(gata6=30, water=800.),
                ref_matched=dict(gata6=35))
    bad[m.key(m.jobs()[0])]['status'] = ['event limit']
    assert not any(m.score(bad)['outcomes'].values()), m.score(bad)['outcomes']
    t = table()
    del t[m.key(dict(arm='rad_matched', clock='supply', seed=1313))]
    out = m.score(t)['outcomes']
    assert out['M1'] is False and out['M6'] is None and out['M7'] is not None and out['M8'] is not None


def test_design():
    assert len(m.jobs()) == 30 and set(m.FORECASTS) == {f'M{i}' for i in range(1, 12)}
    assert {a: v['fgf'] for a, v in m.ARMS.items()} == dict(ref_layer=None, ref_icm='icm', ref_matched='matched', rad_layer=None,
                                                             rad_icm='icm', rad_matched='matched')
    assert (m.WITHDRAWN / 'WITHDRAWN.md').exists() and not (m.WITHDRAWN / 'runs').exists()
    assert all((m.OLD / 'runs' / f"{m.CHASSIS[c]['old']}-{k}.json").exists() for c in m.CHASSIS for k in m.SEEDS)
