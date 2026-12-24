"""trophectoderm-layer-v1: the switch's equations (steady states, hysteresis, flip time, nothing before compaction);
the layer is passive without the FGF4 rule (both chassis, exact); the rule scales secretion only; daughters inherit;
exposure events; the scorer on made-up tables (no outcome)."""
import numpy as np

from benchmarks import oriented_division as od
from benchmarks import trophectoderm_layer as m
from embryo import pocket_body as pb
from embryo import reference_model as rm


def evolve(state, p, span, t0=5., dt=.125):
    y, u, v = (np.array([x], float) for x in state)
    t, out = t0, []
    while t < t0 + span - 1e-9:
        y, u, v = m.advance(y, u, v, np.array([p]), t, dt)
        t += dt
        out.append((t - t0, y[0], u[0], v[0]))
    return out


def test_switch_equations():
    te = evolve((1., 0., 0.), 1., 12.)[-1][1:]
    icm = evolve((1., 0., 0.), 0., 12.)[-1][1:]
    assert np.allclose(te, (1., .8, 0.), atol=2e-3) and np.allclose(icm, (0., 0., .8), atol=2e-3)
    assert m.classes([te[1]], [te[2]])[0] == 1 and m.classes([icm[1]], [icm[2]])[0] == -1
    keep_te, keep_icm = evolve(te, .5, 30.)[-1], evolve(icm, .5, 30.)[-1]                # bistable at p = 0.5
    assert keep_te[2] > keep_te[3] and keep_icm[3] > keep_icm[2]
    flip = next(x[0] for x in evolve(te, 0., 15.) if m.classes([x[2]], [x[3]])[0] == -1)
    assert abs(flip - 4.) < .26
    y, u, v = m.advance(np.ones(2), np.zeros(2), np.zeros(2), np.zeros(2), 4.375, .125)   # before compaction: nothing
    assert np.array_equal(y, np.ones(2)) and not u.any() and not v.any()
    y, u, v = m.advance(np.ones(1), np.zeros(1), np.zeros(1), np.zeros(1), 4.25, .5)      # only the part after 4.5
    y2, _, _ = m.advance(np.ones(1), np.zeros(1), np.zeros(1), np.zeros(1), 4.5, .25)
    assert np.isclose(y[0], y2[0])


def geometry(s):
    return [s['seal'], s['env_axis'], s['cell_axis'], s['contact_conductance']]


def same_run(chassis):
    ch = m.CHASSIS[chassis]
    kw = dict(dt=.5, end=10., **m.CLOCKS[ch['clock']])
    if 'activate' in kw:
        kw['activate'] = round(kw['activate'] / .5) * .5
    plain = od.OrientedCavity(rm.params(1316, **kw), beta=ch['beta'], inherit=ch['inherit'], k=ch['k']).run()['snapshots']
    model = m.LayerCavity(rm.params(1316, **kw), beta=ch['beta'], inherit=ch['inherit'], k=ch['k'], fgf=False)
    layered = model.run()['snapshots']
    assert len(plain) == len(layered) and len(model.layer_trace) == len(layered)
    for x, y in zip(plain, layered):
        assert x['addresses'] == y['addresses'] and x['labels'] == y['labels'] and geometry(x) == geometry(y)
        assert np.array_equal(np.array(x['state']), np.array(y['state'])) and x['water'] == y['water']
    last = model.layer_trace[-1]
    assert set(model.layer) == set(layered[-1]['addresses']) and len(last['u']) == len(layered[-1]['addresses'])
    return model


def test_layer_is_passive_on_both_chassis():
    ref = same_run('ref')
    rad = same_run('rad')
    for model in (ref, rad):
        u = np.array([s[1] for s in model.layer.values()])
        assert u.max() > .2                                             # the switch ran


def test_fgf_rule_scales_secretion_only(monkeypatch):
    seen = []
    monkeypatch.setattr(pb.BodyCavity, 'grn_step', lambda self, vols, rates, *a: seen.append(np.array(rates, float)) or 'stepped')
    model = m.LayerCavity(rm.params(1316, dt=.5, end=10.), fgf=True)
    model.layer = {'0': (1., .8, 0.), '1': (0., 0., .8)}
    model.grn_addresses = ['1', '0']
    rates = np.array([[2., 3.], [4., 5.]])
    assert model.grn_step(None, rates, None, None, None, None, 5., .5, None) == 'stepped'
    assert np.allclose(seen[-1][:, 0], [2., 4. * m.rep(.8)]) and np.allclose(seen[-1][:, 1], [3., 5.])
    assert np.array_equal(rates, [[2., 3.], [4., 5.]]) and model.fgf_steps == 1         # the stored capacities are untouched
    plain = m.LayerCavity(rm.params(1316, dt=.5, end=10.), fgf=False)
    plain.layer, plain.grn_addresses = model.layer, model.grn_addresses
    plain.grn_step(None, rates, None, None, None, None, 5., .5, None)
    assert np.array_equal(seen[-1], rates) and plain.fgf_steps == 0
    assert np.isclose(m.rep(.8), 1. / 17.)


def test_daughters_inherit(monkeypatch):
    monkeypatch.setattr(od.OrientedCavity, 'divide', lambda self, plan, addresses, batch, *rest: (['00', '01', '1'], 'rest'))
    model = m.LayerCavity(rm.params(1316, dt=.5, end=10.))
    model.layer, model.addr = {'0': (.1, .2, .3), '1': (.4, .5, .6)}, ['0', '1']
    assert model.divide(None, ['0', '1'], ['0']) == (['00', '01', '1'], 'rest')
    assert model.layer == {'00': (.1, .2, .3), '01': (.1, .2, .3), '1': (.4, .5, .6)} and model.addr == ['00', '01', '1']


def test_exposure_events():
    snaps, trace = [], []
    for k in range(60):
        t = 9.5 + .125 * k
        a = '1' if t >= 10. else '0'                  # cell a: inner until t = 10, then outer for good
        b = '1' if abs(t - 11.) < 1e-9 else '0'       # cell b: a one-step flicker at t = 11
        c = '1' if t >= 10.5 else '0'                 # cell c: moves out at 10.5 and stays ICM
        snaps.append(dict(t=t, addresses=['a', 'b', 'c'], inner=[a == '0', b == '0', c == '0']))
        te_a = t >= 12.
        trace.append(dict(u=np.array([.8 if te_a else 0., 0., 0.]), v=np.array([0. if te_a else .8, .8, .8])))
    events = m.exposure_events(snaps, trace)
    assert [(e['address'], e['inward'], e['match']) for e in events] == [('a', False, 2.), ('c', False, None)]   # b flickers


def made(n=64, n_in=20, icm_in=None, te_out=None, icm_n=3, icm_g=3, gata6=30, water=600., events=(), clean=True, at32=None):
    def cells(t, kw):
        k_in = kw.get('n_in', n_in)
        i_in = kw.get('icm_in', k_in if icm_in is None else icm_in)
        t_out = kw.get('te_out', n - k_in if te_out is None else te_out)
        inner = [i < k_in for i in range(n)]
        icm = [(i < i_in) if i < k_in else (i - k_in >= t_out) for i in range(n)]
        labels, left_n, left_g = [], kw.get('icm_n', icm_n), kw.get('icm_g', icm_g)
        other_g = max(0, kw.get('gata6', gata6) - left_g)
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
        return dict(t=t, addresses=[f'{i:06b}' for i in range(n)], inner=inner, labels=labels,
                    u=[0. if x else .8 for x in icm], v=[.8 if x else 0. for x in icm], y=[0.] * n)
    marks = {t: (at32 if (at32 and abs(t - m.T32) < 1e-9) else {}) for t in m.MARKS}
    return dict(reached=m.END, planned_end=m.END, status=[] if clean else ['event limit'], envelope_vol_error=0., surface_area_max=0.,
                ledger=dict(influx=10., efflux=0., residual_abs=0.), layer_aligned=True, polarity_aligned=True, fgf_steps=1,
                layer_cells=[cells(t, kw) for t, kw in marks.items()], exposures=list(events), opened=[9.3],
                history=[dict(t=t, inner=n_in, cells=n, water_pl=water) for t in m.MARKS],
                cavity=[dict(t=m.END, bodies=1, depth=.05, inner_side_cos=-1., inner_cells=2)])


def table(**by_arm):
    return {m.key(j): made(**by_arm.get(j['arm'], {})) for j in m.jobs()}


OUT_OK = [dict(address='x', t=10., inward=False, match=1., start=-1), dict(address='y', t=12., inward=False, match=None, start=-1)]
OUT_NO = [dict(address='x', t=10., inward=False, match=None, start=-1), dict(address='y', t=8., inward=False, match=1., start=1)]


def test_scorer_on_made_up_tables():
    good = table(rad_layer=dict(at32=dict(n_in=10, icm_in=2)), rad_fgf=dict(icm_n=6, icm_g=2), ref_layer=dict(events=OUT_OK, gata6=30),
                 ref_fgf=dict(gata6=10, water=620.))
    s = m.score(good)
    assert all(s['outcomes'].values()) and s['scored'] == 9, s['outcomes']
    bad = table(rad_layer=dict(icm_in=10, icm_n=3, icm_g=1, at32=dict(n_in=10, icm_in=8)), rad_fgf=dict(icm_n=0, icm_g=0),
                ref_layer=dict(events=OUT_NO, gata6=30), ref_fgf=dict(gata6=30, water=800.))
    bad[m.key(m.jobs()[0])]['status'] = ['event limit']
    assert not any(m.score(bad)['outcomes'].values())
    t = table()
    del t[m.key(dict(arm='rad_fgf', clock='supply', seed=1313))]
    out = m.score(t)['outcomes']
    assert out['L1'] is False and out['L6'] is None and out['L8'] is None and out['L7'] is not None and out['L5'] is not None


def test_design():
    assert len(m.jobs()) == 20 and set(m.FORECASTS) == {f'L{i}' for i in range(1, 10)}
    assert {j['clock'] for j in m.jobs() if j['arm'].startswith('rad')} == {'supply'}
    assert {j['clock'] for j in m.jobs() if j['arm'].startswith('ref')} == {'early'}
    assert all((m.OLD / 'runs' / f"{m.CHASSIS[c]['old']}-{k}.json").exists() for c in m.CHASSIS for k in m.SEEDS)
