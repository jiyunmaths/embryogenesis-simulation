"""outer-thinning-v1: with f = 1, the nudge and m = 0 the runner is the sealed arm of sealed-outer-layer-v1; without the
nudge no nudge is made and the seal still acts; the outer-face factor and contractility reach the model; the model's
relaxation is restored; scorer, including failed runs, on made-up tables (no outcome)."""
import numpy as np

from benchmarks import outer_thinning as m
from benchmarks import sealed_outer_layer as sol
from benchmarks import oriented_division as od
from embryo import pocket_body as pb
from embryo import reference_model as rm


def params(end, **extra):
    kw = dict(dt=.5, end=end, **m.CLOCKS['early'], **extra)
    kw['activate'] = 9.
    return rm.params(1316, **kw)


def test_plain_settings_are_the_sealed_arm():
    a = sol.SealedCavity(params(12.), beta=od.RADIAL, c=0., seal=True)
    ra = a.run()
    model = m.ThinningCavity(params(12.), nudge=True, m=0.)
    rb = model.run()
    assert len(ra['snapshots']) == len(rb['snapshots'])
    for x, y in zip(ra['snapshots'], rb['snapshots']):
        assert x['addresses'] == y['addresses'] and x['labels'] == y['labels'] and x['inner'] == y['inner']
        assert np.array_equal(np.array(x['state']), np.array(y['state'])) and x['water'] == y['water']
    assert model.seal_steps == a.seal_steps > 0 and model.seal_nudges == a.seal_nudges > 0 and model.seal_rejects == a.seal_rejects
    assert model.grad_skips == 0 and model.contract_steps == 0


def test_no_nudge_seals_without_nudging_and_restores_the_model():
    relax = pb.relax_enclosed
    model = m.ThinningCavity(params(12.), nudge=False, m=0.)
    model.run()
    assert pb.relax_enclosed is relax
    assert model.seal_steps > 0 and model.seal_nudges == 0 and len(model.axis_log) == 24


def test_spreading_and_contractility_reach_the_model():
    job = dict(arm='spread_free_c', clock='early', seed=1316)
    built = m.build(job, dt=.5)
    assert built.p.body_outer_face == m.F == .6 and built.m == 1. and not built.nudge and built.p.activate == 9.
    assert m.build(dict(job, arm='free')).p.body_outer_face == 1. and m.build(dict(job, arm='spread')).nudge
    relax = pb.relax_enclosed
    model = m.ThinningCavity(params(11., body_outer_face=m.F), nudge=False, m=1.)
    model.run()
    assert pb.relax_enclosed is relax
    assert model.contract_steps > 0 and model.seal_steps > 0 and model.seal_nudges == 0


def run(inner=(11, 16, 22, 22, 22), high=32, cos=-1., depth=.3, status=(), water=600., lin=5, outer=40, error=False):
    n = 64
    cell = lambda t, k: dict(t=t, addresses=[str(i) for i in range(n)], labels=[1] * high + [-1] * (n - high),
                             inner=[True] * k + [False] * (n - k), polarity=[1.] * n)
    r = dict(reached=m.END, planned_end=m.END, status=list(status), envelope_vol_error=0., surface_area_max=0., opened=[9.3],
             ledger=dict(influx=10., efflux=0., residual_abs=0.), rejected_steps=0, polarity_aligned=True, divisions=[], axes=[],
             seal_steps=5, seal_nudges=1, seal_rejects=1, breach_steps=0, breach_max=0, sealed_end=10, contract_steps=5, grad_skips=0,
             exposed_sealed_steps=1, nudge=True, outer_face=1., inner_area_fraction_end=.5, cells=[cell(t, k) for t, k in zip(m.MARKS, inner)],
             history=[dict(t=t, counts=[high, n - high, 0], inner=k, cells=32 if t == m.T32 else n, water_pl=water, share=1., seal=1.,
                           apolar=4, apolar_outer=1) for t, k in zip(m.MARKS, inner)],
             cavity=[dict(t=m.END, bodies=1, depth=depth, near_um=5., far_um=30., radius_um=50., inner_side_cos=cos, inner_cells=lin,
                          outer_cells=outer, roundness=.9)])
    if error:
        r.update(reached=20., error='ValueError("made up")', cells=r['cells'][:2], history=r['history'][:2], cavity=[])
    return r


LINED = dict(inner=(11, 16, 22, 22, 22), lin=22, outer=20, water=300., depth=.07)


def old():
    return {k: run(**LINED) for k in m.SEEDS}


def table(per_arm=None, failed=()):
    per_arm = per_arm or {}
    return {m.key(j): run(**per_arm.get(j['arm'], {}), error=(j['arm'], j['seed']) in failed) for j in m.jobs()}


def test_scorer_on_made_up_tables():
    s = m.score(table(), old=old())
    assert all(s['outcomes'].values()) and s['scored'] == 13
    assert s['stats']['spread']['off_end'] == [17] * 5 and s['stats']['comparison']['inner_end'] == [22] * 5
    lined = dict(LINED, water=280., high=40, depth=.05)
    t = table({a: lined for a in m.ARMS})
    t['free', 'early', 1312]['status'] = ['event limit']
    assert m.score(t, old=old())['outcomes'] == dict(T1=False, T2=False, T3=False, T4=False, T5=False, T6=False, T7=False, T8=False,
                                                     T9=True, T10=False, T11=False, T12=False, T13=False)


def test_failed_runs_are_scored_only_when_they_could_not_matter():
    lined = dict(LINED, depth=.05)
    per_arm = {'spread': lined, 'free': lined, 'spread_free': lined}
    # two failures and three one-sided runs: the failures could decide T5, so it and T6 are unscored
    s = m.score(table(per_arm, failed={('spread_free_c', 1311), ('spread_free_c', 1312)}), old=old())['outcomes']
    assert s['T1'] is False and s['T5'] is None and s['T6'] is None and s['T7'] is None and s['T12'] is None and s['T2'] is False
    # one failure and four one-sided runs: true whatever the failed run did
    s = m.score(table(per_arm, failed={('spread_free_c', 1311)}), old=old())['outcomes']
    assert s['T5'] is True and s['T6'] is True and s['T7'] is True and s['T12'] is True and s['T13'] is True
    # two failures among lined runs: false whatever they did
    s = m.score(table({a: lined for a in m.ARMS}, failed={('spread_free_c', 1311), ('spread_free_c', 1312)}), old=old())['outcomes']
    assert s['T5'] is False and s['T6'] is False and s['T7'] is False and s['T12'] is False and s['T13'] is None


def test_design():
    assert len(m.jobs()) == 20 and set(m.FORECASTS) == {f'T{i}' for i in range(1, 14)}
    assert [(m.ARMS[a]['f'], m.ARMS[a]['nudge'], m.ARMS[a]['m']) for a in ('spread', 'free', 'spread_free', 'spread_free_c')] == [
        (.6, True, 0.), (1., False, 0.), (.6, False, 0.), (.6, False, 1.)]
    assert m.bound([True] * 4 + [None]) is True and m.bound([True] * 3 + [None] * 2) is None and m.bound([True] + [None] * 2 + [False] * 2) is False
