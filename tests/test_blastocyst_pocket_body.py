"""Fast tests of the pocket-body study: jobs, gates and scoring."""
import copy

from benchmarks import blastocyst_pocket_body as pb


def run(job, water=1.15, share=1., lead=('B00000',), cause='size', pair=('a', 'b'), depth=.5, inner=5, outer=7, extra=()):
    body = job['arm'] != 'nobody'
    log = [dict(t=20.7, event='promoted', body=0, cause=cause, water_pl=.4)] + list(extra) if body else []
    trace = [dict(t=22., bodies=[dict(id=0, water=water, pressure_pa=600., depth=depth, cells=inner + outer, outer_cells=outer,
                                      inner_cells=inner, inner_area_fraction=.5, roundness=.8)])] if body else []
    return dict(end=dict(t=22., water=water, wet=1, share=share, lead=list(lead) if body else [['a', 'b']]),
                first=dict(t=20.5, event='open', pair=list(pair), kind=1, radius=.5), opens=1, closes=0, body_log=log,
                bodies_final=[], trace=trace, ledger=dict(residual_abs=1e-6, influx=3.), status=[], dropped_pl=0.,
                envelope_vol_error=1e-10, surface_area_max=0., surface_nudges=0, rejected_steps=0, failed_promotions=0)


def table(**changes):
    return {pb.key(j): run(j, **changes) for j in pb.jobs()}


def test_jobs():
    js = pb.jobs()
    assert len(js) == 35 and len({pb.name(j) for j in js}) == 35
    assert 'body_fraction' not in pb.settings(dict(arm='nobody', seed=1, config='base', dt=.125))
    assert pb.settings(dict(arm='lenslaw', seed=1, config='sealed', dt=.125))['body_pressure_law'] == 'lens'
    assert pb.settings(dict(arm='body', seed=1, config='sealed', dt=.125)) == dict(seed_spread=.03, junction_barrier=2., body_fraction=.8)


def test_all_hold_on_a_clean_table():
    sc = pb.score(table())
    assert all(sc['outcomes'].values()) and sc['scored'] == 11 and sc['held'] == 11
    assert sc['stats']['one_body'] == 20 and sc['stats']['same_first_contact'] == 10


def test_failures_are_detected():
    t = table()
    k = ('body', 1312, 'sealed', .125)
    t[k] = run(dict(arm='body'), share=.4)
    sc = pb.score(t)
    assert sc['outcomes']['B1'] is False and sc['outcomes']['B2'] is False and sc['stats']['not_one_body'] == ['1312-sealed-0.125']
    t = table(); t[k] = run(dict(arm='body'), cause='contact lost')
    assert pb.score(t)['outcomes']['B4'] is False and pb.score(t)['outcomes']['B3'] is True
    t = table(); t[k] = run(dict(arm='body'), extra=[dict(t=21., event='merged', bodies=[0, 1], water_pl=1.)])
    assert pb.score(t)['outcomes']['B5'] is False
    t = table(); t[k] = run(dict(arm='body'), water=1.3)
    sc = pb.score(t)
    assert sc['outcomes']['B6'] is False and sc['outcomes']['B8'] is False
    t = table()
    for s in (1311, 1312, 1313):
        t[('body', s, 'base', .125)] = run(dict(arm='body'), pair=('c', 'd'))
    assert pb.score(t)['outcomes']['B7'] is False
    t = table(); t[k] = run(dict(arm='body'), inner=0, depth=.8)
    sc = pb.score(t)
    assert sc['outcomes']['B9'] is False and sc['outcomes']['B10'] is False


def test_gates():
    t = table()
    bad = copy.deepcopy(t[('body', 1311, 'base', .125)]); bad['ledger']['residual_abs'] = 1e-3
    assert not pb.valid(bad)
    bad = copy.deepcopy(t[('body', 1311, 'base', .125)]); bad['surface_area_max'] = .01
    assert not pb.valid(bad)
    t[('nobody', 1311, 'base', .125)] = dict(error='x')
    sc = pb.score(t)
    assert sc['outcomes']['B11'] is False and sc['outcomes']['B1'] is True
    t[('body', 1311, 'base', .125)] = dict(error='x')
    sc = pb.score(t)
    assert sc['outcomes']['B1'] is None and sc['outcomes']['B8'] is True and sc['scored'] < 11
