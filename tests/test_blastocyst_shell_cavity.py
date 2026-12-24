"""Fast tests of the shell-law cavity study: jobs, gates and scoring."""
from benchmarks import blastocyst_shell_cavity as sc


def run(job, water=38., share=1., lead=('B00000',), pair=('a', 'b'), near=4., far=27., cos=-.99, surface=0., residual=4e-5):
    body = dict(id=0, water=water, pressure_pa=470., depth=.3, outer_cells=20, inner_cells=10, inner_area_fraction=.5,
                roundness=.95, surface_area=0., radius_um=28., near_um=near, far_um=far, embryo_radius_um=44., inner_total=12,
                inner_side_cos=cos, cells=30)
    return dict(job=job, end=dict(t=30., water=water, wet=1, share=share, lead=list(lead), counts=[30, 20, 14]),
                first=dict(t=19.9, event='open', pair=list(pair), kind=1, radius=.5), opens=1, closes=0,
                body_log=[dict(t=20., event='promoted', body=0, cause='size', water_pl=.3)], bodies_final=[],
                trace=[dict(t=30., bodies=[body])], ledger=dict(residual_abs=residual, influx=103., efflux=-2.), status=[],
                dropped_pl=0., envelope_vol_error=1e-10, surface_area_max=surface, surface_nudges=0, rejected_steps=0,
                failed_promotions=0)


def table(**changes):
    return {sc.key(j): run(j, **changes) for j in sc.jobs()}


def test_jobs():
    js = sc.jobs()
    assert len(js) == 30 and len({sc.name(j) for j in js}) == 30
    assert sc.settings(dict(arm='main', seed=1, dt=.125)) == dict(seed_spread=.03, body_fraction=.8, envelope_law='shell',
                                                                  wall_tension_mN_m=.34)
    assert sc.settings(dict(arm='open', seed=1, dt=.125))['body_enclosed'] is False
    assert sc.settings(dict(arm='tension05', seed=1, dt=.125))['wall_tension_mN_m'] == .5
    assert not set(sc.SEEN) & set(sc.FRESH) and 1316 not in sc.FRESH


def test_clean_table():
    out = sc.score(table())
    # S12 (1311 stays less eccentric) is false on a table where every cavity is to one side
    assert out['scored'] == 12 and all(v for k, v in out['outcomes'].items() if k != 'S12') and out['outcomes']['S12'] is False


def test_failures_are_detected():
    t = table()
    t[('main', 1312, .0625)] = run(dict(arm='main', seed=1312, dt=.0625), near=12., cos=-.5, water=60., pair=('c', 'd'))
    t[('main', 1313, .0625)] = run(dict(arm='main', seed=1313, dt=.0625), near=12., pair=('c', 'd'))
    o = sc.score(t)['outcomes']
    assert (o['S3'], o['S4'], o['S5'], o['S6'], o['S7']) == (False,) * 5 and o['S1'] and o['S2']
    t = table()
    t[('fresh', 1318, .125)] = run(dict(arm='fresh', seed=1318, dt=.125), share=.5)
    t[('open', 1313, .125)] = run(dict(arm='open', seed=1313, dt=.125), surface=.05, water=30.)
    t[('tension05', 1311, .125)] = run(dict(arm='tension05', seed=1311, dt=.125), water=30.)
    o = sc.score(t)['outcomes']
    assert o['S8'] is False and o['S10'] is False and o['S11'] is False and o['S2'] is True


def test_gates():
    t = table()
    t[('main', 1311, .25)] = run(dict(arm='main', seed=1311, dt=.25), surface=.01)
    out = sc.score(t)
    o = out['outcomes']
    assert o['S2'] is False and o['S1'] is None and o['S12'] is None and o['S8'] is True and out['stats']['invalid'] == ['main-1311-0.25']
    t = table(residual=2e-3)
    assert sc.score(t)['scored'] == 1
    t = table(); del t[('fresh', 1321, .125)]
    o = sc.score(t)['outcomes']
    assert o['S2'] is False and o['S8'] is None and o['S1'] is True
    t = table(near=10.)
    assert sc.score(t)['outcomes']['S12'] is True
