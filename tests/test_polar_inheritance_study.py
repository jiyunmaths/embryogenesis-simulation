"""polar-inheritance-v1: the subclass with both changes off equals the model; the scorer on made-up tables (no outcome)."""
import numpy as np

from benchmarks import polar_inheritance as m
from embryo import reference_model as rm


def test_both_off_is_the_model():
    kw = dict(dt=.5, end=11., **m.CLOCKS['early'])
    kw['activate'] = 9.
    a = rm.model(1316, **kw).run()
    model = m.PolarCavity(rm.params(1316, **kw), inherit=False, k=0.)
    b = model.run()
    assert len(a['snapshots']) == len(b['snapshots']) == len(model.pol_trace)
    for x, y in zip(a['snapshots'], b['snapshots']):
        assert x['addresses'] == y['addresses'] and x['labels'] == y['labels'] and x['inner'] == y['inner']
        assert np.array_equal(np.array(x['state']), np.array(y['state'])) and x['water'] == y['water']
    assert model.division_log and all(0. <= d['share'] <= .5 for d in model.division_log)


def test_inheritance_and_tension_rules():
    assert abs((1. + m.K) / 1.15 - 1.5) < 1e-12
    pol = np.array([0., .5, 1.])
    felt = ((1. + .15 * pol) * (1. + m.K * (1. - pol)) - 1.) / .15
    assert np.allclose(1. + .15 * felt, [1.725, 1.075 * 1.3625, 1.15])


def run(inner=(0, 0, 0, 0, 0), high=32, cos=-1., depth=.3, opened=9.3, status=(), apolar=4):
    n = 64
    cell = lambda t, k: dict(t=t, addresses=[str(i) for i in range(n)], labels=[1] * high + [-1] * (n - high),
                             inner=[True] * k + [False] * (n - k), polarity=[1.] * n)
    return dict(reached=m.END, planned_end=m.END, status=list(status), envelope_vol_error=0., surface_area_max=0., opened=[opened],
                ledger=dict(influx=10., efflux=0., residual_abs=0.), rejected_steps=0, polarity_aligned=True,
                divisions=[dict(mother='0', cells=16, polarity=1., share=.1), dict(mother='1', cells=16, polarity=1., share=.4)],
                cells=[cell(t, k) for t, k in zip(m.MARKS, inner)],
                history=[dict(t=t, counts=[high, n - high, 0], inner=k, cells=32 if t == m.T32 else n, water_pl=600., share=1., seal=1.,
                              apolar=apolar, apolar_outer=1) for t, k in zip(m.MARKS, inner)],
                cavity=[dict(t=m.END, bodies=1, depth=depth, near_um=5., far_um=30., radius_um=50., inner_side_cos=cos, inner_cells=2,
                             outer_cells=60, roundness=.9)])


def table(**by_arm):
    return {m.key(j): run(**by_arm.get(j['arm'], {})) for j in m.jobs()}


def old():
    return {(c, k): run() for c in m.CLOCKS for k in m.SEEDS}


def test_scorer_on_made_up_tables():
    full = dict(inner=(10, 11, 12, 12, 12))
    s = m.score(table(both=full, strong=full, tension=full), old=old())
    o = s['outcomes']
    # none equals base; inherit like none; tension, both, strong hold a mass at 32 cells and the end, one-sided; both-supply has 12
    assert o == dict(Q1=True, Q2=True, Q3=True, Q4=True, Q5=True, Q6=True, Q7=True, Q8=True, Q9=False, Q10=True, Q11=True, Q12=True)
    assert s['stats']['both-early']['unequal_divisions'] == [1] * 5 and s['stats']['both-early']['inner_32'] == [10] * 5
    t = table(none=dict(high=30), inherit=dict(inner=(0, 0, 5, 0, 0)), both=dict(inner=(9, 9, 9, 9, 7), opened=14., high=40, cos=.2))
    t['strong', 'early', 1312]['status'] = ['event limit']
    o = m.score(t, old=old())['outcomes']
    assert o == dict(Q1=False, Q2=False, Q3=False, Q4=False, Q5=True, Q6=False, Q7=False, Q8=False, Q9=True, Q10=False, Q11=False, Q12=False)


def test_design():
    assert len(m.jobs()) == 30 and m.PAIRS[-1] == ('both', 'supply') and set(m.FORECASTS) == {f'Q{i}' for i in range(1, 13)}
