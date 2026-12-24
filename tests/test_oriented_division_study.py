"""oriented-division-v1: zero bias equals the model; the bias turns the axis; the scorer on made-up tables (no outcome)."""
import numpy as np

from benchmarks import oriented_division as m
from benchmarks import blastocyst_dividing_zygote_cavitation as ref
from embryo import live_cavity as lc
from embryo import reference_model as rm


def short(**arm):
    kw = dict(dt=.5, end=8., **m.CLOCKS['early'])
    kw['activate'] = 9.
    model = m.OrientedCavity(rm.params(1316, **kw), **arm)
    return model, model.run(), kw


def test_zero_bias_is_the_model():
    model, b, kw = short(beta=0.)
    a = rm.model(1316, **kw).run()
    assert len(a['snapshots']) == len(b['snapshots']) and not model.axis_log
    for x, y in zip(a['snapshots'], b['snapshots']):
        assert x['addresses'] == y['addresses'] and x['labels'] == y['labels'] and x['inner'] == y['inner']
        assert np.array_equal(np.array(x['state']), np.array(y['state'])) and x['water'] == y['water']


def test_radial_bias_turns_the_axis_and_restores_the_model_routines():
    split, cell = lc.split, ref.fast_power_cell
    model, b, _ = short(beta=m.RADIAL)
    assert lc.split is split and ref.fast_power_cell is cell
    done = [a for a in model.axis_log]
    assert len(done) == 8 + sum(1 for d in model.division_log if len(d['mother']) == 4)
    assert all(len(a['mother']) in m.ROUNDS and a['cos'] > .999 for a in done)
    assert len(b['snapshots'][-1]['addresses']) == len(set(b['snapshots'][-1]['addresses']))


def test_biased_matrix():
    cov = np.diag([1., 2., 4.])
    assert m.biased(cov, np.array([1., 0., 0.]), 0.)[1] is None and m.biased(cov, np.zeros(3), 1.)[1] is None
    lead = lambda c: np.abs(np.linalg.eigh(c)[1][:, -1])
    assert np.allclose(lead(m.biased(cov, np.array([2., 0., 0.]), .3)[0]), [0., 0., 1.])       # 0.25 + 0.3 < 1: long axis kept
    assert np.allclose(lead(m.biased(cov, np.array([2., 0., 0.]), 1.)[0]), [1., 0., 0.])       # 0.25 + 1 > 1: radial


def run(inner=(0, 0, 0, 0, 0), high=32, cos=-1., depth=.3, opened=9.3, status=(), axes=0):
    n = 64
    cell = lambda t, k: dict(t=t, addresses=[str(i) for i in range(n)], labels=[1] * high + [-1] * (n - high),
                             inner=[True] * k + [False] * (n - k), polarity=[1.] * n)
    return dict(reached=m.END, planned_end=m.END, status=list(status), envelope_vol_error=0., surface_area_max=0., opened=[opened],
                ledger=dict(influx=10., efflux=0., residual_abs=0.), rejected_steps=0, polarity_aligned=True,
                divisions=[dict(mother='000', cells=16, polarity=1., share=.1), dict(mother='1', cells=4, polarity=1., share=.1)],
                axes=[dict(mother='000', model_cos=.1, cos=1.)] * axes,
                cells=[cell(t, k) for t, k in zip(m.MARKS, inner)],
                history=[dict(t=5., counts=[8, 8, 0], inner=2, cells=16, water_pl=0., share=1., seal=1., apolar=0, apolar_outer=0)] +
                        [dict(t=t, counts=[high, n - high, 0], inner=k, cells=32 if t == m.T32 else n, water_pl=600., share=1., seal=1.,
                              apolar=4, apolar_outer=1) for t, k in zip(m.MARKS, inner)],
                cavity=[dict(t=m.END, bodies=1, depth=depth, near_um=5., far_um=30., radius_um=50., inner_side_cos=cos, inner_cells=2,
                             outer_cells=60, roundness=.9)])


def table(**by_arm):
    return {m.key(j): run(**by_arm.get(j['arm'], {})) for j in m.jobs()}


def old():
    return {('early', k): run() for k in m.SEEDS}


def test_scorer_on_made_up_tables():
    s = m.score(table(tilt1=dict(inner=(9, 9, 9, 9, 9)), radial=dict(inner=(20, 14, 13, 12, 12), axes=3),
                      radial_polar=dict(inner=(20, 14, 13, 13, 13))), old=old())
    assert s['outcomes'] == dict(R1=True, R2=True, R3=True, R4=False, R5=True, R6=True, R7=True, R8=True, R9=True, R10=True, R11=False,
                                 R12=True, R13=True, R14=True)
    st = s['stats']['radial-early']
    assert st['inner_16'] == [2] * 5 and st['unequal_divisions'] == [1] * 5 and st['biased_divisions'] == [3] * 5 and st['inner_high_end'] == [[12, 12]] * 5
    t = table(none=dict(high=30), radial=dict(inner=(9, 9, 5, 5, 5), opened=14., high=40, cos=.2), radial_polar=dict(inner=(9, 9, 5, 5, 5)))
    t['tilt03', 'early', 1312]['status'] = ['event limit']
    assert m.score(t, old=old())['outcomes'] == dict(R1=False, R2=False, R3=True, R4=False, R5=False, R6=False, R7=False, R8=False, R9=False,
                                                     R10=False, R11=True, R12=False, R13=False, R14=False)


def test_design():
    assert len(m.jobs()) == 35 and set(m.FORECASTS) == {f'R{i}' for i in range(1, 15)} and m.ARMS['none']['beta'] == 0.
