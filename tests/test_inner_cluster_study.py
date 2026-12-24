"""inner-cluster-v1: zero rules equal the radial_polar model; the rules change the tensions as designed; scorer (no outcome)."""
import numpy as np

from benchmarks import inner_cluster as m
from benchmarks import oriented_division as od
from embryo import pocket_body as pb
from embryo import reference_model as rm


def test_state_tensions():
    t = np.ones((4, 4)); pol = np.array([1., 0., .5])                     # three cells, one body
    s = m.state_tensions(t, pol, 3, 2., .5)
    assert np.allclose(s[:3, 3], [1., 3., 2.]) and np.allclose(s[3, :3], [1., 3., 2.])
    assert np.isclose(s[1, 2], 1. - .5 * .5) and np.isclose(s[0, 1], 1.) and np.isclose(s[1, 1], .5)
    assert np.array_equal(t, np.ones((4, 4)))                             # input untouched


def short(arm, end=12.):
    kw = dict(dt=.5, end=end, **m.CLOCKS['early'])
    kw['activate'] = 9.
    model = m.ClusterCavity(rm.params(1316, **kw), **arm)
    return model, model.run(), kw


def test_base_is_the_radial_polar_model_and_rules_act_with_bodies():
    model, b, kw = short(m.ARMS['base'], end=10.)
    ref = od.OrientedCavity(rm.params(1316, **kw), beta=od.RADIAL, inherit=True, k=m.ARMS['base']['k'])
    a = ref.run()
    for x, y in zip(a['snapshots'], b['snapshots']):
        assert x['addresses'] == y['addresses'] and x['labels'] == y['labels'] and x['inner'] == y['inner']
        assert np.array_equal(np.array(x['state']), np.array(y['state'])) and x['water'] == y['water']
    assert model.applied == 0
    relax = pb.relax_enclosed
    model, b, _ = short(m.ARMS['free3_coh'], end=12.)
    assert pb.relax_enclosed is relax and model.applied > 0 and len(model.axis_log) == 24


def run(inner=(11, 8, 5, 1, 0), high=32, cos=-1., depth=.3, status=(), water=600.):
    n = 64
    cell = lambda t, k: dict(t=t, addresses=[str(i) for i in range(n)], labels=[1] * high + [-1] * (n - high),
                             inner=[True] * k + [False] * (n - k), polarity=[1.] * n)
    return dict(reached=m.END, planned_end=m.END, status=list(status), envelope_vol_error=0., surface_area_max=0., opened=[9.3],
                ledger=dict(influx=10., efflux=0., residual_abs=0.), rejected_steps=0, polarity_aligned=True, divisions=[], axes=[], state_steps=5,
                cells=[cell(t, k) for t, k in zip(m.MARKS, inner)],
                history=[dict(t=t, counts=[high, n - high, 0], inner=k, cells=32 if t == m.T32 else n, water_pl=water, share=1., seal=1.,
                              apolar=4, apolar_outer=1) for t, k in zip(m.MARKS, inner)],
                cavity=[dict(t=m.END, bodies=1, depth=depth, near_um=5., far_um=30., radius_um=50., inner_side_cos=cos, inner_cells=2,
                             outer_cells=60, roundness=.9)])


def table(**by_arm):
    return {m.key(j): run(**by_arm.get(j['arm'], {})) for j in m.jobs()}


def old():
    return {k: run() for k in m.SEEDS}


def test_scorer_on_made_up_tables():
    keep = (11, 11, 12, 12, 12)
    s = m.score(table(free3=dict(inner=keep), free3_coh=dict(inner=keep), free5_coh=dict(inner=keep)), old=old())
    assert s['outcomes'] == dict(C1=True, C2=True, C3=True, C4=True, C5=False, C6=True, C7=True, C8=True, C9=True, C10=True, C11=True, C12=False)
    assert s['stats']['free3-early']['lining_end'] == [[2, 12]] * 5
    t = table(base=dict(high=30), free15=dict(inner=keep, depth=.1), free3_coh=dict(inner=keep, cos=.2, high=40), free5_coh=dict(inner=keep, depth=.1))
    t['free3', 'early', 1312]['status'] = ['event limit']
    assert m.score(t, old=old())['outcomes'] == dict(C1=False, C2=False, C3=False, C4=False, C5=True, C6=True, C7=False, C8=True, C9=False,
                                                     C10=True, C11=False, C12=True)


def test_design():
    assert len(m.jobs()) == 30 and set(m.FORECASTS) == {f'C{i}' for i in range(1, 13)} and m.ARMS['base'] == dict(k=m.pi.K, m=0., c=0.)
