"""Scorer of inner-cells-v1 on made-up tables (no outcome of the study)."""
from benchmarks import inner_cells as m


def run(inner_end=0, inner_mid=5, high=32, water=600., cos=-1., depth=.3, status=()):
    n = 64
    cell = lambda t, k: dict(t=t, addresses=[str(i) for i in range(n)], labels=[1] * high + [-1] * (n - high), inner=[True] * k + [False] * (n - k))
    return dict(reached=m.END, planned_end=m.END, status=list(status), envelope_vol_error=0., surface_area_max=0., opened=[9.2],
                ledger=dict(influx=10., efflux=0., residual_abs=0.), rejected_steps=0,
                cells=[cell(m.MID, inner_mid), cell(m.END, inner_end)],
                history=[dict(t=t, counts=[high, n - high, 0], inner=k, cells=n, water_pl=w, share=1.)
                         for t, k, w in ((m.MID, inner_mid, water * .8), (m.END, inner_end, water))],
                cavity=[dict(t=m.END, bodies=1, depth=depth, near_um=5., far_um=30., radius_um=50., inner_side_cos=cos, inner_cells=2,
                             outer_cells=60, roundness=.9)])


def table(**by_arm):
    return {m.key(j): run(**by_arm.get(j['arm'], {})) for j in m.jobs()}


def old(inner_end=2):
    return {(c, k): run(inner_end=inner_end) for c in m.CLOCKS for k in m.SEEDS}


def test_scorer_on_made_up_tables():
    s = m.score(table(cohesion=dict(inner_end=9), face_high=dict(inner_end=8)), old=old())
    o = s['outcomes']
    # cohesion 9 and face_high 8 inner at the end, opposite an off-centre cavity: kept, a mass, one-sided; face_low 0 <= base 2
    assert o == dict(I1=True, I2=True, I3=True, I4=True, I5=True, I6=True, I7=True, I8=False, I9=True, I10=True)
    assert s['stats']['cohesion-early']['one_sided'] == [True] * 5 and s['held'] == sum((p >= .5) == o[k] for k, p in m.FORECASTS.items())
    t = table(cohesion=dict(inner_end=12, cos=.5), face_low=dict(inner_end=4, high=40, water=700.))
    t['face_high', 'supply', 1311]['status'] = ['event limit']
    o = m.score(t, old=old())['outcomes']
    # nothing one-sided (cosine .5, or no mass); 12 reaches the early ceiling; face_low above base, 8 fates off, water 17% off
    assert o == dict(I1=False, I2=True, I3=True, I4=False, I5=False, I6=False, I7=False, I8=True, I9=False, I10=False)


def test_unfinished_arm_is_not_scored():
    t = table()
    del t['cohesion', 'early', 1313]
    o = m.score(t, old=old())['outcomes']
    assert o['I2'] is None and o['I7'] is None and o['I8'] is None and o['I1'] is False and o['I3'] is False


def test_design():
    assert len(m.jobs()) == 30 and set(m.CLOCKS) == {'early', 'supply'} and m.CLOCKS['early']['activate'] == 9.125
    assert all(len(v) == 1 for v in m.ARMS.values())
