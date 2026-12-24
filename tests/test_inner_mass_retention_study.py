"""inner-mass-retention-v1: arms reach the model as designed; the scorer on made-up tables (no outcome)."""
from benchmarks import inner_mass_retention as m
from benchmarks import oriented_division as od
from embryo import reference_model as rm


def test_arms_reach_the_model():
    for arm, want in dict(radial=(1., 1.), face15=(1.5, 1.), face2=(2., 1.), cohesion=(1., .5), face2_cohesion=(2., .5)).items():
        p = rm.params(1316, dt=.5, end=m.END, **{**m.CLOCKS['early'], **m.ARMS[arm]})
        assert (p.body_outer_face, p.body_inner_cohesion) == want
    model = od.OrientedCavity(rm.params(1316, dt=.5, end=m.END), **m.RADIAL)
    assert model.beta == od.RADIAL and not model.inherit and model.k == 0.


def run(inner=(11, 8, 5, 1, 0), high=32, cos=-1., depth=.3, status=(), water=600.):
    n = 64
    cell = lambda t, k: dict(t=t, addresses=[str(i) for i in range(n)], labels=[1] * high + [-1] * (n - high),
                             inner=[True] * k + [False] * (n - k), polarity=[1.] * n)
    return dict(reached=m.END, planned_end=m.END, status=list(status), envelope_vol_error=0., surface_area_max=0., opened=[9.3],
                ledger=dict(influx=10., efflux=0., residual_abs=0.), rejected_steps=0, polarity_aligned=True, divisions=[], axes=[],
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
    s = m.score(table(face2=dict(inner=keep, water=500.), face2_cohesion=dict(inner=(11, 11, 12, 12, 13))), old=old())
    assert s['outcomes'] == dict(S1=True, S2=True, S3=True, S4=True, S5=False, S6=False, S7=True, S8=True, S9=True, S10=False, S11=True, S12=False)
    assert s['stats']['face2-early']['inner_end'] == [12] * 5 and s['stats']['face2-early']['inner_high_end'] == [[12, 12]] * 5
    t = table(radial=dict(high=30), face15=dict(inner=keep, cos=.2), cohesion=dict(inner=keep, depth=.1), face2=dict(high=40, water=560.))
    t['face2', 'supply', 1312]['status'] = ['event limit']
    assert m.score(t, old=old())['outcomes'] == dict(S1=False, S2=False, S3=False, S4=False, S5=True, S6=True, S7=False, S8=False, S9=False,
                                                     S10=True, S11=False, S12=True)


def test_design():
    assert len(m.jobs()) == 30 and set(m.FORECASTS) == {f'S{i}' for i in range(1, 13)} and m.ARMS['radial'] == {}
