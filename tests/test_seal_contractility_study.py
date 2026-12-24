"""seal-contractility-v1: m = 0 is the sealed arm of sealed-outer-layer-v1; the contractility acts once bodies exist and
leaves the model's relaxation in place; scorer on made-up tables (no outcome)."""
import numpy as np

from benchmarks import seal_contractility as m
from benchmarks import sealed_outer_layer as sol
from benchmarks import oriented_division as od
from embryo import pocket_body as pb
from embryo import reference_model as rm


def params(end):
    kw = dict(dt=.5, end=end, **m.CLOCKS['early'])
    kw['activate'] = 9.
    return rm.params(1316, **kw)


def test_zero_contractility_is_the_sealed_arm():
    a = sol.SealedCavity(params(10.5), beta=od.RADIAL, c=0., seal=True).run()
    model = m.ContractileSealedCavity(params(10.5), m=0.)
    b = model.run()
    for x, y in zip(a['snapshots'], b['snapshots']):
        assert x['addresses'] == y['addresses'] and x['labels'] == y['labels'] and x['inner'] == y['inner']
        assert np.array_equal(np.array(x['state']), np.array(y['state'])) and x['water'] == y['water']
    assert model.contract_steps == 0 and model.seal_steps > 0


def test_contractility_acts_with_bodies_and_restores_the_model():
    relax = pb.relax_enclosed
    model = m.ContractileSealedCavity(params(11.), m=1.)
    model.run()
    assert pb.relax_enclosed is relax
    assert model.contract_steps > 0 and model.seal_steps > 0 and len(model.axis_log) == 24


def run(inner=(11, 8, 5, 1, 0), high=32, cos=-1., depth=.3, status=(), water=600., lin=2, outer=60):
    n = 64
    cell = lambda t, k: dict(t=t, addresses=[str(i) for i in range(n)], labels=[1] * high + [-1] * (n - high),
                             inner=[True] * k + [False] * (n - k), polarity=[1.] * n)
    return dict(reached=m.END, planned_end=m.END, status=list(status), envelope_vol_error=0., surface_area_max=0., opened=[9.3],
                ledger=dict(influx=10., efflux=0., residual_abs=0.), rejected_steps=0, polarity_aligned=True, divisions=[], axes=[],
                seal_steps=5, seal_nudges=1, seal_rejects=1, breach_steps=0, breach_max=0, sealed_end=10, contract_steps=5,
                inner_area_fraction_end=.5, cells=[cell(t, k) for t, k in zip(m.MARKS, inner)],
                history=[dict(t=t, counts=[high, n - high, 0], inner=k, cells=32 if t == m.T32 else n, water_pl=water, share=1., seal=1.,
                              apolar=4, apolar_outer=1) for t, k in zip(m.MARKS, inner)],
                cavity=[dict(t=m.END, bodies=1, depth=depth, near_um=5., far_um=30., radius_um=50., inner_side_cos=cos, inner_cells=lin,
                             outer_cells=outer, roundness=.9)])


def table(**by_pair):
    return {m.key(j): run(**by_pair.get('-'.join((j['arm'], j['clock'])), {})) for j in m.jobs()}


def old():
    o = dict(inner=(11, 16, 22, 22, 22), depth=.07, lin=22, outer=20, water=300.)
    return {c: {k: run(**o) for k in m.SEEDS} for c in m.CLOCKS}


def test_scorer_on_made_up_tables():
    kept = dict(inner=(11, 16, 22, 22, 20), lin=5, outer=40, water=500.)
    t = table(**{'sc15-early': dict(kept, depth=.2), 'sc2-early': dict(kept, depth=.3), 'sc3-early': dict(kept, depth=.4),
                 'sc2-supply': dict(kept, depth=.3)})
    s = m.score(t, old=old())
    assert all(s['outcomes'].values()) and s['scored'] == 13
    assert s['stats']['sc2-early']['face_share_end'] == [5 / 45] * 5 and s['stats']['comparison']['early']['inner_end'] == [22] * 5
    lined = dict(inner=(11, 16, 22, 22, 22), lin=22, outer=20, water=280., high=40)
    t = table(**{'sc15-early': dict(lined, depth=.1), 'sc2-early': dict(lined, depth=.05), 'sc3-early': dict(lined, depth=.02)})
    t['sc3', 'early', 1312]['status'] = ['event limit']
    assert m.score(t, old=old())['outcomes'] == dict(C1=False, C2=True, C3=False, C4=False, C5=False, C6=False, C7=False, C8=False,
                                                     C9=False, C10=False, C11=False, C12=False, C13=False)


def test_design():
    assert len(m.jobs()) == 20 and set(m.FORECASTS) == {f'C{i}' for i in range(1, 14)}
    assert [m.ARMS[a]['m'] for a in ('sc15', 'sc2', 'sc3')] == [.5, 1., 2.]
