"""sealed-outer-layer-v1: without the seal the arm is the radial_polar model; the seal acts once bodies exist and leaves
the model's relaxation in place; scorer (no outcome)."""
import numpy as np

from benchmarks import sealed_outer_layer as m
from benchmarks import oriented_division as od
from benchmarks import polar_inheritance as pi
from embryo import pocket_body as pb
from embryo import reference_model as rm


def short(end, **arm):
    kw = dict(dt=.5, end=end, **m.CLOCKS['early'])
    kw['activate'] = 9.
    model = m.SealedCavity(rm.params(1316, **kw), **arm)
    return model, model.run(), kw


def test_unsealed_is_the_radial_polar_model():
    model, b, kw = short(10., beta=od.RADIAL, c=0., seal=False)
    a = od.OrientedCavity(rm.params(1316, **kw), beta=od.RADIAL, inherit=True, k=pi.K).run()
    for x, y in zip(a['snapshots'], b['snapshots']):
        assert x['addresses'] == y['addresses'] and x['labels'] == y['labels'] and x['inner'] == y['inner']
        assert np.array_equal(np.array(x['state']), np.array(y['state'])) and x['water'] == y['water']
    assert model.seal_steps == 0 and model.cohesion_steps == 0


def test_seal_acts_with_bodies_and_restores_the_model():
    relax = pb.relax_enclosed
    model, b, _ = short(11., beta=od.RADIAL, c=.5, seal=True)
    assert pb.relax_enclosed is relax
    assert model.seal_steps > 0 and model.cohesion_steps > 0 and len(model.axis_log) == 24
    assert model.addr == b['snapshots'][-1]['addresses']
    assert all(model.is_sealed(a + '0') for a in model.sealed)                  # descendants are sealed


def run(inner=(11, 8, 5, 1, 0), high=32, cos=-1., depth=.3, status=(), water=600., lin=2):
    n = 64
    cell = lambda t, k: dict(t=t, addresses=[str(i) for i in range(n)], labels=[1] * high + [-1] * (n - high),
                             inner=[True] * k + [False] * (n - k), polarity=[1.] * n)
    return dict(reached=m.END, planned_end=m.END, status=list(status), envelope_vol_error=0., surface_area_max=0., opened=[9.3],
                ledger=dict(influx=10., efflux=0., residual_abs=0.), rejected_steps=0, polarity_aligned=True, divisions=[], axes=[],
                seal_steps=5, seal_nudges=1, seal_rejects=1, breach_steps=0, breach_max=0, sealed_end=10,
                cells=[cell(t, k) for t, k in zip(m.MARKS, inner)],
                history=[dict(t=t, counts=[high, n - high, 0], inner=k, cells=32 if t == m.T32 else n, water_pl=water, share=1., seal=1.,
                              apolar=4, apolar_outer=1) for t, k in zip(m.MARKS, inner)],
                cavity=[dict(t=m.END, bodies=1, depth=depth, near_um=5., far_um=30., radius_um=50., inner_side_cos=cos, inner_cells=lin,
                             outer_cells=60, roundness=.9)])


def table(**by_arm):
    return {m.key(j): run(**by_arm.get('-'.join((j['arm'], j['clock'])), {})) for j in m.jobs()}


def old():
    return dict(early={k: run() for k in m.SEEDS}, supply={k: run() for k in m.SEEDS})


def test_scorer_on_made_up_tables():
    keep = (11, 11, 12, 12, 12)
    t = table(**{p: dict(inner=keep) for p in ('seal-early', 'seal_coh-early', 'seal_plain-early', 'seal-supply')})
    s = m.score(t, old=old())
    assert s['outcomes'] == dict(S1=True, S2=True, S3=True, S4=True, S5=True, S6=True, S7=True, S8=True, S9=True, S10=True, S11=False,
                                 S12=True, S13=True)
    assert s['stats']['seal-early']['lining_end'] == [2] * 5 and s['stats']['comparison']['early']['inner_end'] == [0] * 5
    t = table(**{'seal-early': dict(inner=keep, high=5, water=700., depth=.1, cos=.2, lin=12), 'seal_coh-early': dict(inner=keep)})
    t['seal', 'supply', 1312]['status'] = ['event limit']
    assert m.score(t, old=old())['outcomes'] == dict(S1=False, S2=True, S3=False, S4=False, S5=True, S6=False, S7=False, S8=False, S9=False,
                                                     S10=False, S11=True, S12=False, S13=True)


def test_design():
    assert len(m.jobs()) == 20 and set(m.FORECASTS) == {f'S{i}' for i in range(1, 14)}
    assert m.ARMS['seal'] == dict(beta=od.RADIAL, c=0.) and m.ARMS['seal_plain']['beta'] == 0.
