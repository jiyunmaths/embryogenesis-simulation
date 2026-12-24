"""inner-retention-volume-v1: arm validation; the capacity factor (rate, hold trigger); the lineage share kept and the
equal-volume readings on made-up records; in a short CPU run with the pump switched on early, `grow` equals the
stage-1 chassis exactly, a hold gives a water plateau and half the rate gives less water; the scorer on made-up
tables (no outcome)."""
import copy

import numpy as np
import pytest

from benchmarks import inner_retention_volume as m
from benchmarks import trophectoderm_layer as tl
from embryo import reference_model as rm


def test_arms_and_validation():
    assert len(m.jobs()) == 30 and set(m.ARMS) == {'grow', 'hold50', 'hold150', 'hold270', 'half', 'grow128'}
    assert m.ARMS['grow'] == {} and m.ARMS['hold150'] == dict(hold=150.) and m.ARMS['grow128'] == dict(rounds=1)
    for bad in (dict(rate=0.), dict(rate=1.5), dict(hold=0.)):
        with pytest.raises(ValueError):
            m.RetentionCavity(rm.params(1316, dt=.5, end=10.), **bad)


def test_capacity_factor():
    full = m.RetentionCavity(rm.params(1316, dt=.5, end=10., **m.SETTINGS))
    native = full.pump_capacity()
    half = m.RetentionCavity(rm.params(1316, dt=.5, end=10., **m.SETTINGS), rate=.5)
    held = m.RetentionCavity(rm.params(1316, dt=.5, end=10., **m.SETTINGS), hold=50.)
    for s in (100., 1800., 7200.):
        assert half.pump_capacity()(s) == .5 * native(s) and held.pump_capacity()(s) == native(s)
    held.held_from = 20.
    assert held.factor() == 0. and held.pump_capacity()(7200.) == 0. and native(7200.) > 0.
    with pytest.raises(ValueError):
        m.RetentionCavity(rm.params(1316, dt=.5, end=10.), rate=.5).pump_capacity()         # no finite capacity to cut


def test_lineage_share_and_volume_readings():
    r = dict(layer_steps=[dict(t=1., addresses=['00', '01', '10', '11'], inner='1100'),
                          dict(t=2., addresses=['000', '001', '01', '10', '11'], inner='10010'),
                          dict(t=3., addresses=['000', '001', '01', '10', '11'], inner='00000')],
             history=[dict(t=1., inner=2, water_pl=5., cells=4), dict(t=2., inner=2, water_pl=12., cells=5),
                      dict(t=3., inner=0, water_pl=160., cells=5)])
    assert m.kept(r, 1., 2.) == (.25, 2)                          # 00 -> one of two daughters inner; 01 -> out
    assert m.kept(r, 1., 3.) == (0., 2) and m.kept(r, 3., 3.) == (None, 0) and m.kept(r, 1., 9.) == (None, 0)
    assert m.time_at_volume(r, 10.) == 2. and m.inner_at_volume(r, 150.) == 0 and m.inner_at_volume(r, 300.) is None
    assert m.kept_at_volume(r, 150.) == 0. and m.kept_at_volume(r, 300.) is None


def kw():
    return dict(dt=.5, end=9., **m.SETTINGS, activate=7.)


def test_short_runs():
    chassis = tl.LayerCavity(rm.params(1316, **kw()), beta=m.CH['beta'], inherit=m.CH['inherit'], k=m.CH['k']).run()
    made = {}
    for arm, settings in (('grow', {}), ('hold', dict(hold=4.)), ('half', dict(rate=.5))):
        model = m.RetentionCavity(rm.params(1316, **kw()), beta=m.CH['beta'], inherit=m.CH['inherit'], k=m.CH['k'], **settings)
        out = model.run()
        unit = model.p.water_pl
        made[arm] = [s['water'] * unit for s in out['snapshots']], model
        assert len(model.shell) == len(model.lens_trace) > 0 and any(s['body'] for s in model.shell), arm
        rows = [s for s in model.shell if s['body']]
        assert all(s['thickness_min_um'] <= s['thickness_low_um'] <= s['thickness_median_um'] and s['pressure_pa'] > 0. for s in rows), arm
        assert all(30. < s['radius_um'] < 60. and 1. < s['thickness_median_um'] < 40. for s in rows), arm
        assert all(0 <= s['icm_exposed'] <= s['icm'] and 0. <= s['icm_surface_share'] <= 1. for s in rows), arm
        assert all(s['icm_free_share'] is None or 0. <= s['icm_free_share'] <= 1. for s in rows), arm
        assert all(s['icm_lining_share'] is None or 0. <= s['icm_lining_share'] <= 1. + 1e-12 for s in rows), arm
        assert all(s['icm_side_cos'] is None or -1. - 1e-9 <= s['icm_side_cos'] <= 1. + 1e-9 for s in rows), arm
        if arm == 'grow':
            assert model.held_from is None and model.held_steps == 0
            for x, y in zip(chassis['snapshots'], out['snapshots']):
                assert x['addresses'] == y['addresses'] and x['labels'] == y['labels'] and x['inner'] == y['inner']
                assert x['water'] == y['water'] and np.array_equal(np.array(x['state']), np.array(y['state']))
        summary = m.summarize(dict(arm=arm, clock=m.CLOCK, seed=1316), out, model, None, 'cpu', marks=(7., 9.))
        assert summary['water_steps'] == len(summary['shell']) and summary['layer_aligned'] and summary['step'] == .5
    grow, hold, half = (made[a][0] for a in ('grow', 'hold', 'half'))
    model = made['hold'][1]
    assert model.held_from is not None and model.held_steps > 0
    after = [w for w, s in zip(hold, chassis['snapshots']) if s['t'] > model.held_from + 1e-9]
    assert len(after) >= 1 and max(after) - min(after) < 1e-6 and 4. <= after[0] < grow[-1]          # a plateau below the control
    assert 0. < half[-1] < grow[-1]


# ----------------------------------------------------------------------------- the scorer on made-up tables
def made_run(arm, seed, *, inner_end=3, inner_150=16, inner_270=11, in_start=20, water=450., labels=None, held=None, cells=64):
    marks = m.MARKS
    adr = [format(i, '06b') for i in range(64)]
    lab = labels or [1] * 32 + [-1] * 32
    flags = lambda n: '1' * n + '0' * (64 - n)
    times = [(18.5, in_start, 12.), (24., inner_150, 155.), (28.125, inner_270, 271.), (34.5, inner_end, water)]
    if held:
        times = [(18.5, in_start, 12.), (24., inner_150, held), (28.125, inner_270, held), (34.5, inner_end, held)]
    return dict(job=dict(arm=arm, clock=m.CLOCK, seed=seed), reached=m.END, planned_end=m.END, status=[], surface_area_max=0.,
                ledger=dict(influx=1., efflux=0., residual_abs=0.), envelope_vol_error=0., layer_aligned=True, water_steps=2,
                shell=[dict(t=24., body=True), dict(t=34.5, body=True)], hold=m.ARMS[arm].get('hold'), held_from=24. if held else None,
                history=[dict(t=t, inner=n, water_pl=w, cells=cells) for t, n, w in times],
                layer_steps=[dict(t=t, addresses=adr, inner=flags(n)) for t, n, w in times],
                cells=[dict(t=t, addresses=adr, labels=lab, inner=[True] * 3 + [False] * 61) for t in marks])


def table(change=None):
    out = {}
    for a in m.ARMS:
        for k in m.SEEDS:
            kw_ = dict(held=m.ARMS[a]['hold']) if m.ARMS[a].get('hold') else {}
            kw_.update((change or (lambda a, k: {}))(a, k))
            out[a, m.CLOCK, k] = made_run(a, k, **kw_)
    return out


def test_scorer_nothing_differs():
    t = table()
    old = {k: copy.deepcopy(t['grow', m.CLOCK, k]) for k in m.SEEDS}
    got = m.score(t, old=old)
    # every arm ends with 3 inner cells of 20; kept at hold: 3/16; 150 pL: half equals grow at the same volume (16) and time (16): a tie
    assert got['outcomes'] == dict(N1=True, N2=True, N3=False, N4=False, N5=False, N6=False, N7=False, N8=False, N9=False, N10=True,
                                   N11=False)
    assert got['stats']['hold150']['inner_at_hold'] == [16] * 5 and got['stats']['hold150']['kept_hold'] == [3 / 16] * 5


def test_scorer_volume_decides():
    flip = [-1] * 32 + [1] * 32

    def change(a, k):
        if a in ('hold150', 'hold150_fine'):
            return dict(inner_end=14, inner_270=15, labels=flip if (a == 'hold150' and k < 1313) else None)
        if a == 'hold50':
            return dict(inner_end=18, inner_150=19, inner_270=18)
        if a == 'hold270':
            return dict(inner_end=9)
        if a == 'half':
            return dict(inner_150=20, inner_270=15, water=230.)       # reaches 150 pL at t = 28.125 with 15 inner
        if a == 'grow128':
            return dict(inner_end=14, inner_270=16, cells=128)
        if a == 'grow_fine':
            return dict(inner_270=6)
        return {}
    t = table(change)
    for k in m.SEEDS:                                                # the half arm fills more slowly
        h = t['half', m.CLOCK, k]['history']
        h[1]['water_pl'], h[2]['water_pl'] = 80., 155.
    old = {k: copy.deepcopy(t['grow', m.CLOCK, k]) for k in m.SEEDS}
    old[1311]['cells'][0]['labels'] = flip
    got = m.score(t, old=old)['outcomes']
    # N7: half has 15 at 150 pL (t 28.125); grow had 16 at 150 pL and 11 at t 28.125 -> closer to the volume match
    assert got == dict(N1=True, N2=False, N3=True, N4=True, N5=True, N6=True, N7=True, N8=True, N9=True, N10=False, N11=True)
