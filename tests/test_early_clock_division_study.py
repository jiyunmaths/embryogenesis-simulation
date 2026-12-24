"""early-clock-division-v1: arm validation; the radial rounds; the readings (first step at a cell number, ICM-class
count, lineage label changes) on made-up records; in a short CPU run with the pump on early, the chassis rounds
reproduce the stage-1 chassis exactly and the 32 -> 64 round is made radial only when asked; the scorer on made-up
tables (no outcome)."""
import copy

import numpy as np
import pytest

from benchmarks import early_clock_division as m
from benchmarks import oriented_division as od
from benchmarks import trophectoderm_layer as tl
from embryo import reference_model as rm


def test_arms_and_validation():
    assert len(m.jobs()) == 25 and list(m.ARMS) == ['early', 'early128', 'half128', 'r5_128', 'r5_half128']
    assert m.ARMS['early'] == {} and m.ARMS['half128'] == dict(rounds=1, rate=.5) and m.R5 == (3, 4, 5)
    assert m.ARMS['r5_half128'] == dict(rounds=1, rate=.5, radial=(3, 4, 5)) and m.CLOCK == 'early' and m.SETTINGS['activate'] == 9.125
    for bad in ((), (3, 5), (4, 3), (3, 4, 4), (5,)):
        with pytest.raises(ValueError):
            m.DivisionCavity(rm.params(1316, dt=.5, end=10., **m.SETTINGS), radial=bad)
    with pytest.raises(ValueError):
        m.DivisionCavity(rm.params(1316, dt=.5, end=10., **m.SETTINGS), rate=0.)
    a = m.DivisionCavity(rm.params(1316, dt=.5, end=10., **m.SETTINGS))
    b = m.DivisionCavity(rm.params(1316, dt=.5, end=10., **m.SETTINGS), radial=m.R5, rate=.5)
    assert a.rounds == tuple(od.ROUNDS) and b.rounds == (3, 4, 5) and b.rate == .5 and a.hold is None
    native = a.pump_capacity()
    assert b.pump_capacity()(7200.) == .5 * native(7200.) > 0.


def test_readings():
    r = dict(history=[dict(t=1., cells=32, inner=9, water_pl=0.), dict(t=2., cells=64, inner=5, water_pl=20.), dict(t=3., cells=64, inner=4, water_pl=30.)],
             layer_history=[dict(t=1., icm_in=2, icm_out=1), dict(t=2., icm_in=4, icm_out=3)], cavity=[dict(t=3., depth=.2), dict(t=m.END, depth=.3)])
    assert m.time_at_cells(r, 64) == 2. and m.time_at_cells(r, 128) is None and m.icm_class(r, 2.) == 7 and m.icm_class(r, 3.) is None
    assert m.depth(r) == .3 and m.depth(dict(cavity=[])) is None
    adr6 = [format(i, '06b') for i in range(64)]
    adr7 = [a + d for a in adr6 for d in '01']
    lab = [1] * 32 + [-1] * 32
    small = dict(cells=[dict(t=m.END, addresses=adr6, labels=lab)])
    big = dict(cells=[dict(t=m.END, addresses=adr7, labels=[x for x in lab for _ in '01'])])
    assert m.lineage_changes(small, big) == 0
    big['cells'][0]['labels'][0] = -1                           # one daughter of lineage 000000
    big['cells'][0]['labels'][126:128] = [1, 1]                 # both daughters of lineage 111111
    assert m.lineage_changes(small, big) == 2
    assert m.lineage_changes(small, small) is None and m.lineage_changes(big, big) is None


def kw(end):
    return dict(dt=.5, end=end, **{**m.SETTINGS, 'activate': 7.})


def test_short_runs():
    ch = m.CH
    chassis = tl.LayerCavity(rm.params(1316, **kw(9.)), beta=ch['beta'], inherit=ch['inherit'], k=ch['k']).run()
    model = m.DivisionCavity(rm.params(1316, **kw(9.)), beta=ch['beta'], inherit=ch['inherit'], k=ch['k'])
    out = model.run()
    for x, y in zip(chassis['snapshots'], out['snapshots']):
        assert x['addresses'] == y['addresses'] and x['labels'] == y['labels'] and x['inner'] == y['inner']
        assert x['water'] == y['water'] and np.array_equal(np.array(x['state']), np.array(y['state']))
    assert len(model.shell) == len(model.lens_trace) > 0 and all(len(a['mother']) in (3, 4) for a in model.axis_log)
    summary = m.summarize(dict(arm='early', clock=m.CLOCK, seed=1316), out, model, None, 'cpu', marks=(7., 9.))
    assert summary['radial'] == [3, 4] and summary['activate'] == 7. and summary['rate'] == 1. and summary['rounds'] == 0
    assert summary['water_steps'] == len(summary['shell']) and summary['layer_aligned']
    # the 32 -> 64 round: radial only when asked (the run reaches its first divisions)
    made = {}
    for name, radial in (('model', od.ROUNDS), ('r5', m.R5)):
        model = m.DivisionCavity(rm.params(1316, **kw(11.)), beta=ch['beta'], inherit=ch['inherit'], k=ch['k'], radial=radial)
        made[name] = model.run(), model
    fifth = lambda model: [a for a in model.axis_log if len(a['mother']) == 5]
    assert len(made['model'][0]['snapshots'][-1]['addresses']) > 32, 'the short run does not reach the 32 -> 64 round'
    assert not fifth(made['model'][1]) and fifth(made['r5'][1]) and all(a['cos'] > .99 for a in fifth(made['r5'][1]))
    assert [a for a in made['model'][1].axis_log] == [a for a in made['r5'][1].axis_log if len(a['mother']) != 5]


# ----------------------------------------------------------------------------- the scorer on made-up tables
def made_run(arm, seed, *, n128=6, n_end=2, n270=10, icm=4, side=-.9, nanog=4, labels=None):
    big = bool(m.ARMS[arm].get('rounds'))
    n = 128 if big else 64
    adr = [format(i, '07b' if big else '06b') for i in range(n)]
    lab = labels or [x for x in [1] * 32 + [-1] * 32 for _ in range(2 if big else 1)]
    lab = list(lab)
    lab[:icm] = [1] * min(nanog, icm) + [-1] * max(icm - nanog, 0)       # the ICM-class cells are the first `icm`
    flags = lambda k: '1' * k + '0' * (n - k)
    rows = [(9.125, 10, 0.), (10., 10, 12.), (20., 9, 160.), (24.5, n128, 200.), (28.125, n270, 275.), (34.5, n_end, 420.)]
    return dict(job=dict(arm=arm, clock=m.CLOCK, seed=seed), reached=m.END, planned_end=m.END, status=[], surface_area_max=0.,
                ledger=dict(influx=1., efflux=0., residual_abs=0.), envelope_vol_error=0., layer_aligned=True, water_steps=6, hold=None, held_from=None,
                shell=[dict(t=t, body=w > 0., pressure_pa=100., icm_side_cos=side, icm_exposed=1, thickness_low_um=5.) for t, k, w in rows],
                history=[dict(t=t, inner=k, water_pl=w, cells=n if t >= 24. else 64 if t >= 20. else 32) for t, k, w in rows],
                layer_steps=[dict(t=t, addresses=adr, inner=flags(k)) for t, k, w in rows],
                layer_history=[dict(t=t, icm_in=min(k, icm), icm_out=max(icm - k, 0)) for t, k, w in rows],
                layer_cells=[dict(t=m.END, addresses=adr, inner=[i < n_end for i in range(n)], labels=lab,
                                  u=[0. if i < icm else .9 for i in range(n)], v=[.9 if i < icm else 0. for i in range(n)], y=[0.] * n)],
                cavity=[dict(t=m.END, depth=.2)], cells=[dict(t=t, addresses=adr, labels=lab, inner=[i < 3 for i in range(n)]) for t in m.MARKS])


def table(change=None):
    return {(a, m.CLOCK, k): made_run(a, k, **(change or (lambda a, k: {}))(a, k)) for a in m.ARMS for k in m.SEEDS}


def late(n270=30):
    return {k: dict(reached=m.END, planned_end=m.END, history=[dict(t=20., inner=33, water_pl=50., cells=128), dict(t=28., inner=n270, water_pl=271., cells=128)])
            for k in m.SEEDS}


def test_scorer_no_mass():
    t = table()
    got = m.score(t, old={k: copy.deepcopy(t['early', m.CLOCK, k]) for k in m.SEEDS}, late=late())
    assert got['outcomes'] == dict(D1=True, D2=True, D3=False, D4=False, D5=False, D6=True, D7=False, D8=False, D9=False, D10=False,
                                   D11=False, D12=False, D13=True)
    s = got['stats']
    assert s['half128']['late_clock_270'] == [dict(early=10, late=30)] * 5 and s['early128']['lineage_changes'] == [0] * 5
    assert [x['inner'] for x in s['early128']['at_128']] == [6] * 5 and [x['cells'] for x in s['early128']['at_128']] == [128] * 5
    assert [x['t'] for x in s['early128']['at_volume']['270']] == [28.125] * 5 and s['early']['at_128'] == [None] * 5
    assert got['scored'] == 13 and s['early128']['end'][0]['kept'] == .2          # 10 inner at 10 pL, 2 of them inner at the end


def test_scorer_mass_kept():
    flip = [x for x in [-1] * 32 + [1] * 32 for _ in range(2)]

    def change(a, k):
        if a == 'early128':
            return dict(n128=9, n_end=8, labels=flip if k < 1313 else None)
        if a == 'half128':
            return dict(n_end=14, n270=31)
        if a == 'r5_128':
            return dict(n128=14, n_end=9)
        if a == 'r5_half128':
            return dict(n_end=20, icm=24, nanog=12, side=-.8 if k != 1315 else .3)
        return {}
    t = table(change)
    old = {k: copy.deepcopy(t['early', m.CLOCK, k]) for k in m.SEEDS}
    old[1311]['cells'][2]['inner'] = [False] * 64
    got = m.score(t, old=old, late=late())
    # D6: 31 inner at 270 pL against 30 on the late clock (not fewer); D13: two histories with flipped labels
    assert got['outcomes'] == dict(D1=True, D2=False, D3=True, D4=True, D5=True, D6=False, D7=True, D8=True, D9=True, D10=True,
                                   D11=True, D12=True, D13=False)
    t['r5_half128', m.CLOCK, 1314]['shell'][-1]['icm_side_cos'] = None
    t['early128', m.CLOCK, 1311]['status'] = ['warning']
    del t['r5_128', m.CLOCK, 1312]
    got = m.score(t, old=old, late=late())['outcomes']
    assert got['D11'] is False and got['D1'] is False and got['D8'] is None and got['D9'] is None and got['D10'] is True
