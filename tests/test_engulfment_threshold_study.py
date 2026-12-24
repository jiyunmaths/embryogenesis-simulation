"""engulfment-threshold-v1: the arms and the threshold; the lock on one made-up step (it caps ICM-class polarity in
place and leaves the other cells alone); in short CPU runs, both changes off reproduce the control's class exactly
and a lock on every cell holds polarity at zero through the model's own loop; the readings and the scorer on
made-up tables (no outcome)."""
import copy

import numpy as np
import pytest

from benchmarks import engulfment_threshold as m
from benchmarks import early_clock_division as ecd
from benchmarks import trophectoderm_layer as tl
from benchmarks import blastocyst_dividing_zygote_cavitation as ref
from embryo import reference_model as rm


def kw(end):
    return dict(dt=.5, end=end, **{**m.SETTINGS, 'activate': 7.})


def test_arms_and_threshold():
    assert len(m.jobs()) == 25 and list(m.ARMS) == ['k10', 'k15', 'lock', 'lock_k10', 'lock_k15']
    assert m.ARMS['lock'] == dict(k=m.K0, lock=True) and m.ARMS['k15'] == dict(k=1.5) and m.ARMS['lock_k10'] == dict(k=1., lock=True)
    assert abs(m.K_THRESHOLD - .85) < 1e-12 and m.K0 < m.K_THRESHOLD < 1. and m.CLOCK == 'early' and m.SETTINGS['activate'] == 9.125
    # the outside tension the model is fed: (1 + 0.15 pol)(1 + k (1 - pol)); apolar minus polarised against the cell-cell tension
    gap = lambda k: (1. + k) - 1.15
    assert gap(m.K0) < .70 < gap(1.) < gap(1.5)
    a = m.EngulfCavity(rm.params(1316, **kw(9.)), k=1.5, lock=True)
    assert a.k == 1.5 and a.lock and a.rate == 1. and a.rounds == (3, 4) and a.lock_log == []


def test_lock_on_one_step(monkeypatch):
    seen = {}
    monkeypatch.setattr(tl.LayerCavity, 'move', lambda self, *args: seen.setdefault('pol', args[8]))
    fit = dict(walls=np.array([2., 0., 1., 1.]))
    layer = {'00': (0., 0., .9), '01': (0., 0., .9), '10': (1., .9, 0.), '11': (0., 0., .9)}      # ICM, ICM, TE, ICM
    for lock in (True, False):
        model = m.EngulfCavity(rm.params(1316, **kw(9.)), lock=lock)
        model.addr, model.layer, model.pol_cap = list(layer), dict(layer), {'00': .1, '01': .5, '10': .1}     # '11' is new: no cap yet
        model.snapshots = []                                     # made by run(); empty before the first step
        pol = np.array([.4, .3, .4, .7])
        model.move(None, None, fit, None, None, None, None, None, pol, .5, None)
        assert seen.pop('pol') is pol, 'the model must be handed the same array'
        row = model.lock_log[-1]
        if lock:
            assert pol.tolist() == [.1, .3, .4, .7] and row['held'] == 1 and row['gain'] == 0.
        else:
            assert pol.tolist() == [.4, .3, .4, .7] and row['held'] == 0 and abs(row['gain'] - .3) < 1e-12
        assert abs(row['excess'] - .3) < 1e-12 and row['t'] == .5 and row['icm'] == 3 and row['icm_outer'] == 2
        assert row['icm_outer_apolar'] == 1 and abs(row['icm_outer_share'] - .75) < 1e-12
        assert model.pol_cap == dict(zip(layer, pol.tolist()))


def test_short_runs(monkeypatch):
    ch = m.CH
    make = lambda cls, **more: cls(rm.params(1316, **kw(9.)), beta=ch['beta'], inherit=ch['inherit'], **more)
    control = make(ecd.DivisionCavity, k=ch['k']).run()
    model = make(m.EngulfCavity, k=ch['k'])
    out = model.run()
    for x, y in zip(control['snapshots'], out['snapshots']):
        assert x['addresses'] == y['addresses'] and x['labels'] == y['labels'] and x['inner'] == y['inner']
        assert x['water'] == y['water'] and np.array_equal(np.array(x['state']), np.array(y['state']))
    summary = m.summarize(dict(arm='k10', clock=m.CLOCK, seed=1316), out, model, None, 'cpu', marks=(7., 9.))
    assert summary['k'] == ch['k'] and summary['lock'] is False and len(summary['lock_log']) == len(summary['history'])
    assert all(abs(a['t'] - b['t']) < 1e-9 for a, b in zip(summary['lock_log'], summary['history']))
    assert sum(x['held'] for x in summary['lock_log']) == 0
    # every cell treated as ICM-class and locked: polarity must stay at zero through the model's own loop
    monkeypatch.setattr(m.tl, 'classes', lambda u, v: -np.ones(len(np.atleast_1d(u)), int))
    locked = make(m.EngulfCavity, k=ch['k'], lock=True)
    locked.run()
    assert max(float(np.max(p)) for p in locked.pol_trace) == 0.
    step = 1. - np.exp(-ref.K_POL * .5)
    tried = [x['excess'] for x in locked.lock_log]
    assert 0. < max(tried) <= step + 1e-9 and sum(x['held'] for x in locked.lock_log) > 0
    assert max(float(np.max(p)) for p in model.pol_trace) > .5, 'without the lock the same run polarises'


# ----------------------------------------------------------------------------- the scorer on made-up tables
def made_run(arm, seed, *, n32=10, n64=6, n128=2, n_end=1, icm=4, side=-.9, nanog=4, out128=2, water=694., labels=None):
    n = 128
    adr = [format(i, '07b') for i in range(n)]
    lab = list(labels or [x for x in [1] * 32 + [-1] * 32 for _ in range(2)])
    lab[:icm] = [1] * min(nanog, icm) + [-1] * max(icm - nanog, 0)       # the ICM-class cells are the first `icm`
    flags = lambda k: '1' * k + '0' * (n - k)
    rows = [(9.125, 32, n32, 0.), (10., 40, n32, 12.), (16.625, 64, n64, 199.), (24.625, 128, n128, 420.), (34.5, 128, n_end, water)]
    return dict(job=dict(arm=arm, clock=m.CLOCK, seed=seed), reached=m.END, planned_end=m.END, status=[], surface_area_max=0., rejected_steps=3,
                ledger=dict(influx=1., efflux=0., residual_abs=0.), envelope_vol_error=0., layer_aligned=True, water_steps=5, hold=None, held_from=None,
                shell=[dict(t=t, body=w > 0., pressure_pa=100., icm_side_cos=side, icm_exposed=1, thickness_low_um=5.) for t, c, k, w in rows],
                history=[dict(t=t, inner=k, water_pl=w, cells=c) for t, c, k, w in rows],
                layer_steps=[dict(t=t, addresses=adr, inner=flags(k)) for t, c, k, w in rows],
                layer_history=[dict(t=t, icm_in=min(k, icm), icm_out=out128 if c == 128 and t < m.END else 0) for t, c, k, w in rows],
                layer_cells=[dict(t=m.END, addresses=adr, inner=[i < n_end for i in range(n)], labels=lab,
                                  u=[0. if i < icm else .9 for i in range(n)], v=[.9 if i < icm else 0. for i in range(n)], y=[0.] * n)],
                cavity=[dict(t=m.END, depth=.2)], cells=[dict(t=t, addresses=adr, labels=lab, inner=[i < 3 for i in range(n)]) for t in m.MARKS],
                lock_log=[dict(t=1., held=2 if m.ARMS.get(arm, {}).get('lock') else 0, gain=0., excess=.1)])


def table(change=None):
    return {(a, m.CLOCK, k): made_run(a, k, **(change or (lambda a, k: {}))(a, k)) for a in m.ARMS for k in m.SEEDS}


def control():
    return {k: made_run('control', k) for k in m.SEEDS}


def test_readings():
    r = made_run('k15', 1311, n64=7, out128=5)
    assert m.inner_at(r, 16.625) == 7 and m.inner_at(r, None) is None and m.inner_at(r, 3.) is None
    assert m.icm_outside(r, 24.625) == 5 and m.icm_outside(r, m.END) == 0 and m.icm_outside(r, None) is None
    other = copy.deepcopy(r)
    assert m.label_changes(r, other) == 0
    for c in other['cells']:
        c['labels'] = [-x for x in c['labels'][:3]] + c['labels'][3:]
    assert m.label_changes(r, other) == 3
    other['cells'][-1]['addresses'] = other['cells'][-1]['addresses'][:-1] + ['x']
    assert m.label_changes(r, other) is None
    got = m.readings(r)
    assert got['t32']['inner'] == 10 and got['at_64']['cells'] == 64 and got['at_128']['water'] == 420. and got['outside_128'] == 5
    assert got['inner_peak'] == 10 and got['depth_end'] == .2 and got['rejected'] == 3 and got['census_end']['icm'] == 4


def test_scorer_nothing_kept():
    got = m.score(table(), control=control())
    assert got['outcomes'] == dict(E1=True, E2=False, E3=False, E4=False, E5=False, E6=False, E7=False, E8=False, E9=False, E10=False,
                                   E11=False, E12=False, E13=True, E14=True, E15=False, E16=False)
    s = got['stats']
    assert got['scored'] == 16 and s['k15_label_changes'] == [0] * 5 and s['lock_k15_water_ratio'] == [1.] * 5
    assert [x['held'] for x in s['lock']] == [2] * 5 and [x['held'] for x in s['k10']] == [0] * 5 and len(s['control']) == 5
    assert [x['at_128']['inner'] for x in s['k15']] == [2] * 5 and s['unfinished'] == [] and s['unclean'] == []


def test_scorer_mass_kept():
    flip = [x for x in [-1] * 32 + [1] * 32 for _ in range(2)]

    def change(a, k):
        if a == 'k10':
            return dict(n64=13)
        if a == 'k15':
            return dict(n32=13, n64=14, n128=17, labels=flip if k < 1313 else None)
        if a == 'lock':
            return dict(n64=12, out128=6)
        if a == 'lock_k10':
            return dict(n64=12 if k != 1315 else 3)
        return dict(n64=14, n128=20, n_end=15, icm=24, nanog=12, side=-.8 if k != 1315 else .3, water=694. if k != 1314 else 600.)
    t = table(change)
    got = m.score(t, control=control())
    # E13: one history fills to 86% of the control; E14: two histories with every label flipped
    assert got['outcomes'] == dict(E1=True, E2=True, E3=True, E4=True, E5=True, E6=True, E7=True, E8=True, E9=True, E10=True,
                                   E11=True, E12=True, E13=False, E14=False, E15=True, E16=True)
    assert min(got['stats']['k15_label_changes'][:2]) > 8 and got['stats']['k15_label_changes'][2:] == [0, 0, 0]
    t['lock_k15', m.CLOCK, 1311]['shell'][-1]['icm_side_cos'] = None
    t['lock', m.CLOCK, 1311]['status'] = ['warning']
    del t['k15', m.CLOCK, 1312]
    got = m.score(t, control=control())['outcomes']
    assert got['E15'] is False and got['E1'] is False and got['E6'] is True and got['E9'] is True
    assert all(got[x] is None for x in ('E2', 'E4', 'E5', 'E11', 'E14'))
    # without the control runs the two comparisons are unscored
    got = m.score(table(change), control={k: None for k in m.SEEDS})['outcomes']
    assert got['E13'] is None and got['E14'] is None and got['E9'] is True
