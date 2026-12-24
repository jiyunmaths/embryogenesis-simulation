"""trophectoderm-pump-seal-v1: arm validation; the classes are stage 1's; re-keying on a made-up network (position keys
reproduced and left alone, the identity gate on contacts and bodies, the TE-TE barrier, a wrong position gate refused);
in a short CPU run with the pump switched on early, the position arm equals the stage-1 chassis exactly and the
solver uses the re-keyed network in every arm; the scorer on made-up tables (no outcome)."""
import copy

import numpy as np
import pytest

from benchmarks import trophectoderm_layer as tl
from benchmarks import trophectoderm_pump_seal as m
from embryo import lens_hydraulics as lens
from embryo import reference_model as rm


def bare(pump='position', seal=None, barrier=1.):
    out = m.PumpSealCavity(rm.params(1316, dt=.5, end=10., junction_barrier=barrier), pump=pump, seal=seal)
    out.addr = ['0', '1', '2', '3']
    out.layer = {'0': (1., .8, 0.), '1': (1., .7, .1), '2': (0., 0., .8), '3': (.5, .3, .35)}      # T, T, I, U
    out.lens_age = 10.
    return out


PAIRS = [('0', '1'), ('0', '2'), ('1', '3'), ('2', '3')]
RIM = np.array([True, False, True, False])                    # outer cells: 0, 1, 3
FACES = [(['2', '3', '0'], np.array([2., 1., 1.]))]           # one body
POSIT = np.array([1., .5, 1., .5, .5])
IDENT = np.array([1., .5, .5, 0., .25])


def network(source=POSIT, bodies=1):
    n = 4 + bodies
    return lens.LensNetwork(np.ones(n), None, np.array(source, float), np.ones(n), np.r_[np.full(4, 300.), np.full(bodies, np.inf)],
                            np.ones(n), 1.)


def test_arm_validation():
    with pytest.raises(ValueError):
        m.PumpSealCavity(rm.params(1316, dt=.5, end=10.), pump='other')
    with pytest.raises(ValueError):
        m.PumpSealCavity(rm.params(1316, dt=.5, end=10.), seal='other')
    with pytest.raises(ValueError):
        m.PumpSealCavity(rm.params(1316, dt=.5, end=10.), seal='position')                       # barrier not set
    with pytest.raises(ValueError):
        m.PumpSealCavity(rm.params(1316, dt=.5, end=10., junction_barrier=m.BARRIER), seal='te')  # both barriers
    with pytest.raises(ValueError):
        m.PumpSealCavity(rm.params(1316, dt=.5, end=10., pump_gate='uniform'))
    assert set(m.ARMS) == {'pos', 'te_pump', 'te_seal', 'te_both', 'pos_seal'} and len(m.jobs()) == 50
    assert m.ARMS['pos'] == ('position', None) and m.ARMS['te_both'] == ('te', 'te') and m.BARRIER == 2.


def test_letters_are_the_stage1_classes():
    rng = np.random.default_rng(1)
    u, v = rng.uniform(0., 1., 4000), rng.uniform(0., 1., 4000)
    want = {1: 'T', -1: 'I', 0: 'U'}
    assert [m.letter(a, b) for a, b in zip(u, v)] == [want[int(c)] for c in tl.classes(u, v)]
    assert m.pair_class('IT') == 'IT' and m.pair_class(['T', 'I']) == 'IT'


@pytest.mark.parametrize('pump,seal,barrier', [('position', None, 1.), ('te', None, 1.), ('position', 'te', 1.), ('te', 'te', 1.),
                                               ('position', 'position', m.BARRIER)])
def test_rekey_on_a_made_up_network(pump, seal, barrier):
    model, net = bare(pump, seal, barrier), network()
    ident, posit = model.rekey(net, PAIRS, RIM, FACES)
    assert np.allclose(ident, IDENT) and np.allclose(posit, POSIT)
    assert np.array_equal(net.source, IDENT if pump == 'te' else POSIT)
    opening = np.r_[600. if seal == 'te' else 300., 300., 300., 300., np.inf]                  # only 0-1 is TE-TE
    assert np.array_equal(net.opening, opening)
    row = model.key_trace[-1]
    assert (row['te'], row['icm'], row['un'], row['outer'], row['te_inner'], row['nonte_outer']) == (2, 1, 1, 3, 0, 1)
    assert np.isclose(row['pump_position'], 3.5) and np.isclose(row['pump_identity'], 2.25) and np.isclose(row['pump_differ'], 1.25)
    assert (row['sealed_position'], row['sealed_identity'], row['sealed_both']) == (2, 1, 1)
    assert model.built == 1 and row['t'] == 10. and row['bodies'] == 1 and row['contacts'] == 4


def test_a_wrong_position_gate_is_refused():
    with pytest.raises(ValueError):
        bare().rekey(network(POSIT + .1), PAIRS, RIM, FACES)
    model, net = bare(), network(POSIT[:4], bodies=0)
    model.rekey(net, PAIRS, RIM, [])                                                            # no bodies: lens phase
    assert np.array_equal(net.source, POSIT[:4]) and model.key_trace[-1]['bodies'] == 0


# ----------------------------------------------------------------------------- a short run with the pump on at t = 7
def kw():
    return dict(dt=.5, end=9., **m.CLOCKS['supply'], activate=7.)


def geometry(s):
    return [s['seal'], s['env_axis'], s['cell_axis'], s['contact_conductance'], s['water'], s['share']]


def test_short_runs(monkeypatch):
    seen, keyed = [], []
    real = lens.LensHydraulics.__init__

    def spy(self, net, *a, **k):
        seen.append((np.array(net.source, float), np.array(net.opening, float)))
        return real(self, net, *a, **k)
    original = m.PumpSealCavity.rekey

    def wrap(self, net, pairs, rim, faces):
        before, model_source = np.array(net.opening, float), np.array(net.source, float)
        ident, posit = original(self, net, pairs, rim, faces)
        assert np.allclose(model_source, posit, rtol=0., atol=1e-12)
        let = self.letters(self.addr)
        keyed.append((ident, model_source, before, np.array([let[a] == 'T' and let[b] == 'T' for a, b in pairs], bool), len(faces)))
        return ident, posit
    monkeypatch.setattr(lens.LensHydraulics, '__init__', spy)
    monkeypatch.setattr(m.PumpSealCavity, 'rekey', wrap)
    chassis = tl.LayerCavity(rm.params(1316, **kw()), beta=m.CH['beta'], inherit=m.CH['inherit'], k=m.CH['k'])
    plain = chassis.run()
    seen.clear()
    differ = []
    for arm, (pump, seal) in m.ARMS.items():
        seen.clear(), keyed.clear()
        extra = dict(junction_barrier=m.BARRIER) if seal == 'position' else {}
        model = m.PumpSealCavity(rm.params(1316, **kw(), **extra), beta=m.CH['beta'], inherit=m.CH['inherit'], k=m.CH['k'],
                                 pump=pump, seal=seal)
        out = model.run()
        assert len(seen) == len(keyed) == model.built == len(model.lens_trace) == len(model.lining) > 0, arm
        for (source, opening), (ident, model_source, before, tt, bodies) in zip(seen, keyed):
            assert np.array_equal(source, ident if pump == 'te' else model_source), arm
            n = len(tt)
            assert np.array_equal(opening[:n], before[:n] * np.where(tt, m.BARRIER, 1.) if seal == 'te' else before[:n]), arm
            assert np.array_equal(opening[n:], before[n:]), arm
        assert any(b for *_, b in keyed), (arm, 'no water step with a body')
        assert all(len(e['cls']) == 2 for e in out['lens_events']) and any(p['accepted'] for p in model.promotions), arm
        differ.append(max(r['pump_differ'] for r in model.key_trace))
        if arm == 'pos':
            assert len(plain['snapshots']) == len(out['snapshots'])
            for x, y in zip(plain['snapshots'], out['snapshots']):
                assert x['addresses'] == y['addresses'] and x['labels'] == y['labels'] and x['inner'] == y['inner']
                assert geometry(x) == geometry(y) and np.array_equal(np.array(x['state']), np.array(y['state']))
            assert [(e['t'], e['pair']) for e in plain['lens_events']] == [(e['t'], e['pair']) for e in out['lens_events']]
            assert plain['lens_ledger_pl'] == out['lens_ledger_pl']
        summary = m.summarize(dict(arm=arm, clock='supply', seed=1316), out, model, None, 'cpu', marks=(7., 9.))
        assert summary['built'] == summary['water_steps'] and summary['layer_aligned'] and summary['pump'] == pump
    assert max(differ) > 0., 'identity and position keys never differed'


# ----------------------------------------------------------------------------- the scorer on made-up tables
def made(arm, clock, seed, *, origin=('0', '1'), cls='TT', depth=.6, opened=None, labels=None, inner=None, water=1., icm_in=10):
    marks = m.MARKS
    lab = labels or [1] * 32 + [-1] * 32
    adr = [format(i, '06b') for i in range(64)]
    inn = inner if inner is not None else {t: 10 for t in marks}
    t_open = opened if opened is not None else (9.3 if clock == 'early' else 18.2)
    return dict(job=dict(arm=arm, clock=clock, seed=seed), reached=m.END, planned_end=m.END, status=[],
                ledger=dict(influx=1., efflux=0., residual_abs=0.), envelope_vol_error=0., surface_area_max=0., layer_aligned=True,
                polarity_aligned=True, built=3, water_steps=3, lining=[dict(t=t, bodies=[]) for t in (1., 2., 3.)],
                key_trace=[dict(t=t_open)], promotions=[dict(t=t_open + .1, pair=list(origin), cls=cls, accepted=True, depth=depth, outer=1)],
                lens_events=[dict(t=t_open, event='open', pair=list(origin), kind=1, cls=cls, radius=.5)],
                history=[dict(t=t, inner=inn[t], water_pl={m.T64: 8., m.MID: 271., m.END: water * 450.}.get(t, 0.)) for t in marks],
                cells=[dict(t=t, addresses=adr, labels=lab, inner=[True] * inn[t] + [False] * (64 - inn[t])) for t in marks],
                layer_cells=[dict(t=t, addresses=adr, labels=lab, inner=[True] * inn[t] + [False] * (64 - inn[t]),
                                  u=[.8] * (64 - icm_in) + [0.] * icm_in, v=[0.] * (64 - icm_in) + [.8] * icm_in) for t in marks],
                cavity=[dict(t=t, depth=.1) for t in marks])


def table(change=None):
    out = {}
    for a in m.ARMS:
        for c in m.CLOCKS:
            for k in m.SEEDS:
                kw_ = (change or (lambda a, c, k: {}))(a, c, k)
                out[a, c, k] = made(a, c, k, **kw_)
    return out


def test_scorer_nothing_moves():
    t = table()
    old = {(c, k): t['pos', c, k] for c in m.CLOCKS for k in m.SEEDS}
    out = m.score(t, old=old)['outcomes']
    assert out == dict(M1=True, M2=True, M3=False, M4=False, M5=True, M6=True, M7=False, M8=False, M9=True, M10=False, M11=True,
                       M12=False, M13=True)


def test_scorer_stage2_moves_things():
    low = {t: 4 for t in m.MARKS}
    late = {t: (18 if t == m.MID else 4) for t in m.MARKS}
    flip = [-1] * 32 + [1] * 32

    def change(a, c, k):
        kw_ = dict(inner=low)
        if a in ('te_seal', 'te_both', 'pos_seal'):
            kw_.update(origin=('0', '2'), cls='IT', depth=.4)
            if a == 'te_seal' and c == 'early':
                kw_['origin'] = ('0', '3')
            if a == 'te_both' and c == 'supply':
                kw_['inner'] = late
            if a == 'te_both' and c == 'early' and k != 1311:
                kw_['labels'] = flip
        if a == 'te_pump':
            kw_.update(opened=9.35 if c == 'early' else 18.2, water=1.02)
        return kw_
    t = table(change)
    old = {(c, k): copy.deepcopy(t['pos', c, k]) for c in m.CLOCKS for k in m.SEEDS}
    t['pos', 'early', 1311]['history'][-1]['water_pl'] += 1.                     # one replay off
    out = m.score(t, old=old)['outcomes']
    assert out == dict(M1=True, M2=False, M3=True, M4=True, M5=False, M6=True, M7=True, M8=True, M9=False, M10=True, M11=True,
                       M12=True, M13=False)
