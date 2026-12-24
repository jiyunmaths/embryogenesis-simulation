"""Scoring of the coupled-objectives scorecard study on made-up run tables."""
import itertools

from benchmarks import coupled_objectives_scorecard as st

CELLS = [''.join(b) for b in itertools.product('01', repeat=6)]


def run(arm, seed, lab=None, pair=('a', 'b'), water=40., face=None, near=3., far=40., f_hi=5., f_lo=4., early=True, **extra):
    lab = lab or {c: 1 if c[0] == '0' else -1 for c in CELLS}
    face = CELLS[32:44] if face is None else face
    vals = [lab[c] for c in CELLS]
    state = [[0., 0., f_hi if v == 1 else f_lo] for v in vals]
    two = dict(t=1., addresses=['0', '1'], labels=[lab['000000'], lab['111111']] if early else [0, 0])
    hist = [two, dict(t=20., addresses=CELLS, labels=vals if early else [0] * 64), dict(t=42., addresses=CELLS, labels=vals)]
    none = arm == 'no_cavity'
    r = dict(job=dict(arm=arm, seed=seed), reached=42., history=hist,
             cells=[dict(t=42., addresses=CELLS, labels=vals, inner=[False] * 64, state=state, water=0.)],
             trace=[] if none else [dict(t=42., bodies=[dict(id=1, water=water, cells=face, near_um=near, far_um=far, pressure_pa=900.)])],
             ligand=[], body_log=[],
             end=dict(t=42., water=0. if none else water, wet=0, share=0. if none else 1., lead=[] if none else ['B1'],
                      counts=[vals.count(1), vals.count(-1), vals.count(0)]),
             first=None if none else dict(t=19., event='open', pair=list(pair)), opens=0 if none else 1,
             ledger=dict(influx=1., efflux=0., residual_abs=0.), status=[], envelope_vol_error=0., surface_area_max=0.)
    r.update(extra)
    return r


def table(**change):
    t = {}
    for arm in st.ARMS:
        for s in st.SEEDS:
            kw = dict(change.get(arm, {}))
            t[(arm, s)] = run(arm, s, **kw)
    return t


def flipped(k):
    lab = {c: 1 if c[0] == '0' else -1 for c in CELLS}
    for c in CELLS[:k]:
        lab[c] = -1
    return lab


def test_expected_pattern():
    t = table(no_fate_feedback=dict(pair=('c', 'd'), face=CELLS[:6] + CELLS[32:38]),
              isolated=dict(lab=flipped(10)), mixed=dict(lab=flipped(20)))
    o = st.score(t)['outcomes']
    assert all(o.values()), o


def test_card_values():
    r = run('full', 1311)
    c = st.card(r)
    assert c['counts'] == [32, 32, 0] and c['both'] and c['settled'] == 1. and c['settled_before_opening']
    assert c['mixed_clones'] == 0 and c['one_side'] and c['secretor_gap'] == 1. and c['lining'] == 1. - 20 / 52
    late = st.card(run('full', 1311, early=False))
    assert late['settled'] == 42. and not late['settled_before_opening']
    lab = flipped(1)
    assert st.card(run('full', 1311, lab=lab))['mixed_clones'] == 1
    assert st.settle_time(run('full', 1311, lab=lab)) == 20.       # the ancestor at t = 1 still matches 63 of 64


def test_failures_and_gates():
    t = table(full=dict(near=12., f_hi=3., early=False, face=CELLS[:12]), no_cavity=dict(lab=flipped(1)),
              no_fate_feedback=dict(lab=flipped(3), water=50.), isolated=dict(water=30.))
    o = st.score(t)['outcomes']
    assert o['C1'] and o['C2'] and not o['C3'] and not o['C4'] and o['C5'] and not o['C6'] and not o['C15']
    assert not o['C7'] and not o['C8'] and not o['C9'] and not o['C14'] and not o['C11'] and not o['C12'] and not o['C13']
    assert o['C10'] is False                                       # full lines the cavity with NANOG-high cells here
    t = table()
    t[('mixed', 1313)]['error'] = 'boom'
    s = st.score(t)
    assert s['outcomes']['C1'] is False and s['outcomes']['C12'] is None and s['outcomes']['C13'] is None
    assert s['outcomes']['C2'] is True and s['stats']['incomplete'] == ['mixed-1313']
    t = table()
    t[('full', 1311)]['end']['share'] = .5                         # no dominant cavity: an outcome, not a gate
    s = st.score(t)
    assert s['outcomes']['C1'] and s['stats']['cards']['full'][1311]['one_cavity'] is False


def test_brier():
    s = st.score(table(no_fate_feedback=dict(pair=('c', 'd'), face=CELLS[:6] + CELLS[32:38]),
                       isolated=dict(lab=flipped(10)), mixed=dict(lab=flipped(20))))
    want = sum((1 - p)**2 for p in st.FORECASTS.values()) / len(st.FORECASTS)
    assert abs(s['brier'] - want) < 1e-12 and s['held'] == s['scored'] == 15
