"""Scoring of the early-cavity study on made-up run tables."""
import itertools

from benchmarks import early_cavity as st

CELLS = [''.join(b) for b in itertools.product('01', repeat=6)]
SPLIT = {c: 1 if c[0] == '0' else -1 for c in CELLS}


def flipped(k, to=1):
    lab = dict(SPLIT)
    for c in CELLS[32:32 + k]:
        lab[c] = to
    return lab


def run(arm, seed, lab=SPLIT, settle=13., opened=11.8, face=None, share=1., **extra):
    none = arm == 'early_none'
    opened = 19.8 if arm == 'base' else opened
    vals = [lab[c] for c in CELLS]
    hist = [dict(t=1., addresses=[''], labels=[0]), dict(t=settle - 1., addresses=CELLS, labels=[0] * 64),
            dict(t=settle, addresses=CELLS, labels=vals), dict(t=30., addresses=CELLS, labels=vals)]
    face = CELLS[32:44] if face is None else face
    r = dict(job=dict(arm=arm, seed=seed), reached=30., history=hist,
             cells=[dict(t=30., addresses=CELLS, labels=vals, inner=[False] * 64, state=[[0., 0., 4.]] * 64, water=0.)],
             trace=[] if none else [dict(t=30., bodies=[dict(id=1, water=40., cells=face, near_um=3., far_um=30., pressure_pa=400.)])],
             ligand=[], body_log=[],
             end=dict(t=30., water=0. if none else 40., wet=0, share=0. if none else share, lead=[] if none else ['B1'],
                      counts=[vals.count(1), vals.count(-1), vals.count(0)]),
             first=None if none else dict(t=opened, event='open', pair=['a', 'b']), opens=0 if none else 1,
             ledger=dict(influx=1., efflux=0., residual_abs=0.), status=[], envelope_vol_error=0., surface_area_max=0.)
    r.update(extra)
    return r


def table(**change):
    return {(arm, s): run(arm, s, **change.get(arm, {})) for arm in st.ARMS for s in st.SEEDS}


def test_card():
    c = st.card(run('early', 1311))
    assert c['two'] and c['late'] and c['undecided_at_opening'] == 1. and c['one_cavity'] and c['lining'] == 1. - 20 / 52
    assert not st.card(run('base', 1311))['late']
    c = st.card(run('early_none', 1311))
    assert c['opened'] is None and not c['late'] and c['lining'] == 0. and not c['one_cavity']
    assert st.card(run('early', 1311, share=.5))['one_cavity'] is False


def test_outcomes():
    o = st.score(table(early_sink=dict(lab=flipped(10))))['outcomes']
    assert o == dict(E1=True, E2=True, E3=True, E4=True, E5=True, E6=True, E7=True, E8=True, E9=True, E10=True), o
    t = table(early=dict(lab=flipped(5), settle=11., face=CELLS[:12], share=.5), early_sink=dict(lab=flipped(3, to=0)),
              early_none=dict(lab=flipped(4, to=0)))
    o = st.score(t)['outcomes']
    assert o == dict(E1=True, E2=False, E3=False, E4=False, E5=False, E6=False, E7=True, E8=False, E9=False, E10=False), o


def test_gates():
    t = table()
    t[('early_sensing', 1312)]['error'] = 'boom'
    t[('early_none', 1313)]['end']['water'] = 1.
    s = st.score(t)
    o = s['outcomes']
    assert o['E1'] is False and o['E6'] is None and o['E3'] is None and o['E4'] is None and o['E9'] is None
    assert o['E2'] is True and o['E7'] is True and s['scored'] == 5
    assert s['stats']['incomplete'] == ['early_none-1313', 'early_sensing-1312']


def test_brier():
    s = st.score(table(early_sink=dict(lab=flipped(10))))
    want = sum((1 - p)**2 for p in st.FORECASTS.values()) / len(st.FORECASTS)
    assert abs(s['brier'] - want) < 1e-12 and s['held'] == 7
