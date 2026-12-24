"""Scoring of the fate-timing screen on made-up run tables."""
import itertools

from benchmarks import fate_timing_screen as st

CELLS = [''.join(b) for b in itertools.product('01', repeat=6)]
SPLIT = {c: 1 if c[0] == '0' else -1 for c in CELLS}
NONE = dict.fromkeys(CELLS, 0)


def run(arm, seed, lab=SPLIT, settle=12., opened=20., **extra):
    vals = [lab[c] for c in CELLS]
    hist = [dict(t=1., addresses=[''], labels=[0])]
    if settle > 2.:
        hist.append(dict(t=settle - 1., addresses=CELLS, labels=[0] * 64))
    hist += [dict(t=settle, addresses=CELLS, labels=vals), dict(t=30., addresses=CELLS, labels=vals)]
    r = dict(job=dict(arm=arm, seed=seed), reached=30., history=hist,
             cells=[dict(t=30., addresses=CELLS, labels=vals, inner=[False] * 64, state=[[0., 0., 4.]] * 64, water=0.)],
             trace=[], ligand=[], body_log=[],
             end=dict(t=30., water=37., wet=0, share=1., lead=['B1'], counts=[vals.count(1), vals.count(-1), vals.count(0)]),
             first=dict(t=opened, event='open', pair=['a', 'b']), opens=1,
             ledger=dict(influx=1., efflux=0., residual_abs=0.), status=[], envelope_vol_error=0., surface_area_max=0.)
    r.update(extra)
    return r


def table(**change):
    return {(arm, s): run(arm, s, **change.get(arm, {})) for arm in st.ARMS for s in st.SEEDS}


EXPECTED = dict(cue_weak=dict(settle=13.), exchange_03=dict(settle=14.), exchange_01=dict(lab=NONE, settle=1.),
                slow_genes=dict(lab=NONE, settle=1.), seal_gate=dict(settle=22.), leak=dict(settle=25.))


def test_card():
    c = st.card(run('base', 1311))
    assert c['two'] and c['settled'] == 12. and not c['late'] and not c['success'] and c['undecided_at_opening'] == 0.
    c = st.card(run('seal_gate', 1311, settle=22.))
    assert c['late'] and c['success'] and c['undecided_at_opening'] == 1.
    c = st.card(run('slow_genes', 1311, lab=NONE, settle=1.))
    assert not c['two'] and c['settled'] == 1. and not c['success']


def test_pattern():
    o = st.score(table(**EXPECTED))['outcomes']
    want = dict(T1=True, T2=True, T3=True, T4=True, T5=True, T6=True, T7=True, T8=True, T9=True, T10=True, T12=False)
    assert o == want, o
    o = st.score(table())['outcomes']                             # nothing differs from base
    assert (o['T3'], o['T5'], o['T8'], o['T6'], o['T7'], o['T9'], o['T10'], o['T12']) == \
        (False, False, False, False, False, False, False, True)


def test_gates():
    t = table(**EXPECTED)
    for seed in (1311, 1312):
        t[('cue_weak', seed)] = dict(job=dict(arm='cue_weak', seed=seed), error='boom', reached=14., history=[], cells=[], trace=[])
    s = st.score(t)
    o = s['outcomes']
    assert o['T1'] is False and o['T3'] is None and o['T12'] is None and o['T5'] is True
    assert s['scored'] == 9 and s['stats']['incomplete'] == ['cue_weak-1311', 'cue_weak-1312']
    t = table(**EXPECTED)
    del t[('leak', 1315)]
    o = st.score(t)['outcomes']
    assert o['T1'] is False and o['T10'] is None and o['T12'] is None and o['T9'] is True


def test_brier():
    s = st.score(table(**EXPECTED))
    want = sum((p - (k != 'T12'))**2 for k, p in st.FORECASTS.items()) / len(st.FORECASTS)
    assert abs(s['brier'] - want) < 1e-12
