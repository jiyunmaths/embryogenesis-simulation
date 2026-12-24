"""Scoring of the commitment-memory study on made-up run tables and made-up observations."""
from benchmarks import commitment_memory as st

OBS = {l: dict(control=.5, treated=.9, effect=.4) for l in st.LITTERS}
for l in ('032514_R4', '051514_R3'):
    OBS[l] = dict(control=.5, treated=.6, effect=.1)


def snap(t, n_high):
    labels = [1] * n_high + [-1] * (64 - n_high)
    return dict(t=t, addresses=[str(i) for i in range(64)], labels=labels, inner=[False] * 64, state=[[0., 0., 4.]] * 64, water=0.)


def run(job, high, control=32):
    windows = {s: list(st.window(s)) for s in st.STAGES}
    if job['stage'] is None:
        marks = sorted({t for w in windows.values() for t in w})
        cells = [snap(t, control) for t in marks]
    else:
        marks = windows[job['stage']]
        cells = [snap(marks[0], control), snap(marks[1], high[job['stage']])]
    memory = [dict(t=c['t'], memory=[0. if x == 1 else 1. for x in c['labels']]) for c in cells]
    return dict(job=job, reached=marks[-1], planned_end=marks[-1], marks=marks, cells=cells, history=[], memory=memory, windows=windows,
                body_log=[], end=dict(t=marks[-1], water=80., wet=0, share=1., lead=['B1'], counts=[32, 32, 0]), first=None, opens=1,
                ledger=dict(influx=1., efflux=0., residual_abs=0.), status=[], envelope_vol_error=0., surface_area_max=0.)


LOCKED = {'041114_R5': 64, '072814_R3P': 64, '032514_R4': 32, '051514_R3': 32, 'late_R4': 32, 'late_R6': 32}
GRADED = {'041114_R5': 64, '072814_R3P': 64, '032514_R4': 45, '051514_R3': 45, 'late_R4': 36, 'late_R6': 32}
OPEN = dict.fromkeys(LOCKED, 64)


def table(m4=LOCKED, m8=GRADED, m16=OPEN, control=32):
    high = dict(m4=m4, m8=m8, m16=m16)
    return {st.key(j): run(j, high[j['variant']], control) for j in st.jobs()}


def test_expected_picture():
    s = st.score(table(), OBS)
    o, z = s['outcomes'], s['stats']
    # m4 effects 0.5, 0.5, 0, 0 against 0.4, 0.4, 0.1, 0.1 -> every error 0.1
    assert abs(z['effect_mae_m4'] - .1) < 1e-12 and abs(z['effect_mae_m16'] - .25) < 1e-12
    assert abs(z['baseline_effect_mae']['others_mean'] - .2) < 1e-12
    assert z['memory_end_m4'] == {'1': [0., 0.], '-1': [1., 1.]}
    assert o['C1'] and o['C2'] and o['C3'] and o['C4'] and o['C6'] and o['C8'] and o['C10'] and o['C11'] and o['C12']
    assert o['C7'] is True          # m4 meets the limit exactly: every error 0.1 or below
    assert z['chosen_without']['041114_R5'] in st.VARIANTS


def test_other_side():
    s = st.score(table(m4=OPEN, m8=OPEN, m16=LOCKED, control=20), OBS)
    o = s['outcomes']
    assert o['C2'] is False and o['C3'] is False and o['C4'] is False and o['C6'] is False and o['C10'] is True
    assert o['C11'] is False and o['C12'] is True and o['C7'] is False


def test_gates_and_brier():
    t = table()
    full = st.score(t, OBS)
    want = sum((p - float(full['outcomes'][k]))**2 for k, p in st.FORECASTS.items()) / len(st.FORECASTS)
    assert abs(full['brier'] - want) < 1e-12 and full['scored'] == 12
    t[('m16', None, 1313)]['error'] = 'boom'
    o = st.score(t, OBS)['outcomes']
    assert o['C1'] is False and o['C6'] is None and o['C2'] is None and o['C8'] is None and o['C3'] is True
