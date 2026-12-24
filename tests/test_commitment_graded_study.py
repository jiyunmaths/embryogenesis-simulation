"""Scoring of the graded-commitment study on made-up run tables and made-up observations."""
from benchmarks import commitment_graded as st

OBS = {l: dict(control=.5, treated=.9, effect=.4) for l in st.LITTERS}
for l in ('032514_R4', '051514_R3'):
    OBS[l] = dict(control=.5, treated=.7, effect=.2)


def snap(t, n_high, undecided=0):
    labels = [1] * n_high + [0] * undecided + [-1] * (64 - n_high - undecided)
    return dict(t=t, addresses=[str(i) for i in range(64)], labels=labels, inner=[False] * 64, state=[[0., 0., 4.]] * 64, water=0.)


def run(job, high, control=32, early_undecided=32):
    windows = {s: list(st.window(s)) for s in st.STAGES}
    first = windows[st.EARLY][0]
    if job['stage'] is None:
        marks = sorted({t for w in windows.values() for t in w})
        cells = [snap(t, 64 - early_undecided if t == first and early_undecided == 64 else control,
                      early_undecided if t == first else 0) if t == first else snap(t, control) for t in marks]
        if early_undecided:
            cells[marks.index(first)] = snap(first, (64 - early_undecided) // 2, early_undecided)
    else:
        marks = windows[job['stage']]
        cells = [snap(marks[0], control), snap(marks[1], high[job['stage']])]
    memory = [dict(t=c['t'], memory=[0.] * 64) for c in cells]
    return dict(job=job, reached=marks[-1], planned_end=marks[-1], marks=marks, cells=cells, history=[], memory=memory, windows=windows,
                body_log=[], end=dict(t=marks[-1], water=80., wet=0, share=1., lead=['B1'], counts=[32, 32, 0]), first=None, opens=1,
                ledger=dict(influx=1., efflux=0., residual_abs=0.), status=[], envelope_vol_error=0., surface_area_max=0.)


GOOD = {'041114_R5': 58, '072814_R3P': 58, '032514_R4': 45, '051514_R3': 45, 'late_R4': 36, 'late_R6': 32}     # effects .41 .41 .2 .2
STEP = {'041114_R5': 64, '072814_R3P': 64, '032514_R4': 32, '051514_R3': 32, 'late_R4': 32, 'late_R6': 32}     # effects .5 .5 0 0
OPEN = dict.fromkeys(GOOD, 64)


def table(control=32, lock_undecided=8, **high):
    h = dict(dict.fromkeys(st.VARIANTS, GOOD), **high)
    return {st.key(j): run(j, h[j['variant']], control, lock_undecided if j['variant'] == 's15n' else 32) for j in st.jobs()}


def test_good_picture():
    s = st.score(table(), OBS)
    o, z = s['outcomes'], s['stats']
    assert abs(z['effect_mae_s15'] - .0046875) < 1e-9 and abs(z['baseline_effect_mae']['others_mean'] - 2 / 15) < 1e-12
    assert z['predictions']['s15'][st.EARLY]['undecided_at_start'] == .5
    assert z['predictions']['s15n'][st.EARLY]['undecided_at_start'] == .125
    assert all(o[k] is True for k in ('G1', 'G2', 'G3', 'G4', 'G5', 'G6', 'G7', 'G8', 'G9', 'G10', 'G11', 'G12'))
    want = sum((p - 1.)**2 for p in st.FORECASTS.values()) / 12
    assert abs(s['brier'] - want) < 1e-12 and s['scored'] == 12 and s['held'] == 11      # G5 forecast sits below one half


def test_other_side():
    s = st.score(table(control=20, lock_undecided=32, s15=OPEN, s07=STEP, s15n=STEP), OBS)
    o = s['outcomes']
    assert o['G2'] is False and o['G3'] is False and o['G4'] is False and o['G5'] is False and o['G8'] is False
    assert o['G9'] is False and o['G10'] is False and o['G11'] is False and o['G12'] is False


def test_gates():
    t = table()
    t[('w15', None, 1313)]['error'] = 'boom'
    o = st.score(t, OBS)['outcomes']
    assert o['G1'] is False and o['G2'] is None and o['G7'] is None and o['G8'] is None and o['G5'] is None
    assert o['G3'] is True and o['G6'] is True and o['G10'] is True
    del t[('s15', '051514_R3', 1311)]
    o = st.score(t, OBS)['outcomes']
    assert o['G3'] is None and o['G10'] is None and o['G6'] is True
