"""Scoring of the Saiz coupled-calibration study on made-up run tables and made-up observations."""
from benchmarks import saiz_coupled_calibration as st

OBS = {l: dict(control=.4, treated=.9, effect=.5, start_unassigned=.5, start_epi=.1) for l in st.LITTERS}
OBS['032514_R4'] = dict(control=.4, treated=.6, effect=.2, start_unassigned=.2, start_epi=.3)


def snap(t, n_high, undecided=0, n=64):
    labels = [1] * n_high + [0] * undecided + [-1] * (n - n_high - undecided)
    return dict(t=t, addresses=[str(i) for i in range(n)], labels=labels, inner=[i % 8 == 0 for i in range(n)], state=[[0., 0., 4.]] * n, water=0.)


def run(arm, litter, seed, high=32, start_undecided=None, **extra):
    windows = {l: list(st.window(l)) for l in st.LITTERS}
    if litter is None:
        marks = sorted({t for w in windows.values() for t in w})
        und = start_undecided or {}
        cells = [snap(t, high) for t in marks]
        for l, (a, _) in windows.items():
            i = marks.index(a)
            cells[i] = snap(a, 0, und.get(l, 0))
    else:
        marks = windows[litter]
        cells = [snap(marks[0], 32), snap(marks[1], high[litter] if isinstance(high, dict) else high)]
    r = dict(job=dict(arm=arm, litter=litter, seed=seed), reached=marks[-1], planned_end=marks[-1], marks=marks, cells=cells, history=[],
             windows=windows, ligand=[], body_log=[], end=dict(t=marks[-1], water=80., wet=0, share=1., lead=['B1'], counts=[32, 32, 0]),
             first=None, opens=1, ledger=dict(influx=1., efflux=0., residual_abs=0.), status=[], envelope_vol_error=0., surface_area_max=0.)
    r.update(extra)
    return r


def table(**change):
    return {st.key(j): run(j['arm'], j['litter'], j['seed'], **change.get(j['arm'], {})) for j in st.jobs()}


R5_UND = dict(start_undecided={l: 48 for l in st.LITTERS if st.LITTERS[l][0] == 'R5'})


def test_window_and_baselines():
    assert st.window('041114_R5') == (10., 28.125) and st.window('072814_R3P') == (12.125, 27.125)
    assert st.window('032514_R4') == (19.375, 31.875) and st.window('051514_R3') == (18.625, 33.625)
    b = st.baselines(OBS)
    assert b['others_mean']['032514_R4'] == .5 and abs(b['others_mean']['041114_R5'] - .4) < 1e-12
    assert abs(st.mae(b['zero'], OBS) - .425) < 1e-12


def test_block_converts_everything():
    s = st.score(table(block=dict(high=64), half=dict(high=32), block_slow=dict(high=64), control=R5_UND), OBS)
    o = s['outcomes']
    # control 0.5, treated 1.0: effect 0.5 everywhere, errors 0, 0, 0.3, 0 -> MAE 0.075
    assert abs(s['stats']['effect_mae_block'] - .075) < 1e-12
    assert o == dict(S1=True, S2=True, S3=True, S4=True, S5=True, S6=True, S7=True, S8=True, S9=True, S10=True, S11=False,
                     S12=False, S13=True, S14=True, S15=False), o


def test_stage_dependent_prediction():
    high = {l: 58 if st.LITTERS[l][0] == 'R5' else 45 for l in st.LITTERS}
    high['032514_R4'] = 38
    s = st.score(table(block=dict(high=high), half=dict(high=48), block_slow=dict(high=high), control=dict(high=26)), OBS)
    o = s['outcomes']
    p = s['stats']['predictions']['block']
    assert abs(p['032514_R4']['effect'] - 12 / 64) < 1e-12 and abs(p['041114_R5']['control_inner'] - .5) < 1e-12
    assert o['S2'] is False and o['S9'] is False and o['S10'] is False and o['S11'] is True and o['S12'] is False
    assert o['S13'] is False and o['S14'] is True and o['S7'] is True and o['S15'] is False and o['S3'] is True


def test_gates_and_brier():
    t = table(block=dict(high=64), half=dict(high=32), block_slow=dict(high=64))
    full = st.score(t, OBS)
    want = sum((p - float(full['outcomes'][k]))**2 for k, p in st.FORECASTS.items()) / len(st.FORECASTS)
    assert abs(full['brier'] - want) < 1e-12 and full['scored'] == 15
    t[('control_slow', None, 1314)]['error'] = 'boom'
    del t[('half', '041114_R5', 1311)]
    o = st.score(t, OBS)['outcomes']
    assert o['S1'] is False and o['S10'] is None and o['S11'] is None and o['S12'] is None and o['S15'] is None
    assert o['S2'] is True and o['S13'] is False and o['S14'] is True
