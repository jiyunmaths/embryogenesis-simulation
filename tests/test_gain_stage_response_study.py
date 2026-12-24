"""Scoring of the gain stage-response study on made-up run tables and observations, and agreement of the verifier."""
import importlib.util
from pathlib import Path

from benchmarks import gain_stage_response as st

spec = importlib.util.spec_from_file_location('verify_gain', Path(st.VERIFIER))
verify = importlib.util.module_from_spec(spec)
spec.loader.exec_module(verify)

OBS = {'041114_R5': dict(control=.29, treated=.97, effect=.68), '072814_R3P': dict(control=.42, treated=.82, effect=.40),
       '032514_R4': dict(control=.40, treated=.56, effect=.16), '051514_R3': dict(control=.51, treated=.74, effect=.23)}
WINDOWS = {s: list(st.window(s)) for s in st.STAGES}


def snap(t, high, undecided=0):
    return dict(t=t, addresses=[str(i) for i in range(64)], labels=[1] * high + [0] * undecided + [-1] * (64 - high - undecided), inner=[False] * 64)


def run(job, treated, control=28, error=False):
    if job['stage'] is None:
        marks = sorted({t for w in WINDOWS.values() for t in w})
        cells = [snap(t, control) for t in marks]
    else:
        marks = WINDOWS[job['stage']]
        cells = [snap(marks[0], control), snap(marks[1], treated[job['stage']])]
    out = dict(job=job, device='cuda:0', reached=marks[-1], planned_end=marks[-1], marks=marks, cells=cells, history=[], windows=WINDOWS,
               end=dict(t=marks[-1], water=50., counts=[32, 32, 0]), opens=1, ledger=dict(influx=1., efflux=0., residual_abs=0.), status=[],
               envelope_vol_error=0., surface_area_max=0.)
    return dict(out, error='boom') if error else out


GRADED = {'041114_R5': 64, '072814_R3P': 53, '032514_R4': 38, '051514_R3': 42, 'late_R4': 33, 'late_R6': 30}
SWITCH = {'041114_R5': 40, '072814_R3P': 30, '032514_R4': 64, '051514_R3': 20, 'late_R4': 64, 'late_R6': 64}


def table(treated, control=28, **special):
    return {st.key(j): special.get(st.name(j).replace('-', '_'), run(j, treated, control)) for j in st.jobs()}


def both(t):
    s = st.score(t, OBS)
    o, d = verify.outcomes(t, OBS)
    assert o == s['outcomes'] and abs(verify.brier(o) - s['brier']) < 1e-12
    if d:
        assert abs(d['effect'] - s['stats']['effect_mae']) < 1e-12 and abs(d['hours'] - s['stats']['baseline_effect_mae']['duration']) < 1e-12
        assert abs(d['control'] - s['stats']['control_mae']) < 1e-12
    return s


def test_graded_picture():
    s = both(table(GRADED))
    o, z = s['outcomes'], s['stats']
    assert abs(z['predictions']['041114_R5']['effect'] - (64 - 28) / 64) < 1e-12 and z['predictions']['late_R6']['treated'] == 30 / 64
    assert o == dict(R1=True, R2=True, R3=True, R4=True, R5=True, R6=True, R7=True, R8=False, R9=True, R10=True)
    assert s['scored'] == 10 and s['held'] == 8


def test_other_side():
    s = both(table(SWITCH, control=34))
    assert s['outcomes'] == dict(R1=True, R2=False, R3=False, R4=False, R5=False, R6=False, R7=False, R8=False, R9=False, R10=False)


def test_incomplete_run_scores_only_the_gate():
    t = table(GRADED, late_R4_1313=run(dict(stage='late_R4', seed=1313), GRADED, error=True))
    s = both(t)
    assert s['outcomes']['R1'] is False and all(s['outcomes'][k] is None for k in list(st.FORECASTS)[1:])
    assert s['scored'] == 1 and s['stats']['incomplete'] == ['late_R4-1313']
