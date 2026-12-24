"""Scoring of the one-clock study on made-up run tables and observations, and agreement of the independent verifier."""
import importlib.util
from pathlib import Path

from benchmarks import one_clock as st

spec = importlib.util.spec_from_file_location('verify_clock', Path(st.VERIFIER))
verify = importlib.util.module_from_spec(spec)
spec.loader.exec_module(verify)

OBS = {'041114_R5': dict(control=.29, treated=.97, effect=.68), '072814_R3P': dict(control=.42, treated=.82, effect=.40),
       '032514_R4': dict(control=.40, treated=.56, effect=.16), '051514_R3': dict(control=.51, treated=.74, effect=.23)}
WINDOWS = {s: list(st.window(s)) for s in st.STAGES}
ADDR = [format(i, '06b') for i in range(64)]
REF = {k: dict(end=dict(zip(ADDR, [1] * 32 + [-1] * 32)), undecided_start=.5) for k in st.SEEDS}
TIMES = sorted({t for w in WINDOWS.values() for t in w} | {st.END, st.CELLS64, 20., 28., 9., 12.})


def snap(t, high, undecided=0):
    return dict(t=t, addresses=ADDR, labels=[1] * high + [0] * undecided + [-1] * (64 - high - undecided), inner=[False] * 64)


def run(job, treated=None, high=32, opened=9.2, settle=12., rate=16., share=1., early_undecided=32, error=False):
    if job['stage'] is None:
        marks, end = sorted({t for w in WINDOWS.values() for t in w} | {st.END}), st.END
        und = lambda t: early_undecided if t < settle else 0
        cells = [snap(t, high - und(t) // 2 if und(t) else high, und(t)) for t in marks]
        history = [dict(t=t, counts=[high - und(t) // 2, 64 - high - (und(t) - und(t) // 2), und(t)], water_pl=max(0., rate * (t - opened)),
                        share=share if t > opened else None) for t in TIMES]
    else:
        marks = WINDOWS[job['stage']]
        end = marks[1]
        cells = [snap(marks[0], high), snap(marks[1], treated[job['stage']])]
        history = [dict(t=t, counts=[32, 32, 0], water_pl=0., share=None) for t in marks]
    out = dict(job=job, device='cuda:0', reached=end, planned_end=end, marks=marks, cells=cells, history=history, windows=WINDOWS, body_log=[],
               opened=[opened], ledger=dict(influx=1., efflux=0., residual_abs=0.), status=[], envelope_vol_error=0., surface_area_max=0.)
    return dict(out, error='boom', reached=end - 1.) if error else out


GRADED = {'041114_R5': 64, '072814_R3P': 55, '032514_R4': 42, '051514_R3': 44, 'late_R4': 38, 'late_R6': 34}
FLAT = dict.fromkeys(GRADED, 64)


def table(treated=GRADED, **kw):
    per = dict(clock=dict(opened=18.1, rate=140.), limited=dict(opened=18.1, rate=17.), early=dict(opened=9.2, rate=22.))
    for v in per:
        per[v].update(kw.get(v, {}))
    return {st.key(j): run(j, treated, **(per[j['variant']] if j['stage'] is None else {})) for j in st.jobs()}


def both(t):
    s = st.score(t, ref=REF, obs=OBS)
    o, d = verify.outcomes(t, REF, OBS)
    assert o == s['outcomes'] and (verify.brier(o) is None or abs(verify.brier(o) - s['brier']) < 1e-12)
    if 'effect' in d:
        assert abs(d['effect'] - s['stats']['effect_mae']) < 1e-12
    if 'limited_rate' in d:
        assert abs(d['limited_rate'] - sum(s['stats']['limited']['rate_pl_per_hour']) / 5) < 1e-12
    return s


def test_expected_picture():
    s = both(table())
    z = s['stats']
    assert abs(z['limited']['rate_pl_per_hour'][0] - 17. / 1.6) < 1e-12 and abs(z['early']['water_64'][0] - 22. * (16.625 - 9.2)) < 1e-9
    assert z['early']['settled'][0] == 12. and z['early']['undecided_start'] == .5
    assert s['outcomes'] == dict.fromkeys(st.FORECASTS, True) and s['held'] == 11


def test_other_side():
    t = table(FLAT, clock=dict(rate=20.), limited=dict(rate=40., high=20), early=dict(rate=5., opened=14., share=.6, high=40, early_undecided=0))
    s = both(t)
    assert s['outcomes'] == dict(K1=True, K2=False, K3=False, K4=False, K5=False, K6=False, K7=False, K8=False, K9=False, K10=False, K11=False)


def test_unfinished_runs_leave_their_statements_unscored():
    t = table()
    t['clock', None, 1312] = run(dict(variant='clock', stage=None, seed=1312), error=True)
    t['early', 'late_R6', 1315] = run(dict(variant='early', stage='late_R6', seed=1315), GRADED, error=True)
    o = both(t)['outcomes']
    assert o['K1'] is False and o['K2'] is None and o['K9'] is None and o['K10'] is None
    assert all(o[k] is True for k in ('K3', 'K4', 'K5', 'K6', 'K7', 'K8', 'K11'))
