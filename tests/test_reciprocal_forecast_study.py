"""Scoring of the reciprocal-forecast study on made-up run tables, and agreement of the independent verifier."""
import importlib.util
from pathlib import Path

from benchmarks import reciprocal_forecast as st

spec = importlib.util.spec_from_file_location('verify_reciprocal', Path(st.VERIFIER))
verify = importlib.util.module_from_spec(spec)
spec.loader.exec_module(verify)
WINDOWS = {s: list(st.window(s)) for s in st.STAGES}


def snap(t, high, low, n=100):
    return dict(t=t, addresses=[str(i) for i in range(n)], labels=[1] * high + [-1] * low + [0] * (n - high - low), inner=[i < 30 for i in range(n)])


def run(job, values, error=False):
    """values[arm] = [(NANOG-high, GATA6-high) per mark]; the control is 50:50 at every mark."""
    _, end, marks = st.plan(job)
    pairs = values.get(job['arm'], [(50, 50)] * len(marks))
    pairs = pairs if len(pairs) == len(marks) else [pairs[0]] * len(marks)
    out = dict(job=job, reached=end, planned_end=end, marks=marks, cells=[snap(t, *p) for t, p in zip(marks, pairs)], windows=WINDOWS,
               history=[dict(t=t, n=100, counts=[0, 0, 0], inner=30, water_pl=100., share=1.) for t in marks],
               end=dict(t=end, water=1., counts=[0, 0, 0]), opens=1, ledger=dict(influx=1., efflux=0., residual_abs=0.), status=[],
               envelope_vol_error=0., surface_area_max=0.)
    return dict(out, error='boom') if error else out


def table(values):
    return {st.key(j): run(j, values) for j in st.jobs()}


def both(t):
    s = st.score(t)
    o, d = verify.outcomes(t)
    assert o == s['outcomes'] and abs(verify.brier(o) - s['brier']) < 1e-12
    for stage in st.STAGES if d else ():
        assert abs(d['add-' + stage]['effect'] - s['stats']['predictions']['add-' + stage]['effect']) < 1e-12
    return s


def test_addition_converts_and_holds():
    values = {'add-' + s: [(50, 50), (0, 100)] for s in st.STAGES}
    values.update({'block-release': [(100, 0), (65, 35)], 'add-release': [(0, 100), (0, 100)], 'add-block': [(0, 100), (5, 95)]})
    s = both(table(values))
    assert s['outcomes'] == dict(R1=True, R2=True, R3=True, R4=True, R5=True, R6=True, R7=True)
    assert abs(s['stats']['predictions']['add-late_R6']['effect'] + .5) < 1e-12
    assert s['stats']['predictions']['block-release']['at_end']['inner'][0] == 1.


def test_other_side():
    values = {'add-' + s: [(50, 50), (30, 70)] for s in st.STAGES}
    values.update({'block-release': [(100, 0), (55, 20)], 'add-release': [(0, 100), (40, 60)], 'add-block': [(0, 100), (60, 40)]})
    assert both(table(values))['outcomes'] == dict(R1=True, R2=False, R3=False, R4=False, R5=False, R6=False, R7=False)


def test_failed_run_leaves_the_rest_unscored():
    t = table({})
    t['add-block', 1313] = run(dict(arm='add-block', seed=1313), {}, error=True)
    o = both(t)['outcomes']
    assert o['R1'] is False and all(o[k] is None for k in ('R2', 'R3', 'R4', 'R5', 'R6', 'R7'))
