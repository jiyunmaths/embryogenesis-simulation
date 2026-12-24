"""Scoring of the control-split study on made-up run tables, and agreement of the independent verifier with it."""
import importlib.util
from pathlib import Path

from benchmarks import control_split as st

spec = importlib.util.spec_from_file_location('verify', Path(st.VERIFIER))
verify = importlib.util.module_from_spec(spec)
spec.loader.exec_module(verify)

ADDR = [format(i, '06b') for i in range(64)]


def run(high, undecided=0, error=False, order=1):
    labels = ([1] * high + [0] * undecided + [-1] * (64 - high - undecided))[::order]
    out = dict(device='cuda:0', reached=st.END, cells=[dict(t=st.END, addresses=ADDR, labels=labels, inner=[i % 4 == 0 for i in range(64)])],
               history=[dict(t=10., counts=[0, 0, 64]), dict(t=st.END, counts=[high, 64 - high - undecided, undecided])])
    return dict(out, error='boom') if error else out


def table(counts, **special):
    return {(v, k): special.get(f'{v}_{k}', run(counts[v])) for v in st.VARIANTS for k in st.SEEDS}


STEPS = dict(g070=64, g085=32, g0925=32, base=32, g1075=28, g115=24, g130=24, g150=16, x3=32, cue0=32)
REF = lambda k: dict(zip(ADDR, run(32)['cells'][0]['labels']))


def both(t, reference=REF):
    s = st.score(t, reference)
    assert verify.outcomes(t, reference) == s['outcomes'] and abs(verify.brier(s['outcomes']) - s['brier']) < 1e-12
    return s


def test_stepwise_picture():
    s = both(table(STEPS))
    o, z = s['outcomes'], s['stats']
    assert z['fraction']['g115'] == .375 and z['by_history']['base'][0]['pure_founders'] == 4
    assert z['by_history']['g1075'][0]['pure_founders'] == 3 and z['by_history']['base'][0]['inner_fraction'] == .5
    assert o == dict(C1=True, C2=True, C3=True, C4=True, C5=True, C6=True, C7=True, C8=True, C9=True, C10=True)
    assert s['scored'] == 10 and s['held'] == 7                       # C6, C9 and C10 true against forecasts below one half


def test_other_side():
    flat = dict(STEPS, g070=40, g115=32, g1075=36, g130=31, g150=31, x3=40)
    s = both(table(flat, base_1313=run(32, order=-1), cue0_1315=run(30, undecided=2)))
    o = s['outcomes']
    assert o == dict(C1=True, C2=False, C3=False, C4=False, C5=False, C6=False, C7=False, C8=False, C9=False, C10=False)
    assert s['stats']['base_matches_cpu'] == [True, True, False, True, True]


def test_incomplete_runs_leave_statements_unscored():
    t = table(STEPS, g115_1312=run(24, error=True))
    del t['x3', 1314]
    s = both(t)
    o = s['outcomes']
    assert o['C1'] is False and o['C2'] is True and o['C7'] is True
    assert all(o[k] is None for k in ('C3', 'C4', 'C5', 'C6', 'C8', 'C9', 'C10'))
    assert s['stats']['complete'] == 48 and sorted(map(tuple, s['stats']['incomplete'])) == [('g115', 1312), ('x3', 1314)]
