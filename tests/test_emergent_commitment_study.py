"""Scoring of the emergent-commitment study on made-up run tables and observations, and agreement of the verifier."""
import importlib.util
from pathlib import Path

from benchmarks import emergent_commitment as st

spec = importlib.util.spec_from_file_location('verify_emergent', Path(st.VERIFIER))
verify = importlib.util.module_from_spec(spec)
spec.loader.exec_module(verify)

OBS = {'041114_R5': dict(control=.29, treated=.97, effect=.68), '072814_R3P': dict(control=.42, treated=.82, effect=.40),
       '032514_R4': dict(control=.40, treated=.56, effect=.16), '051514_R3': dict(control=.51, treated=.74, effect=.23)}
WINDOWS = {s: list(st.window(s)) for s in st.STAGES}
ADDR = [format(i, '06b') for i in range(64)]


def snap(t, high, undecided=0):
    return dict(t=t, addresses=ADDR, labels=[1] * high + [0] * undecided + [-1] * (64 - high - undecided), inner=[False] * 64)


def run(job, treated, control=32, late=2., step=0., undecided_end=0, error=False):
    """Untreated runs: GATA6-high cell i commits at 12 + step * (founder index) + late * (i % 4)."""
    if job['stage'] is None:
        marks = sorted({t for w in WINDOWS.values() for t in w})
        cells = [snap(t, control - undecided_end // 2, undecided_end) for t in marks]
        when = [12. + step * int(a[:2], 2) + late * (i % 4) for i, a in enumerate(ADDR)]
        trace = [dict(t=float(t), addresses=ADDR, memory=[1. if t >= w else 0. for w in when]) for t in range(8, 35)]
    else:
        marks = WINDOWS[job['stage']]
        cells, trace = [snap(marks[0], control), snap(marks[1], treated[job['stage']])], None
    out = dict(job=job, device='cuda:0', reached=marks[-1], planned_end=marks[-1], marks=marks, cells=cells, history=[], windows=WINDOWS,
               end=dict(t=marks[-1], water=50., counts=[32, 32, 0]), opens=1, ledger=dict(influx=1., efflux=0., residual_abs=0.), status=[],
               envelope_vol_error=0., surface_area_max=0.)
    if trace:
        out['trace'] = trace
    return dict(out, error='boom') if error else out


GRADED = {'041114_R5': 64, '072814_R3P': 55, '032514_R4': 42, '051514_R3': 44, 'late_R4': 38, 'late_R6': 34}
BETTER = dict(GRADED, **{'041114_R5': 64, '072814_R3P': 58, '032514_R4': 42, '051514_R3': 47})
SWITCH = {'041114_R5': 60, '072814_R3P': 64, '032514_R4': 32, '051514_R3': 32, 'late_R4': 32, 'late_R6': 32}


def table(per=None, **common):
    per = per or {}
    return {st.key(j): run(j, **{**dict(treated=GRADED), **common, **per.get(j['variant'], {})}) for j in st.jobs()}


def both(t):
    s = st.score(t, OBS)
    o, d = verify.outcomes(t, OBS)
    assert o == s['outcomes'] and (verify.brier(o) is None or abs(verify.brier(o) - s['brier']) < 1e-12)
    for v in d['effect']:
        assert abs(d['effect'][v] - s['stats']['effect_mae'][v]) < 1e-12
        assert abs(d['sd'][v] - sum(s['stats']['commit_spread'][v]['sd']) / 5) < 1e-9
        assert abs(d['within'][v] - sum(s['stats']['commit_spread'][v]['within']) / 5) < 1e-9
    return s


def test_spread_within_founders_and_graded_response():
    s = both(table(dict(d100t12=dict(treated=BETTER))))
    z = s['stats']['commit_spread']['d50t8']
    assert abs(z['within'][0] - (5.)**.5) < 1e-9 and abs(z['sd'][0] - (5.)**.5) < 1e-9 and z['never'][0] == 0
    assert s['outcomes'] == dict(E1=True, E2=True, E3=True, E4=True, E5=True, E6=True, E7=True, E8=True, E9=False, E10=True)


def test_other_side():
    s = both(table(dict(d100t12=dict(control=40, undecided_end=4)), treated=SWITCH, late=0., step=1.))
    z = s['stats']['commit_spread']['d100t8']
    assert z['within'][0] == 0. and z['sd'][0] > 0.
    assert s['outcomes'] == dict(E1=True, E2=False, E3=False, E4=False, E5=False, E6=False, E7=False, E8=False, E9=True, E10=False)


def test_incomplete_variant_leaves_its_statements_unscored():
    t = table()
    t['d100t8', 'late_R4', 1313] = run(dict(variant='d100t8', stage='late_R4', seed=1313), GRADED, error=True)
    o = both(t)['outcomes']
    assert o['E1'] is False and o['E3'] is True and all(o[k] is None for k in ('E2', 'E4', 'E5', 'E6', 'E7', 'E8', 'E9', 'E10'))
