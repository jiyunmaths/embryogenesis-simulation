"""Scoring of the 128-cell division study on made-up run tables, and agreement of the independent verifier."""
import importlib.util
from pathlib import Path

from benchmarks import division_128 as st

spec = importlib.util.spec_from_file_location('verify_division', Path(st.VERIFIER))
verify = importlib.util.module_from_spec(spec)
spec.loader.exec_module(verify)

OBS = {'041114_R5': dict(control=.29, treated=.97, effect=.68), '072814_R3P': dict(control=.42, treated=.82, effect=.40),
       '032514_R4': dict(control=.40, treated=.56, effect=.16), '051514_R3': dict(control=.51, treated=.74, effect=.23)}
WINDOWS = {s: list(st.window(s)) for s in st.STAGES}
A64 = [format(i, '06b') for i in range(64)]
A128 = [a + b for a in A64 for b in '01']
L64 = [1] * 32 + [-1] * 32
REF = {k: L64 for k in st.SEEDS}


def run(job, treated, flips=0, undecided=0, share=1., water=150., inner=33, error=False):
    """Controls: 64 cells until t = 17, 128 after; `flips` daughters of GATA6 lineages end NANOG-high."""
    if job['stage'] is None:
        marks = sorted({t for w in WINDOWS.values() for t in w} | {st.T64})
        late = [x for x in L64 for _ in '01']
        for i in range(flips):
            late[64 + 2 * i] = 1
        for i in range(undecided):
            late[2 * i] = 0
        cells = [dict(t=t, addresses=A64 if t < 17 else A128, labels=L64 if t < 17 else late, inner=[False] * (64 if t < 17 else 128)) for t in marks]
        n = 128
    else:
        marks = WINDOWS[job['stage']]
        cells = [dict(t=t, addresses=A128, labels=[1] * (2 * treated[job['stage']]) + [-1] * (128 - 2 * treated[job['stage']]), inner=[False] * 128) for t in marks]
        n = 128
    out = dict(job=job, device='cuda:0', reached=marks[-1], planned_end=marks[-1], marks=marks, cells=cells, windows=WINDOWS,
               history=[dict(t=marks[-1], n=n, counts=[64, 64, 0], inner=inner, water_pl=water, share=share)],
               end=dict(t=marks[-1], water=50., counts=[64, 64, 0]), opens=1, ledger=dict(influx=1., efflux=0., residual_abs=0.), status=[],
               envelope_vol_error=0., surface_area_max=0.)
    return dict(out, error='boom') if error else out


GRADED = {'041114_R5': 64, '072814_R3P': 55, '032514_R4': 42, '051514_R3': 44, 'late_R4': 38, 'late_R6': 34}
SWITCH = {'041114_R5': 60, '072814_R3P': 64, '032514_R4': 32, '051514_R3': 32, 'late_R4': 32, 'late_R6': 32}


def table(**kw):
    return {st.key(j): run(j, **{**dict(treated=GRADED), **kw}) for j in st.jobs()}


def both(t, ref=REF):
    s = st.score(t, OBS, ref)
    o, d = verify.outcomes(t, OBS, ref)
    assert o == s['outcomes'] and (verify.brier(o) is None or abs(verify.brier(o) - s['brier']) < 1e-12)
    if 'effect' in d:
        assert abs(d['effect'] - s['stats']['effect_mae']) < 1e-12
    if 'kept' in d:
        assert d['kept'] == (s['stats']['control']['lineages_kept'], s['stats']['control']['lineages'])
    return s


def test_clean_inheritance_and_graded_response():
    s = both(table())
    assert s['stats']['control']['lineages_kept'] == 320
    assert s['outcomes'] == dict(D1=True, D2=True, D3=True, D4=True, D5=True, D6=True, D7=True, D8=True, D9=True, D10=True, D11=True)


def test_other_side():
    s = both(table(treated=SWITCH, flips=10, undecided=2, share=.6, water=40., inner=20), ref={k: L64[::-1] for k in st.SEEDS})
    assert s['stats']['control']['lineages_kept'] == 5 * (64 - 10 - 2)
    assert s['outcomes'] == dict(D1=True, D2=False, D3=False, D4=False, D5=False, D6=False, D7=False, D8=False, D9=False, D10=False, D11=False)


def test_failed_treated_run_leaves_the_response_unscored():
    t = table()
    t['late_R4', 1313] = run(dict(stage='late_R4', seed=1313), GRADED, error=True)
    o = both(t)['outcomes']
    assert o['D1'] is False and o['D2'] is True and all(o[k] is None for k in ('D9', 'D10', 'D11'))
