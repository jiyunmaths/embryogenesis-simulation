"""Target rule, measurement and scoring of the single-cell challenge study on made-up runs; verifier agreement."""
import importlib.util
from pathlib import Path

from benchmarks import single_cell_challenge as st

spec = importlib.util.spec_from_file_location('verify_single', Path(st.VERIFIER))
verify = importlib.util.module_from_spec(spec)
spec.loader.exec_module(verify)

MARKS = [st.START, st.STOP, st.END]


def late(seed, count=6):
    when = st.division_times(seed)
    cells = sorted(a for a, t in when.items() if len(a) == 6 and t >= st.STOP + st.REST)
    return cells[:count]


def control(seed, undecided_end=0):
    """Eighty cells at the pulse: the late dividers plus fillers; late dividers alternate GATA6-high / NANOG-high."""
    cells = late(seed)
    lab = {a: (-1 if i % 2 == 0 else 1) for i, a in enumerate(cells)}
    filler = [format(i, '07b') for i in range(128) if not any(format(i, '07b').startswith(a) for a in cells)]
    early = cells + filler
    labels = [lab.get(a, 1) for a in early]
    final = [a + b for a in cells for b in '01'] + filler
    flab = [lab[a] for a in cells for _ in '01'] + [1] * len(filler)
    for i in range(undecided_end):
        flab[-1 - i] = 0
    snap = lambda t, ad, lb: dict(t=t, addresses=ad, labels=lb, inner=[i % 3 == 0 for i in range(len(ad))],
                                  state=[[2., 1., 1.] if x == 1 else [1., 2., 1.] for x in lb], memory=[.9 if i == 0 else .1 for i in range(len(ad))])
    return dict(job=dict(seed=seed, target=None, kind=None), reached=st.END, planned_end=st.END, marks=MARKS,
                cells=[snap(st.START, early, labels), snap(st.STOP, early, labels), snap(st.END, final, flab)],
                history=[dict(t=st.END, n=len(final), counts=[0, 0, 0], water_pl=400., share=1.)],
                end=dict(t=st.END, water=1., counts=[0, 0, 0]), opens=1, ledger=dict(influx=1., efflux=0., residual_abs=0.), status=[],
                envelope_vol_error=0., surface_area_max=0.)


def challenged(con, job, change, hold, split=False, others=0, water=400., error=False):
    import copy
    r = copy.deepcopy(con)
    r['job'] = dict(job)
    a = job['target']
    flip = -1 if job['kind'] == 'boost' else 1
    s, e = r['cells'][1], r['cells'][2]
    if change:
        i = s['addresses'].index(a)
        s['labels'][i] = flip
        s['state'][i] = [1., 3., 1.] if flip == -1 else [3., .5, 1.]
        if hold:
            for k, x in enumerate(e['addresses']):
                if x.startswith(a) and not (split and x.endswith('1')):
                    e['labels'][k] = flip
    for k in range(others):
        e['labels'][-1 - k] *= -1
    r['history'][-1]['water_pl'] = water
    return dict(r, error='boom') if error else r


def build(change=lambda t: True, hold=lambda t: True, **kw):
    controls = {k: control(k) for k in st.SEEDS}
    planned = [t for k in st.SEEDS for t in st.targets(controls[k], k)]
    runs = [challenged(controls[t['seed']], t, change(t), hold(t), **kw) for t in planned]
    return controls, runs, planned


def both(controls, runs, planned):
    s = st.score(controls, runs)
    o, rows = verify.outcomes(controls, runs, planned)
    assert o == s['outcomes'] and (verify.brier(o) is None or abs(verify.brier(o) - s['brier']) < 1e-12)
    for mine, theirs in zip(rows, s['stats']['rows']):
        assert (mine['changed'], mine['held'], mine['others'], mine['kids']) == (theirs['changed'], theirs['held'], theirs['bystanders'], theirs['daughters'])
        assert abs(mine['g'] - theirs['gata6_ratio']) < 1e-12 and mine['memory'] == theirs['memory_at_start']
    return s


def test_target_rule_takes_two_of_each_fate_inner_first():
    con = control(1311)
    chosen = st.targets(con, 1311)
    assert [t['kind'] for t in chosen] == ['block', 'block', 'boost', 'boost'] and len({t['target'] for t in chosen}) == 4
    first = con['cells'][0]
    inner = dict(zip(first['addresses'], first['inner']))
    label = dict(zip(first['addresses'], first['labels']))
    assert all(label[t['target']] == (-1 if t['kind'] == 'block' else 1) for t in chosen)
    able = [a for a in late(1311) if label[a] == -1]
    assert chosen[0]['target'] == sorted(able, key=lambda a: (not inner[a], a))[0]


def test_boost_holds_block_resisted_when_committed():
    # the cell with memory 0.9 (first late divider, GATA6-high) resists; other block targets change and hold
    controls, runs, planned = build(change=lambda t: t['kind'] == 'boost' or t['target'] != late(t['seed'])[0])
    s = both(controls, runs, planned)
    assert s['stats']['block_committed'] >= 1
    o = s['outcomes']
    assert o['C1'] and o['C2'] and o['C4'] and o['C5'] and o['C6'] and o['C7'] and o['C8'] and o['C9'] and o['C10']


def test_other_side():
    controls, runs, planned = build(change=lambda t: t['kind'] == 'block', hold=lambda t: False, others=3, water=300.)
    controls[1313]['cells'][2]['labels'][-1] = 0
    o = both(controls, runs, planned)['outcomes']
    assert o == dict(C1=True, C2=False, C3=False, C4=False, C5=None, C6=False, C7=True, C8=False, C9=False, C10=False)


def test_split_daughters_and_failed_run():
    controls, runs, planned = build(split=True)
    assert both(controls, runs, planned)['outcomes']['C7'] is False
    runs[0] = dict(runs[0], error='boom')
    o = both(controls, runs, planned)['outcomes']
    assert o['C1'] is False and o['C10'] is True and all(o[k] is None for k in ('C2', 'C3', 'C5', 'C7', 'C8', 'C9'))
