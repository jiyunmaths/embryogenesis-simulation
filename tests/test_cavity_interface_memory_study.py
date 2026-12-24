"""Target rule and scorer of cavity-interface-memory-v1 on made-up runs (no outcome of the study)."""
from benchmarks import cavity_interface_memory as m

CELLS = ['0000', '0001', '0010', '0011', '0100', '0101']
LABELS = [-1, 1, -1, 1, -1, 1]
INNER = [False, False, True, True, False, False]
LINING = ['0000', '0001', '0010']
MEMORY = [.9, 0., .5, 0., .9, 0.]


def snap(t, cells=CELLS, labels=LABELS, split=False):
    if split:
        cells = [c + d for c in cells for d in '01']
        labels = [l for l in labels for _ in '01']
    n = len(cells)
    return dict(t=t, addresses=cells, labels=labels, inner=(INNER * 2)[:n] if not split else [i for i in INNER for _ in '01'],
                state=[[1., 1., 1.]] * n, memory=MEMORY if not split else [x for x in MEMORY for _ in '01'], lining=LINING)


def run(job, stop=None, end=None):
    out = dict(job=job, reached=m.END, planned_end=m.END, marks=[m.START, m.STOP, m.END], status=[], envelope_vol_error=0.,
               surface_area_max=0., ledger=dict(influx=1., efflux=0., residual_abs=0.), end=dict(t=m.END),
               history=[dict(water_pl=100.)], cells=[snap(m.START), snap(m.STOP, labels=stop or LABELS), snap(m.END, labels=end or LABELS, split=True)])
    return out


def test_target_rule_takes_one_per_fate_per_class_and_replays_lining(monkeypatch):
    monkeypatch.setattr(m.sc, 'division_times', lambda seed: {c: 24. for c in CELLS})
    control = run(dict(seed=1311, target=None, kind=None, replay=False))
    chosen = m.targets(control, 1311)
    got = [(t['target'], t['kind'], t['cls'], t['replay']) for t in chosen]
    assert got == [('0000', 'block', 'lining', False), ('0000', 'block', 'lining', True), ('0001', 'boost', 'lining', False),
                   ('0001', 'boost', 'lining', True), ('0010', 'block', 'inner', False), ('0011', 'boost', 'inner', False),
                   ('0100', 'block', 'outer', False), ('0101', 'boost', 'outer', False)]
    assert m.sham(chosen) == [dict(seed=1311, target='0000', kind='sham', cls='lining', replay=True)]


def test_scorer_on_made_up_runs(monkeypatch):
    monkeypatch.setattr(m.sc, 'division_times', lambda seed: {c: 24. for c in CELLS})
    controls = {k: run(dict(seed=k, target=None, kind=None, replay=False)) for k in m.SEEDS}
    planned = [t for k in m.SEEDS for t in m.targets(controls[k], k)]
    planned += m.sham(planned)
    runs = []
    for t in planned:
        i = CELLS.index(t['target'])
        stop, end = list(LABELS), list(LABELS)
        if t['kind'] == 'boost':                              # converts and holds
            stop[i] = end[i] = -1
        if t['kind'] == 'block' and t['cls'] == 'inner':      # memory .5: changes, then recovers
            stop[i] = 1
        runs.append(run(t, stop, end))
    s = m.score(controls, runs, planned)
    assert s['outcomes'] == dict(M1=True, M2=True, M3=True, M4=True, M5=True, M6=True, M7=True, M8=True, M9=True, M10=True)
    assert s['stats']['by_class']['inner'] == dict(block=['recovered'] * 5, boost=['held'] * 5)
    assert s['stats']['by_class']['lining']['block'] == ['resisted'] * 5 and len(s['stats']['pairs']) == 10
    runs[0]['error'] = 'x'
    assert m.score(controls, runs, planned)['outcomes']['M1'] is False
