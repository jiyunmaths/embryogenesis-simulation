"""Fast tests of the cavity enrichment and end-state study: jobs, gates and scoring."""
from benchmarks import blastocyst_cavity_enrichment_endstate as ce

CELLS = [format(i, '06b') for i in range(64)]
BASE = [1] * 32 + [-1] * 32
FACE = CELLS[20:50]


def run(job, rich=1., flip=0, late_flip=0, lift=1., water=(37., 105., 112.), near_far=(4., 14.), fail_at=None, share=1.):
    """Snapshots at t = 30, 46, 48.  ``flip`` GATA6-high cells become undecided at all times, ``late_flip`` more at 46 on."""
    none = job['arm'] == 'none'
    cells, trace, lig = [], [], []
    for t, w in zip((30., 46., 48.), water):
        if fail_at is not None and t > fail_at:
            break
        lab = list(BASE)
        for i in range(32, 32 + flip + (late_flip if t > 30. else 0)):
            lab[i] = 0
        state = [[1., 1., 2. * (lift if (c in FACE and BASE[i] == -1) else 1.)] for i, c in enumerate(CELLS)]
        cells.append(dict(t=t, addresses=CELLS, labels=lab, inner=[False] * 64, state=state, water=0. if none else w))
        if not none:
            mean = sum(s[2] for s, c in zip(state, CELLS) if c in FACE) / len(FACE)
            trace.append(dict(t=t, bodies=[dict(id=0, water=w, cells=FACE, near_um=near_far[0], far_um=near_far[1], pressure_pa=900.)]))
            lig.append(dict(t=t, bodies=[dict(id=0, ligand=1., concentration=rich * mean)]))
    out = dict(job=job, reached=cells[-1]['t'], cells=cells, trace=trace, ligand=lig, body_log=[])
    if fail_at is not None:
        return dict(out, error='ValueError()')
    last = cells[-1]
    return dict(out, end=dict(t=48., water=last['water'], wet=0 if none else 1, share=0. if none else share,
                              lead=[] if none else ['B00000'], counts=[last['labels'].count(k) for k in (1, -1, 0)]),
                first=None if none else dict(t=19.9, event='open', pair=['a', 'b'], kind=1, radius=.5), opens=0 if none else 1,
                ledger=dict(residual_abs=0. if none else 1e-4, influx=0. if none else 320., efflux=0. if none else -8.), status=[],
                envelope_vol_error=1e-10, surface_area_max=0.)


def table(**by_arm):
    return {ce.key(j): run(j, **by_arm.get(j['arm'], {})) for j in ce.jobs()}


EXPECTED = dict(iso=dict(rich=1.02), iso_slow=dict(rich=1.2), directed_slow=dict(rich=2., lift=1.3))


def test_jobs():
    js = ce.jobs()
    assert len(js) == 25 and len({ce.name(j) for j in js}) == 25
    s = ce.settings(dict(arm='plain', seed=1))
    assert s['cavity_ligand'] == 'compartment' and s['cavity_ligand_decay'] == 0. and 'cavity_secretion' not in s
    assert ce.settings(dict(arm='directed_slow', seed=1))['cavity_secretion'] == 5.
    assert ce.settings(dict(arm='iso_slow', seed=1))['cavity_exchange'] == .1
    assert ce.settings(dict(arm='none', seed=1))['pump_stall_pa'] == 0.


def test_expected_pattern():
    out = ce.score(table(**EXPECTED))
    o, s = out['outcomes'], out['stats']
    assert all(o.values()) and out['scored'] == 12
    assert abs(s['enrichment_30']['directed_slow'][1311] - 2.) < 1e-12 and s['changed_48_plain'][1312] == 0
    assert s['plain_water_pl_30_46_48'][1311][2] == 112. * ce.WATER_PL


def test_other_outcomes():
    out = ce.score(table(iso=dict(rich=1.3), iso_slow=dict(rich=1.2), directed_slow=dict(rich=1.1, flip=4, lift=.9),
                         plain=dict(water=(37., 111.5, 112.), near_far=(8., 14.), late_flip=3)))
    o = out['outcomes']
    assert [o[k] for k in ('N1', 'N2', 'N3', 'N4', 'N5', 'N9', 'N10', 'N11', 'N12')] == [False] * 9 and o['N8'] and o['N7'] and o['N6']
    o = ce.score(table(plain=dict(water=(37., 60., 62.)), none=dict(late_flip=1), **EXPECTED))['outcomes']
    assert o['N8'] is False and o['N7'] is False and o['N9'] is True


def test_a_run_that_fails_late_still_counts_at_30():
    t = table(**EXPECTED)
    t[('directed_slow', 1313)] = run(dict(arm='directed_slow', seed=1313), fail_at=46., rich=2., lift=1.3)
    t[('plain', 1311)] = run(dict(arm='plain', seed=1311), share=.5)
    o = ce.score(t)['outcomes']
    assert o['N6'] is False and o['N3'] is True and o['N4'] is True and o['N5'] is True and o['N12'] is None
    assert o['N8'] is None and o['N10'] is None and o['N7'] is True and o['N1'] is True
    t = table(**EXPECTED)
    t[('iso', 1313)] = run(dict(arm='iso', seed=1313), fail_at=20.) if False else dict(job=dict(arm='iso', seed=1313), reached=25., cells=[], trace=[], ligand=[], body_log=[], error='x')
    o = ce.score(t)['outcomes']
    assert o['N1'] is None and o['N2'] is None and o['N3'] is True
