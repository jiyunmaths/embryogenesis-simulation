"""Fast tests of the cavity ligand compartment study: jobs, gates and scoring."""
from benchmarks import blastocyst_cavity_ligand_compartment as cl

CELLS = [format(i, '06b') for i in range(64)]
BASE = [1] * 32 + [-1] * 32


def run(job, flip=0, to=0, ligand=1., cavity=1., water=38.):
    """Labels equal BASE except the first ``flip`` GATA6-high cells, which become ``to``."""
    arm = job['arm']
    labels = list(BASE)
    for i in range(32, 32 + flip):
        labels[i] = to
    none = arm == 'none'
    snap = dict(t=30., addresses=CELLS, labels=labels, inner=[False] * 64,
                state=[[1., 1., ligand * (1. + .01 * i)] for i in range(64)], water=0. if none else water)
    body = dict(id=0, water=water, cells=CELLS[20:50], near_um=4., far_um=27.)
    compartment = arm in ('stable', 'partial', 'decaying')
    return dict(job=job, end=dict(t=30., water=0. if none else water, wet=0 if none else 1, share=0. if none else 1.,
                                  lead=[] if none else ['B00000'], counts=[labels.count(k) for k in (1, -1, 0)]),
                first=None if none else dict(t=19.9, event='open', pair=['a', 'b'], kind=1, radius=.5), opens=0 if none else 1,
                body_log=[], cells=[snap], trace=[] if none else [dict(t=30., bodies=[body])],
                cavity_ligand=dict(t=30., bodies=[dict(id=0, ligand=1., concentration=cavity)]) if compartment else None,
                ledger=dict(residual_abs=0. if none else 4e-5, influx=0. if none else 103., efflux=0. if none else -2.), status=[],
                envelope_vol_error=1e-10, surface_area_max=0.)


def table(**by_arm):
    out = {}
    for j in cl.jobs():
        kw = dict(by_arm.get(j['arm'], {}))
        if j['arm'] == 'capacity' and 'flip' not in kw:
            kw['flip'] = cl.EARLIER[j['seed']]
        out[cl.key(j)] = run(j, **kw)
    return out


def test_jobs():
    js = cl.jobs()
    assert len(js) == 30 and len({cl.name(j) for j in js}) == 30
    assert cl.settings(dict(arm='stable', seed=1, dt=.125))['cavity_ligand'] == 'compartment'
    assert 'cavity_ligand_decay' not in cl.settings(dict(arm='stable', seed=1, dt=.125))
    assert cl.settings(dict(arm='decaying', seed=1, dt=.125))['cavity_ligand_decay'] == 1.
    assert 'cavity_ligand' not in cl.settings(dict(arm='capacity', seed=1, dt=.125))
    assert cl.settings(dict(arm='none', seed=1, dt=.125))['pump_stall_pa'] == 0.


def test_expected_pattern():
    out = cl.score(table(stable=dict(cavity=1.3), partial=dict(flip=2), decaying=dict(flip=5, ligand=.7)))
    o, s = out['outcomes'], out['stats']
    assert all(o.values()) and out['scored'] == 10
    assert s['changed_decaying'][1311] == 5 and s['decaying_transitions'] == {'-1>0': 25}
    assert s['ligand_ratio_decaying'][1312] < .71 and s['changed_stable_fine'][1315] == 0


def test_other_outcomes():
    out = cl.score(table(capacity=dict(flip=9), stable=dict(flip=4, ligand=.8, cavity=2.), partial=dict(flip=1),
                         decaying=dict(flip=30, to=1)))
    o = out['outcomes']
    assert (o['C2'], o['C3'], o['C5'], o['C6'], o['C8'], o['C9']) == (False,) * 6 and o['C4'] and o['C7'] and o['C10']
    t = table(decaying=dict(flip=0))
    o = cl.score(t)['outcomes']
    assert o['C4'] is False and o['C7'] is False
    t = table()
    t[('stable', 1313, .0625)] = run(dict(arm='stable', seed=1313, dt=.0625), flip=3)
    assert cl.score(t)['outcomes']['C10'] is False


def test_gates():
    t = table()
    t[('stable', 1312, .125)]['cavity_ligand'] = None
    o = cl.score(t)['outcomes']
    assert o['C1'] is False and o['C3'] is None and o['C6'] is None and o['C10'] is None and o['C2'] is True
    t = table()
    t[('none', 1312, .125)]['end']['water'] = .1
    o = cl.score(t)['outcomes']
    assert o['C1'] is False and all(v is None for k, v in o.items() if k != 'C1')
    t = table(); del t[('stable', 1311, .0625)]
    o = cl.score(t)['outcomes']
    assert o['C1'] is False and o['C10'] is None and o['C3'] is True
