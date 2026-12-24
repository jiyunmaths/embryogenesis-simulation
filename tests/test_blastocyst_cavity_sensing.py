"""Fast tests of the cavity sensing study: jobs, gates and scoring."""
from benchmarks import blastocyst_cavity_sensing as cs

CELLS = [format(i, '06b') for i in range(64)]
BASE = [1] * 32 + [-1] * 32
FACE = CELLS[10:42]                      # 22 NANOG-high and 10 GATA6-high cells face the cavity


def run(job, rich=1., to_g=(), to_n=(), share=1., fail=False):
    none = job['arm'] == 'none'
    lab = list(BASE)
    for i in to_g:
        lab[i] = -1
    for i in to_n:
        lab[i] = 1
    snap = dict(t=42., addresses=CELLS, labels=lab, inner=[False] * 64, state=[[1., 1., 4.]] * 64, water=0. if none else 80.)
    out = dict(job=job, reached=42., cells=[snap], body_log=[],
               trace=[] if none else [dict(t=42., bodies=[dict(id=0, water=80., cells=FACE, near_um=3., far_um=20., pressure_pa=850.)])],
               ligand=[] if none else [dict(t=42., read=[4.] * 64, bodies=[dict(id=0, ligand=1., concentration=4. * rich)])])
    if fail:
        return dict(out, error='ValueError()')
    return dict(out, end=dict(t=42., water=snap['water'], wet=0 if none else 1, share=0. if none else share,
                              lead=[] if none else ['B00000'], counts=[lab.count(k) for k in (1, -1, 0)]),
                first=None if none else dict(t=19.9, event='open', pair=['a', 'b'], kind=1, radius=.5), opens=0 if none else 1,
                ledger=dict(residual_abs=0. if none else 1e-4, influx=0. if none else 230., efflux=0. if none else -6.), status=[],
                envelope_vol_error=1e-10, surface_area_max=0.)


def table(**by_arm):
    return {cs.key(j): run(j, **by_arm.get(j['arm'], {})) for j in cs.jobs()}


def test_jobs():
    js = cs.jobs()
    assert len(js) == 30 and len({cs.name(j) for j in js}) == 30
    s = cs.settings(dict(arm='apical_no_uptake', seed=1))
    assert (s['cavity_sensing'], s['cavity_secretion'], s['cavity_exchange'], s['cavity_uptake']) == (5., 5., .1, False)
    assert 'cavity_uptake' not in cs.settings(dict(arm='apical', seed=1))
    assert cs.settings(dict(arm='face_only', seed=1))['cavity_sensing'] == 5. and 'cavity_secretion' not in cs.settings(dict(arm='face_only', seed=1))
    assert cs.settings(dict(arm='even', seed=1))['cavity_sensing'] == 1.
    assert cs.settings(dict(arm='plain', seed=1))['cavity_ligand'] == 'compartment'


def test_cavity_lined_by_converted_cells():
    out = cs.score(table(apical=dict(rich=1.1), apical_no_uptake=dict(rich=1.5, to_g=range(10, 30))))
    o, s = out['outcomes'], out['stats']
    assert all(o.values()) and out['scored'] == 10
    assert s['changed_apical_no_uptake'][1311] == 20 and tuple(s['lining_apical_no_uptake'][1311]) == (30 / 32, 22 / 32)


def test_other_outcomes():
    out = cs.score(table(plain=dict(to_g=(11,)), even=dict(to_g=(11, 12, 13)), face_only=dict(to_n=(40, 41, 45)),
                         apical=dict(rich=1.6, to_g=(11, 12, 13)), apical_no_uptake=dict(rich=1.5, to_g=(2, 11, 12), to_n=(50,))))
    o = out['outcomes']
    assert [o[k] for k in ('D2', 'D3', 'D4', 'D7', 'D8', 'D9')] == [False] * 6 and o['D5'] and o['D6'] and o['D1']
    o = cs.score(table(apical_no_uptake=dict(rich=1.1)))['outcomes']
    assert (o['D5'], o['D6'], o['D7'], o['D10']) == (False, False, False, False) and o['D8'] is True
    o = cs.score(table(apical_no_uptake=dict(rich=1.5, to_n=range(32, 42))))['outcomes']
    assert o['D7'] is False and o['D10'] is False and o['D6'] is True


def test_gates():
    t = table()
    t[('apical', 1312)] = run(dict(arm='apical', seed=1312), fail=True)
    t[('even', 1313)] = run(dict(arm='even', seed=1313), share=.5)
    o = cs.score(t)['outcomes']
    assert o['D1'] is False and o['D9'] is None and o['D8'] is None and o['D3'] is None and o['D2'] is True and o['D4'] is True
    t = table(); t[('none', 1311)]['end']['water'] = .2
    o = cs.score(t)['outcomes']
    assert o['D2'] is None and o['D6'] is None and o['D5'] is not None
