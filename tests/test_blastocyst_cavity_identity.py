"""Fast tests of the cavity-to-identity study: jobs, gates and scoring."""
from benchmarks import blastocyst_cavity_identity as ci

CELLS = [format(i, '06b') for i in range(64)]
BASE = [1] * 30 + [-1] * 24 + [0] * 10


def run(job, flip=(), ligand=1., early=None, late_from=25., facing=range(0, 30), water=38.):
    """A run whose labels equal BASE except cells in ``flip`` (set to 1) from time ``late_from`` on."""
    none = job['arm'] == 'none'
    snaps = []
    for t in (19., 20., 25., 30.):
        labels = list(BASE if early is None or t > 20. else early)
        if t >= late_from:
            for i in flip:
                labels[i] = 1
        w = 0. if none else {19.: 0., 20.: .1, 25.: water / 2, 30.: water}[t]
        snaps.append(dict(t=t, addresses=CELLS, labels=labels, inner=[False] * 64, state=[[1., 1., ligand]] * 64, water=w))
    counts = [sum(v == k for v in snaps[-1]['labels']) for k in (1, -1, 0)]
    body = dict(id=0, water=water, cells=[CELLS[i] for i in facing], near_um=4., far_um=27.)
    return dict(job=job, end=dict(t=30., water=0. if none else water, wet=0 if none else 1, share=0. if none else 1.,
                                  lead=[] if none else ['B00000'], counts=counts),
                first=None if none else dict(t=19.9, event='open', pair=['a', 'b'], kind=1, radius=.5), opens=0 if none else 1,
                body_log=[], cells=snaps, trace=[] if none else [dict(t=30., bodies=[body])],
                ledger=dict(residual_abs=0. if none else 4e-5, influx=0. if none else 103., efflux=0. if none else -2.), status=[],
                envelope_vol_error=1e-10, surface_area_max=0.)


def table(**by_arm):
    return {ci.key(j): run(j, **by_arm.get(j['arm'], {})) for j in ci.jobs()}


def test_jobs():
    js = ci.jobs()
    assert len(js) == 30 and len({ci.name(j) for j in js}) == 30
    assert ci.settings(dict(arm='none', seed=1, dt=.125))['pump_stall_pa'] == 0.
    assert ci.settings(dict(arm='small', seed=1, dt=.125))['envelope_law'] == 'spring'
    assert ci.settings(dict(arm='nocapacity', seed=1, dt=.125))['cavity_ligand_capacity'] == 0.
    assert ci.settings(dict(arm='cavity', seed=1, dt=.125)) == dict(seed_spread=.03, body_fraction=.8, envelope_law='shell',
                                                                    wall_tension_mN_m=.34)


def test_cavity_that_converts_facing_undecided_cells():
    flip = (0, 1, 54, 55, 56, 57)                      # two already N (no change), four undecided -> N; none of 54-57 faces
    out = ci.score(table(cavity=dict(flip=flip, ligand=.5), nocapacity=dict(flip=(54,))))
    o, s = out['outcomes'], out['stats']
    assert s['changed_cavity'][1311] == 4 and s['n_gain'][1311] == 4 and s['changed_nocapacity'][1311] == 1
    assert o['I1'] and o['I2'] and o['I3'] and o['I4'] and o['I5'] and o['I6'] and o['I7'] and o['I8'] and o['I10']
    assert o['I9'] is False and s['committed'] == 5 * 54 and s['committed_changed'] == 0
    assert s['transitions_none_to_cavity']['0>1'] == 20 and tuple(s['first_difference'][1311]) == (25., 19. * ci.WATER_PL)


def test_other_outcomes():
    out = ci.score(table(cavity=dict(flip=(30, 31, 32), ligand=.9, late_from=20.), small=dict(flip=(30, 31, 32)),
                         nocapacity=dict(flip=(30, 31, 32))))
    o = out['outcomes']
    # committed G cells converted early, as many without capacity, small cavity does the same, ligand barely falls
    assert (o['I2'], o['I3'], o['I5'], o['I6'], o['I10']) == (True, False, False, False, False)
    assert o['I8'] is True and out['stats']['committed_changed'] == 15       # 15 of 270 is under 10%
    assert o['I9'] is False
    out = ci.score(table(cavity=dict(flip=tuple(range(30, 54)))))
    assert out['outcomes']['I8'] is False and out['outcomes']['I9'] is False
    out = ci.score(table(cavity=dict(flip=(54, 55, 56), facing=range(40, 64))))
    assert out['outcomes']['I9'] is True


def test_gates():
    t = table()
    t[('none', 1312, .0625)]['end']['water'] = .1
    o = ci.score(t)['outcomes']
    assert o['I1'] is False and all(v is None for k, v in o.items() if k != 'I1')
    t = table()
    t[('small', 1312, .0625)]['status'] = ['integrator failed']
    t[('cavity', 1313, .125)]['end']['share'] = .5
    o = ci.score(t)['outcomes']
    assert o['I1'] is False and o['I3'] is None and o['I7'] is None and o['I2'] is False and o['I6'] is False
