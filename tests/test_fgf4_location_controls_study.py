"""fgf4-location-controls-v1: each placement rule gives v1's weights (or R(v)) to the intended cells at the all-cell
total; nothing changes before compaction; the random keys are fixed per address; the 'icm' arm and the control run
v1's code exactly; the per-step records align and obey the rules; the scorer on made-up tables (no outcome)."""
import hashlib

import numpy as np
import pytest

from benchmarks import fgf4_location_controls as m
from benchmarks import fgf4_source_location as src
from benchmarks import trophectoderm_layer as tl
from embryo import pocket_body as pb
from embryo import reference_model as rm

ADDRS = ['00', '01', '10', '11']
LAYER = {'00': (1., .8, 0.), '01': (0., 0., .8), '10': (.5, .3, .1), '11': (.7, .5, .05)}


def toy(source, layer=LAYER, marks=(5.,)):
    out = m.ControlCavity(rm.params(1316, dt=.5, end=10.), source=source, marks=marks)
    out.layer = dict(layer)
    out.grn_addresses = list(ADDRS)
    out.grn_options = {}
    return out


@pytest.fixture
def seen(monkeypatch):
    rows = []

    def fake(self, vols, rates, g, cap, amounts, *a):
        rows.append(np.array(rates, float))
        return 'net', np.array([[2., 0., 0.], [1., 0., 0.], [1., 0., 0.], [.5, 0., 0.]]), None, 0.
    monkeypatch.setattr(pb.BodyCavity, 'grn_step', fake)
    return rows


RATES = np.array([[2., 1.], [4., 1.], [1., 1.], [3., 1.]])
VOLS = np.array([1., 2., 1., 1.])
AMOUNTS = np.array([[1., 0., 0.], [2., 0., 0.], [.5, 0., 0.], [2., 0., 0.]])            # NANOG concentrations 1, 1, .5, 2
G = np.array([[0., 1., 2., 0.], [1., 0., 0., 1.], [2., 0., 0., 1.], [0., 1., 1., 0.]])
CAP = np.array([.1, .2, .1, .1])
FLUX = RATES[:, 0] * np.array([1., 1., .5, 2.])


def step(model, t=4.5):
    return model.grn_step(VOLS, RATES, G, CAP, AMOUNTS, None, t, .5, None)


def expected(source):
    u, v = np.array([LAYER[a][1] for a in ADDRS]), np.array([LAYER[a][2] for a in ADDRS])
    w = tl.rep(u)
    if source == 'icm':
        placed = w
    elif source == 'te':
        placed = tl.rep(v)
    elif source == 'mirror':
        placed = np.empty(4)
        placed[np.argsort(-u)] = np.sort(w)[::-1]
    else:
        keys = [m.rank_key(a, m.SALT[source]) for a in ADDRS]
        placed = np.empty(4)
        placed[np.argsort(keys)] = np.sort(w)[::-1]
    return placed * FLUX.sum() / (FLUX @ placed)


@pytest.mark.parametrize('source', ['icm', 'mirror', 'te', 'rand1', 'rand2'])
def test_placement_rules(seen, source):
    model = toy(source)
    assert step(model)[0] == 'net' and model.fgf_steps == 1
    factor = expected(source)
    assert np.allclose(seen[-1][:, 0], RATES[:, 0] * factor, rtol=1e-12) and np.array_equal(seen[-1][:, 1], RATES[:, 1])
    assert np.isclose(seen[-1][:, 0] @ np.array([1., 1., .5, 2.]), FLUX.sum())           # the all-cell total at the step start
    if source != 'te':                                                                     # v1's weights, only placed elsewhere
        w = tl.rep(np.array([LAYER[a][1] for a in ADDRS]))
        assert np.allclose(np.sort(factor / factor.max()), np.sort(w / w.max()))
    row = model.step_trace[-1]
    assert row['t'] == 5. and row['addresses'] == ADDRS and np.allclose(row['factor'], factor, rtol=1e-12)
    assert row['u'] == [LAYER[a][1] for a in ADDRS] and row['v'] == [LAYER[a][2] for a in ADDRS]
    assert 'cells' in model.source_trace[-1] and np.allclose(model.source_trace[-1]['cells']['factor'], factor)
    assert np.array_equal(RATES, [[2., 1.], [4., 1.], [1., 1.], [3., 1.]])                # stored capacities untouched


def test_icm_arm_is_v1s_rule_and_control_records_only(seen):
    a, b = toy('icm'), src.SourceCavity(rm.params(1316, dt=.5, end=10.), source='icm', marks=(5.,))
    b.layer, b.grn_addresses, b.grn_options = dict(LAYER), list(ADDRS), {}
    step(a)
    step(b)
    assert np.array_equal(seen[-2], seen[-1])
    assert {k: v for k, v in a.source_trace[-1].items() if k != 'cells'} == {k: v for k, v in b.source_trace[-1].items() if k != 'cells'}
    plain = toy(None, marks=())
    step(plain)
    assert np.array_equal(seen[-1], RATES) and plain.fgf_steps == 0 and plain.step_trace[-1]['factor'] == [1.] * 4


@pytest.mark.parametrize('source', ['icm', 'mirror', 'te', 'rand1', 'rand2'])
def test_exactly_one_before_compaction(seen, source):
    flat = toy(source, layer={a: (1., 0., 0.) for a in ADDRS}, marks=())
    step(flat, t=4.)
    assert np.array_equal(seen[-1], RATES) and flat.source_trace[-1]['scale'] == 1. and flat.step_trace[-1]['factor'] == [1.] * 4


def test_unknown_source():
    with pytest.raises(ValueError):
        m.ControlCavity(rm.params(1316, dt=.5, end=10.), source='milli')


def test_new_attributes_shadow_nothing():
    """The build check found an attribute named 'record' hiding the pocket body's record() at t = 18."""
    plain = src.SourceCavity(rm.params(1316, dt=.5, end=10.))
    new = m.ControlCavity(rm.params(1316, dt=.5, end=10.))
    added = set(vars(new)) - set(vars(plain))
    assert added == {'record_until', 'step_trace', 'last'}
    assert not any(hasattr(src.SourceCavity, a) for a in added)


def test_rank_keys():
    assert m.rank_key('0101', 'x') == int.from_bytes(hashlib.blake2b(b'x|0101', digest_size=8).digest(), 'big')
    addrs = [format(i, '05b') for i in range(32)]
    one = sorted(addrs, key=lambda a: m.rank_key(a, m.SALT['rand1']))
    two = sorted(addrs, key=lambda a: m.rank_key(a, m.SALT['rand2']))
    assert one != two and sorted(one) == sorted(two) == addrs
    w = np.linspace(.1, 1., 32)                                                            # the assignment follows the address,
    perm = np.random.default_rng(0).permutation(32)                                        # not the cell's position in the list
    order = lambda aa: sorted(range(len(aa)), key=lambda i: m.rank_key(aa[i], m.SALT['rand1']))
    a = dict(zip(addrs, m.place(w, order(addrs))))
    shuffled = [addrs[i] for i in perm]
    b = dict(zip(shuffled, m.place(w[perm], order(shuffled))))
    assert a == b


# ----------------------------------------------------------------------------- the model, short runs (history 1316)
def kw():
    out = dict(dt=.5, **m.CLOCKS[m.CLOCK])
    out['activate'] = round(out['activate'] / .5) * .5 if 'activate' in out else None
    return {k: v for k, v in out.items() if v is not None}


def geometry(s):
    return [s['seal'], s['env_axis'], s['cell_axis'], s['contact_conductance']]


def test_replay_arms_run_v1s_code():
    for source in (None, 'icm'):
        old = src.SourceCavity(rm.params(1316, end=7.5, **kw()), beta=m.CH['beta'], inherit=m.CH['inherit'], k=m.CH['k'], source=source).run()
        new = m.ControlCavity(rm.params(1316, end=7.5, **kw()), beta=m.CH['beta'], inherit=m.CH['inherit'], k=m.CH['k'], source=source).run()
        assert len(old['snapshots']) == len(new['snapshots'])
        for x, y in zip(old['snapshots'], new['snapshots']):
            assert x['addresses'] == y['addresses'] and x['labels'] == y['labels'] and x['state'] == y['state'] and geometry(x) == geometry(y)


@pytest.mark.parametrize('source', ['mirror', 'te', 'rand1'])
def test_records_align_and_obey_the_rule(source):
    arm = next(a for a, s in m.ARMS.items() if s == source)
    model = m.ControlCavity(rm.params(1316, end=7.5, **kw()), beta=m.CH['beta'], inherit=m.CH['inherit'], k=m.CH['k'], source=source, marks=(7.,))
    result = model.run()
    out = m.summarize(dict(arm=arm, clock=m.CLOCK, seed=1316), result, model, None, 'cpu', marks=(7.,))
    assert out['steps_aligned'] and len(out['step_cells']) == len(result['snapshots'])
    assert all(len(s['factor']) == len(s['addresses']) == len(s['labels']) == len(s['sensed']) for s in out['step_cells'])
    m.check_rules(arm, out)
    late = [s for s in out['step_cells'] if s['t'] > tl.T_C]
    assert late and any(np.ptp(s['factor']) > 0. for s in late)


# ----------------------------------------------------------------------------- the scorer on made-up records
ADDR64 = [format(i, '06b') for i in range(64)]
BASE = [1] * 10 + [-1] * 10 + [1] * 22 + [-1] * 22          # cells 0-19 ICM (10 N, 10 G); 20-63 TE (22 N, 22 G)
STEPS = (5., 8., 9.125, 10., 11., 12.125, 18.625, 28.125, 34.5)


def fake_run(arm, seed, labels=BASE, t90=9.125, factor=None, unclean=False, icm=20):
    labels = list(labels)
    u = [0.] * icm + [.8] * (64 - icm)
    v = [.8] * icm + [0.] * (64 - icm)
    factor = factor or [1.] * 64
    counts = lambda t: [labels.count(1), labels.count(-1), labels.count(0)] if t >= t90 else [0, 0, 64]
    cell = lambda t: dict(t=t, addresses=ADDR64, inner=[i < icm for i in range(64)], labels=labels, u=u, v=v, y=[0.] * 64)
    hist = lambda t: dict(t=t, icm=1., te=1., un=None, inner=1., outer=1., all=1., cv=.05, scale=1., share=1., mismatch=0., start_total=1., end_total=1.)
    tag = ''.join('N' if x == 1 else ('G' if x == -1 else '.') for x in labels)
    steps = [dict(t=t, addresses=ADDR64, labels=tag, factor=factor, sensed=[1.] * 64, u=u, v=v) for t in STEPS if t <= m.T_REC]
    return dict(job=dict(arm=arm, clock=m.CLOCK, seed=seed), reached=34.5, planned_end=34.5, status=['x'] if unclean else [],
                ledger=dict(influx=1., efflux=0., residual_abs=0.), envelope_vol_error=0., surface_area_max=0.,
                layer_aligned=True, levels_aligned=True, steps_aligned=True, layer_cells=[cell(t) for t in m.MARKS],
                layer_steps=[dict(t=t, addresses=ADDR64, inner='1' * icm + '0' * (64 - icm), cls='I' * icm + 'T' * (64 - icm)) for t in STEPS],
                history=[dict(t=t, counts=counts(t), water_pl=400.) for t in STEPS], fgf_history=[hist(t) for t in STEPS],
                step_cells=steps, fgf_steps=0 if m.ARMS[arm] is None else 1, mismatch=dict(n=1, p99=.001, max=.001),
                window_scale=dict(n=1, min=1., mean=1., max=1.))


def flip(labels, cells, to):
    out = list(labels)
    for i in cells:
        out[i] = to
    return out


def table(**arms):
    return {m.key(dict(arm=a, clock=m.CLOCK, seed=k)): fake_run(a, k, **arms.get(a, {})) for a in m.ARMS for k in m.SEEDS}


def test_scorer():
    location = table(rad_icmsrc=dict(labels=flip(BASE, (0, 1), -1)), rad_mirror=dict(labels=flip(BASE, (10, 11), 1)),
                     rad_tesrc=dict(labels=flip(BASE, (12,), 1)))
    old = {(a, k): location[m.key(dict(arm=a, clock=m.CLOCK, seed=k))] for a in m.V1_ARMS for k in m.SEEDS}
    first = m.score(location, old=old)
    assert first['outcomes'] == dict(C1=True, C2=True, C3=True, C4=False, C5=True, C6=True, C7=True, C8=True, C9=False, C10=False)
    assert first['stats']['rad_icmsrc']['changed']['18.625'] == [2] * 5 and first['stats']['random_changed_runs'] == 0
    assert np.allclose(first['stats']['rad_icmsrc']['dshare'], -.1) and first['stats']['rad_mirror']['distance_64'] == [4] * 5
    fac = [2. if i in (0, 1) else (.5 if i in (42, 43) else 1.) for i in range(64)]
    moved = flip(flip(BASE, (0, 1), -1), (42, 43), 1)
    generic = table(rad_rand1=dict(labels=moved, factor=fac, t90=10.), rad_rand2=dict(labels=moved, factor=fac, t90=11., unclean=True),
                    rad_tesrc=dict(labels=flip(BASE, range(20), 0)))
    summary = m.score(generic, old=old)
    assert summary['outcomes'] == dict(C1=False, C2=True, C3=False, C4=True, C5=False, C6=False, C7=False, C8=False, C9=True, C10=True)
    dose = summary['stats']['random_dose']
    assert dose['towards_gata6'] == dict(n=20, mean=2.) and dose['towards_nanog'] == dict(n=20, mean=.5)
    assert summary['stats']['rad_tesrc']['dshare'] == [None] * 5 and summary['stats']['rad_rand1']['delay_90'] == [.875] * 5
    assert summary['scored'] == 10 and summary['stats']['unclean'] == sorted(f'rad_rand2-{m.CLOCK}-{k}' for k in m.SEEDS)
