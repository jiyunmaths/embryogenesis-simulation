"""fgf4-own-signal-v1: the added own-read term follows each mode's rule; with no term the network runs the parent's code;
the Jacobian matches finite differences; K is the field's steady state; on a real network the quasi-static local own
read matches the field's response within one step; the placement is the controls study's; the scorer on made-up
tables (no outcome)."""
import numpy as np
import pytest
from scipy.linalg import expm

from benchmarks import fgf4_location_controls as ctl
from benchmarks import fgf4_own_signal as m
from benchmarks import trophectoderm_layer as tl
from embryo import live_cavity as lc
from embryo import pocket_body as pb
from embryo import reference_model as rm

CFG = lc.CFG


def toy_network(cls=pb.RoutedNetwork, n=4, bodies=1, seed=0):
    rng = np.random.default_rng(seed)
    m_ = n + bodies
    g = rng.uniform(.5, 2., (m_, m_)) * (rng.uniform(size=(m_, m_)) < .7)
    g = np.triu(g, 1)
    g = g + g.T
    g[:n, :n] += np.diag(np.ones(n - 1), 1) + np.diag(np.ones(n - 1), -1)          # connected cell sites
    vols = rng.uniform(.8, 1.2, n)
    cap = np.r_[CFG['eta'] * vols, rng.uniform(.05, .2, bodies)]
    decay = np.r_[np.full(n, CFG['theta']), np.zeros(bodies)]
    net = cls(vols, cap, g, np.arange(n), rng.uniform(.5, 2., n), rng.uniform(.1, .5, n), decay, CFG['length_squared'],
              alpha=CFG['alpha'], K=CFG['K'], tau_g=CFG['tau_g'], tau_f=CFG['tau_f'])
    share = rng.uniform(0., .3, (n, bodies))
    look = rng.uniform(0., .3, (n, bodies))
    sense = np.hstack((np.diag(1. - look.sum(axis=1)), look))
    net_route = np.vstack((np.diag(1. - share.sum(axis=1)), share.T))
    state = np.r_[vols * rng.uniform(.5, 1.5, n), vols * rng.uniform(.2, 1., n), cap * rng.uniform(.5, 1.5, m_)]
    return net, net_route, sense, state


class Holder:
    """Stands in for the model while a network is built outside a model step."""

    def __init__(self, mode, factor, base):
        self.own_mode, self.own_factor, self.own_base, self.own_built, self.own_net = mode, factor, base, 0, None
    own_kappa = m.OwnSignalCavity.own_kappa


def built(mode, factor=None, gain=1., offset=0., seed=0):
    net, route, sense, state = toy_network(m.OwnReadNetwork, seed=seed)
    factor = np.array([1.8, .4, 1., 1.3]) if factor is None else factor
    holder = Holder(mode, factor, net.secretion.copy())
    m._ACTIVE.append(holder)
    try:
        net.with_route(route, sense, sense)
    finally:
        m._ACTIVE.pop()
    net.gain, net.offset = gain, offset
    return net, holder, route, sense, state


def test_modes_validation():
    p = rm.params(1316, dt=.5, end=10.)
    for source, mode in ((None, 'x'), ('icm', 'blind'), (None, 'self'), (None, 'field')):
        with pytest.raises(ValueError):
            m.OwnSignalCavity(p, source=source, mode=mode)
    for source, mode in m.ARMS.values():
        m.OwnSignalCavity(p, source=source, mode=mode)


def test_new_attributes_shadow_nothing():
    plain = ctl.ControlCavity(rm.params(1316, dt=.5, end=10.))
    new = m.OwnSignalCavity(rm.params(1316, dt=.5, end=10.))
    added = set(vars(new)) - set(vars(plain))
    assert added == {'own_mode', 'own_trace', 'own_built', 'own_factor', 'own_base', 'own_net'}
    assert not any(hasattr(ctl.ControlCavity, a) for a in added) and not hasattr(ctl.ControlCavity, 'own_kappa')
    assert not hasattr(pb.RoutedNetwork, 'level') and not hasattr(pb.RoutedNetwork, 'kappa')


@pytest.mark.parametrize('mode', m.MODES)
def test_kappa_rule(mode):
    net, holder, *_ = built(mode)
    K, local = m.self_coupling(net)
    f, s = holder.own_factor, holder.own_base
    want = dict(full=0. * s, field=-local * (f - 1.) * s, self=local * (f - 1.) * s, blind=-local * s)[mode]
    assert np.array_equal(net.kappa, want) and holder.own_built == 1 and np.array_equal(holder.own_net[1], local)
    assert np.all(local > 0.)
    d = np.diag(K)
    assert np.allclose(local, [d[c] - np.mean(np.delete(K[:, c], c)) for c in range(4)], rtol=1e-12)


def test_full_mode_runs_the_parent_code():
    net, holder, route, sense, state = built('full', gain=np.array([1., .9, 1.1, 1.]), offset=np.array([0., .1, 0., .2]))
    old, *_ = toy_network(pb.RoutedNetwork)
    old.with_route(route, sense, sense)
    old.gain, old.offset = net.gain, net.offset
    assert np.array_equal(net.rhs(state), old.rhs(state)) and np.array_equal(net.jacobian(state), old.jacobian(state))


@pytest.mark.parametrize('mode', ['field', 'self', 'blind'])
def test_added_term_and_jacobian(mode):
    gain, offset = np.array([1., .9, 1.1, 1.]), np.array([0., .1, 0., .2])
    net, holder, route, sense, state = built(mode, gain=gain, offset=offset)
    old, *_ = toy_network(pb.RoutedNetwork)
    old.with_route(route, sense, sense)
    old.gain, old.offset = gain, offset
    n = 4
    y = net.concentrations(state)
    N, F = y[:n], y[2 * n:]
    assert np.allclose(net.level(F, N), gain * (sense @ F + net.kappa * N) + offset, rtol=1e-14)
    shifted = net.rhs(state)
    assert np.array_equal(shifted[2 * n:], old.rhs(state)[2 * n:])                       # the field is untouched
    assert not np.allclose(shifted[:2 * n], old.rhs(state)[:2 * n])
    J, h = net.jacobian(state), 1e-7
    num = np.column_stack([(net.rhs(state + h * e) - net.rhs(state - h * e)) / (2 * h) for e in np.eye(len(state))])
    assert np.allclose(J, num, rtol=1e-5, atol=1e-7 * np.abs(num).max())


def test_coupling_is_the_field_steady_state():
    net, holder, route, sense, state = built('full')
    K, _ = m.self_coupling(net)
    n, N = 4, net.concentrations(state)[:4]
    loss = net.capacities * net.bulk_decay + net.receptor.T @ net.uptake
    F = np.linalg.solve(np.diag(loss) + net.length_squared * net.laplacian, route @ (net.secretion * N))
    q = np.r_[state[:2 * n], F * net.capacities]
    assert np.allclose(net.rhs(q)[2 * n:], 0., atol=1e-12 * np.abs(net.secretion * N).max())
    assert np.allclose(sense @ F, K @ (net.secretion * N), rtol=1e-12)


# ----------------------------------------------------------------------------- the model, short runs (history 1316)
def kw():
    out = dict(dt=.5, **m.CLOCKS[m.CLOCK])
    out['activate'] = round(out['activate'] / .5) * .5 if 'activate' in out else None
    return {k: v for k, v in out.items() if v is not None}


def model(source, mode, end=7.5, marks=(7.,)):
    return m.OwnSignalCavity(rm.params(1316, end=end, **kw()), beta=m.CH['beta'], inherit=m.CH['inherit'], k=m.CH['k'],
                             source=source, mode=mode, marks=marks)


def geometry(s):
    return [s['seal'], s['env_axis'], s['cell_axis'], s['contact_conductance']]


def test_full_arms_run_the_controls_code():
    for source in (None, 'rand1'):
        old = ctl.ControlCavity(rm.params(1316, end=7.5, **kw()), beta=m.CH['beta'], inherit=m.CH['inherit'], k=m.CH['k'], source=source).run()
        new = model(source, 'full').run()
        assert len(old['snapshots']) == len(new['snapshots'])
        for x, y in zip(old['snapshots'], new['snapshots']):
            assert x['addresses'] == y['addresses'] and x['labels'] == y['labels'] and x['state'] == y['state'] and geometry(x) == geometry(y)


@pytest.mark.parametrize('arm', ['rad_blind', 'rad_rand1_self', 'rad_mirror_field'])
def test_records_align_and_obey_the_rule(arm):
    source, mode = m.ARMS[arm]
    mod = model(source, mode)
    result = mod.run()
    out = m.summarize(dict(arm=arm, clock=m.CLOCK, seed=1316), result, mod, None, 'cpu', marks=(7.,))
    assert out['steps_aligned'] and out['own_aligned'] and out['own_built'] == len(result['snapshots'])
    assert all(len(s[k]) == len(s['addresses']) for s in out['step_cells'] for k in m.OWN_KEYS)
    m.check_terms(arm, out)
    late = [s for s in out['step_cells'] if s['t'] > tl.T_C]
    assert late and all(np.any(np.array(s['kappa']) != 0.) for s in late)
    if mode == 'self':                                                                    # the field kept the own secretion
        assert all(abs(r['mismatch']) < 1e-12 for r in mod.source_trace) and mod.fgf_steps > 0   # rounding only


def test_quasi_static_local_read_on_a_real_network(monkeypatch):
    """At t = 7.5 of history 1316 (32 cells): the field's own response to a step in one cell's secretion, local part
    (own site minus the mean of the others), after one study step (0.125) is k_c within 5% for every cell."""
    caught = []
    spy = m.OwnReadNetwork.with_route

    def keep(self, *a, **k):
        out = spy(self, *a, **k)
        caught.append(self)
        return out
    monkeypatch.setattr(m.OwnReadNetwork, 'with_route', keep)
    model('rand1', 'full', end=7.5).run()
    net = caught[-1]
    n = net.n
    K, local = m.self_coupling(net)
    tau = net.parameters['tau_f']
    loss = net.capacities * net.bulk_decay + net.receptor.T @ net.uptake
    A = -(np.diag(loss) + net.length_squared * net.laplacian) / net.capacities[None, :] / tau     # dQ/dt = A Q + b
    rates = np.sort(np.linalg.eigvals(A).real)[::-1]
    worst = 0.
    for c in range(n):
        b = net.route[:, c] / tau                                                          # unit extra s N of cell c
        dq = np.linalg.solve(A, (expm(A * m.DT) - np.eye(net.m)) @ b)
        dr = net.sense @ (dq / net.capacities)
        loc = dr[c] - np.mean(np.delete(dr, c))
        worst = max(worst, abs(loc / local[c] - 1.))
    print(f'n = {n}; slowest field rates {-rates[0]:.3g}, {-rates[1]:.3g} per unit; genes 1/tau_g = {1 / CFG["tau_g"]:.3g}; worst local error {worst:.2%}')
    assert n >= 16 and worst < .05


# ----------------------------------------------------------------------------- the scorer on made-up records
ADDR64 = [format(i, '06b') for i in range(64)]
BASE = [1] * 10 + [-1] * 10 + [1] * 22 + [-1] * 22          # cells 0-19 ICM (10 N, 10 G); 20-63 TE (22 N, 22 G)
STEPS = (5., 8., 9.125, 10., 11., 12.125, 18.625, 28.125, 34.5)


def fake_run(arm, seed, labels=BASE, t90=9.125, factor=None, icm=20):
    labels = list(labels)
    u = [0.] * icm + [.8] * (64 - icm)
    v = [.8] * icm + [0.] * (64 - icm)
    factor = factor or [1.] * 64
    counts = lambda t: [labels.count(1), labels.count(-1), labels.count(0)] if t >= t90 else [0, 0, 64]
    cell = lambda t: dict(t=t, addresses=ADDR64, inner=[i < icm for i in range(64)], labels=labels, u=u, v=v, y=[0.] * 64)
    hist = lambda t: dict(t=t, icm=1., te=1., un=None, inner=1., outer=1., all=1., cv=.05, scale=1., share=1., mismatch=0., start_total=1., end_total=1.)
    tag = ''.join('N' if x == 1 else ('G' if x == -1 else '.') for x in labels)
    own = dict(base=[1.] * 64, local=[.01] * 64, self_total=[.02] * 64, kappa=[0.] * 64, added=[0.] * 64,
               level=[1.] * 64, own_local=[.01] * 64, dev_self=[0.] * 64, dev_total=[0.] * 64)
    steps = [dict(t=t, addresses=ADDR64, labels=tag, factor=factor, sensed=[1.] * 64, u=u, v=v, **own) for t in STEPS if t <= m.T_REC]
    return dict(job=dict(arm=arm, clock=m.CLOCK, seed=seed), reached=34.5, planned_end=34.5, status=[],
                ledger=dict(influx=1., efflux=0., residual_abs=0.), envelope_vol_error=0., surface_area_max=0.,
                layer_aligned=True, levels_aligned=True, steps_aligned=True, own_aligned=True, own_built=276,
                layer_cells=[cell(t) for t in m.MARKS],
                layer_steps=[dict(t=t, addresses=ADDR64, inner='1' * icm + '0' * (64 - icm), cls='I' * icm + 'T' * (64 - icm)) for t in STEPS],
                history=[dict(t=t, counts=counts(t), water_pl=400.) for t in STEPS], fgf_history=[hist(t) for t in STEPS],
                step_cells=steps, fgf_steps=0 if m.ARMS[arm][0] is None else 1, mismatch=dict(n=1, p99=.001, max=.001),
                window_scale=dict(n=1, min=1., mean=1., max=1.))


def flip(labels, cells, to):
    out = list(labels)
    for i in cells:
        out[i] = to
    return out


def table(**arms):
    return {m.key(dict(arm=a, clock=m.CLOCK, seed=k)): fake_run(a, k, **arms.get(a, {})) for a in m.ARMS for k in m.SEEDS}


def old_of(t):
    return {(a, k): t[m.key(dict(arm=a, clock=m.CLOCK, seed=k))] for a in m.REPLAYS for k in m.SEEDS}


def test_scorer_nothing_moves():
    t = table()
    s = m.score(t, old=old_of(t))
    assert s['outcomes'] == dict(O1=True, O2=True, O3=False, O4=False, O5=False, O6=False, O7=True, O8=False, O9=False, O10=False, O11=False)
    assert s['scored'] == 11 and s['stats']['unclean'] == [] and s['stats']['split']['rand1']['changed']['self'] == [0] * 5


def test_scorer_own_route():
    fac = [2. if i in (0, 1) else (.5 if i in (42, 43) else 1.) for i in range(64)]
    moved = flip(flip(BASE, (0, 1), -1), (42, 43), 1)
    half = flip(BASE, (0,), -1)
    arms = {a: dict(labels=moved, factor=fac) for p in m.RANDOM for a in (m.SPLIT[p]['full'], m.SPLIT[p]['self'])}
    arms.update(rad_rand1_field=dict(labels=half, factor=fac), rad_icm_self=dict(labels=flip(BASE, range(5), -1), factor=fac),
                rad_blind=dict(labels=flip(BASE, (10, 11, 12), 1)))
    t = table(**arms)
    s = m.score(t, old=old_of(t))
    assert s['outcomes'] == dict(O1=True, O2=True, O3=True, O4=True, O5=True, O6=True, O7=False, O8=True, O9=True, O10=True, O11=False)
    st = s['stats']
    assert st['random_self_reproduced'] == dict(full=40, same=40, share=1.) and st['random_totals'] == dict(full=40, field=5, self=40)
    assert st['self_order']['towards_gata6']['n'] == 45 and np.isclose(st['self_order']['towards_gata6']['mean'], 75 / 45)
    assert st['self_order']['towards_nanog'] == dict(n=20, mean=.5)                      # icm cells 2-4 had exposure 1
    assert st['field_order']['towards_gata6'] == dict(n=5, mean=2.) and st['field_order']['towards_nanog'] == dict(n=0, mean=None)
    assert st['field_order']['cells'] == 5 and st['field_order']['share'] == 1. and np.isclose(st['self_order']['share'], 50 / 65)
    assert st['blind_moves'] == dict(to_nanog=15, to_gata6=0, to_unlabelled=0)
    assert np.allclose(st['rad_icm_self']['dshare'], -.25)
    replay = m.score(t, old={k: (dict(v, history=v['history'][:-1]) if k[0] == 'rad_rand2' else v) for k, v in old_of(t).items()})
    assert replay['outcomes']['O2'] is False and replay['outcomes']['O1'] is True
