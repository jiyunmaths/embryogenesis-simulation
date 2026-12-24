import importlib.util
import json

import numpy as np
import pytest

from benchmarks.stage_response import commitment_speed as M
from benchmarks.stage_response import high_both_progenitor as H
from benchmarks.stage_response import noise_gain_map as Q
from benchmarks.stage_response import noise_gain_settled as W

P = H.REPO/'archive/study-launches/2026-11-25-noise-gain-tail/design/score_noise_gain_settled.py'
spec = importlib.util.spec_from_file_location('score_ngs', P); S = importlib.util.module_from_spec(spec); spec.loader.exec_module(S)
needs_v1 = pytest.mark.skipif(not (W.V1/'cases').exists(), reason='v1 outputs not on this machine')
ALT = np.tile(np.r_[np.zeros(8, int), np.ones(8, int)], (48, 1))


# ------------------------------------------------------------- constants and jobs
def test_constants_and_seeds():
    assert W.SEEDS['A'] == Q.SEED == 20261205 and W.SEEDS['B'] == 20261210 and W.PILOT_SEED == Q.PILOT_SEED and len({*W.SEEDS.values(), W.PILOT_SEED}) == 3
    assert (W.TOTAL, W.V1_TOTAL, W.CONTINUE_TO, Q.NOISE_UNITS) == (600, 300, 3000, 60) and Q.NOISE_UNITS+Q.TAIL_UNITS == W.V1_TOTAL
    assert W.LIMITS == dict(rest_rate=1e-6, rest_eigenvalue=-.001) and (W.CONT_RTOL, W.CONT_ATOL) == (1e-10, 1e-12)


def test_jobs_cover_both_parts_once():
    j = W.jobs_for('AB'); assert len(j) == 1+8+72 == len(set(j)) and [x for x in j if x[0] == 'replay'] == [('replay', None, None)]
    for p in 'AB': assert [x[2] for x in j if x[0] == 'batch' and x[1] == p] == Q.tasks() and [x[2] for x in j if x[0] == 'reference' and x[1] == p] == list(Q.REFERENCES)
    assert len(W.jobs_for('B', batches=W.FEASIBILITY)) == 1+4+7 and all(t in Q.tasks() for t in W.FEASIBILITY)


def test_inputs_are_pinned_and_include_every_v1_case():
    q = W.input_paths(); assert len(q) == len(set(q)) == 2+36+1 and W.V1/'result.json' in q and sum(p.parent.name == 'cases' and p.parent.parent == W.V1 for p in q) == 36


def test_v1_module_is_untouched_by_the_horizon():
    assert Q.TAIL_UNITS == 240
    with W.horizon(600): assert Q.TAIL_UNITS == 540
    assert Q.TAIL_UNITS == 240
    with pytest.raises(ValueError):
        with W.horizon(600): raise ValueError
    assert Q.TAIL_UNITS == 240


# ------------------------------------------------------------- dilution
def test_run_averages_are_put_back_on_the_300_unit_basis(monkeypatch):
    assert W.rebase(600) == 2. and W.rebase(300) == 1. and W.rebase(3) == 1.
    row = dict(gains=np.ones((1, 16)).tolist(), levels=[dict(end_cls=[[2]*16], hit_fraction=.01, projection_rate=.002) for _ in range(2)], task=['none', 25, 0.])
    monkeypatch.setattr(Q, 'run_batch', lambda *a, **k: (row, np.zeros((2, 1, 1, 65)))); monkeypatch.setattr(W, 'settle', lambda *a, **k: [])
    r = W.run_batch(('none', 25, 0.)); assert [v['hit_fraction'] for v in r['levels']] == [.02, .02] and [v['projection_rate'] for v in r['levels']] == [.004, .004]


def test_reference_agreement_is_rescaled_and_uses_the_horizon(monkeypatch):
    seen = {}
    def fake(case, seed): seen.update(case=case, seed=seed, total=Q.NOISE_UNITS+Q.TAIL_UNITS); return dict(case=list(case), class_agreement=[.995, 1.])
    monkeypatch.setattr(Q, 'reference', fake); r = W.reference(('none', .2), 7); assert seen == dict(case=('none', .2), seed=7, total=600) and r['seed'] == 7
    assert r['class_agreement'] == pytest.approx([.99, 1.]) and r['class_agreement_raw'] == [.995, 1.]
    assert W.reference(('none', .2), 7, total=300)['class_agreement'] == pytest.approx([.995, 1.])


def test_reference_runs_for_real_on_a_short_horizon():
    r = W.reference(('kin2x0.5', .20), 5, total=62); assert all(r['success'].values()) and r['solver_difference'] < 1e-6 and r['class_agreement'] == r['class_agreement_raw'] and Q.TAIL_UNITS == 240


# ------------------------------------------------------------- rest, continuation
def rest_state(kinetics='vsn1x2', gain=1., F=.06, seed=0):
    """A population left to settle, from the published start with slightly different gains."""
    rng = np.random.default_rng(seed); g = 1+.2*rng.standard_normal(16) if gain is None else np.full(16, gain); s = M.start_point(); f = W.field(kinetics, g)
    from scipy.integrate import solve_ivp
    y0 = np.r_[np.tile(s['state'], 16), s['F']]; y0[:64:4] *= 1+.05*rng.standard_normal(16)
    return solve_ivp(f, (0, 3000), y0, method='BDF', rtol=1e-10, atol=1e-12).y[:, -1], g


def two(y): return np.stack([y[None], y[None]])


def cls_of(y): return M.classes(H.params(), y[:64].reshape(16, 4)).tolist()


def test_settle_accepts_a_rest_state_and_measures_it():
    y, g = rest_state(gain=None); r = W.settle('vsn1x2', two(y), g[None], [[cls_of(y)]]*2); assert len(r) == 2 and [x['level'] for x in r] == [0, 1]
    for x in r: assert x['rate'] < 1e-8 and x['eigenvalue'] < -.005 and x['completed'] and x['final_class']


def test_settle_flags_a_moving_state_an_unstable_state_and_a_wrong_class():
    y, g = rest_state(gain=None); m = y.copy(); m[:64:4] *= 1.2; r = W.settle('vsn1x2', two(m), g[None], [[cls_of(y)]]*2); assert r[0]['rate'] > 1e-3
    s = M.start_point(); un = np.r_[np.tile(s['state'], 16), s['F']]; hom = W.settle('none', two(un), np.ones((1, 16)), [[cls_of(un)]]*2); assert hom[0]['rate'] < 1e-8 and hom[0]['eigenvalue'] < 0   # published start is stable
    hi = W.settle('kin2x0.5', two(un), np.ones((1, 16)), [[cls_of(un)]]*2, to=610); assert hi[0]['rate'] > 1e-4                    # the switched circuit is not at rest there
    wrong = [list(cls_of(y))]; wrong[0][0] = 3; r = W.settle('vsn1x2', two(y), g[None], [wrong]*2); assert not r[0]['final_class'] and r[0]['completed']
    r = W.settle('vsn1x2', np.stack([y[None], y[None]]), g[None], [[cls_of(y)], wrong]); assert r[0]['final_class'] and not r[1]['final_class']


def test_settle_flags_instability_at_a_saddle():
    from scipy.optimize import fsolve
    g = np.ones(16); f = W.field('kin2x0.5', g); s = M.start_point(); y = fsolve(lambda q: f(0., q), np.r_[np.tile(s['state'], 16), s['F']], xtol=1e-13); assert np.abs(f(0., y)).max() < 1e-8
    r = W.settle('kin2x0.5', two(y), g[None], [[cls_of(y)]]*2); assert r[0]['rate'] < 1e-6 and r[0]['eigenvalue'] > 0
    assert r[0]['eigenvalue'] == pytest.approx(np.linalg.eigvals(W.jacobian(f, y)).real.max())


def test_settle_takes_the_worst_history():
    y, g = rest_state(gain=None); m = y.copy(); m[:64:4] *= 1.2; st = np.stack([np.stack([y, m]), np.stack([y, y])]); r = W.settle('vsn1x2', st, np.stack([g, g]), [[cls_of(y)]*2]*2)
    assert r[0]['rate'] > 1e-3 and r[1]['rate'] < 1e-8


def test_settle_reports_an_incomplete_continuation(monkeypatch):
    y, g = rest_state(gain=None)
    class R: success = False; y = np.zeros((65, 0))
    monkeypatch.setattr(W, 'solve_ivp', lambda *a, **k: R()); r = W.settle('vsn1x2', two(y), g[None], [[cls_of(y)]]*2); assert not r[0]['completed'] and not r[0]['final_class']


def test_continuation_runs_from_600_to_3000(monkeypatch):
    y, g = rest_state(gain=None); seen = []
    class R: success = True
    def fake(f, span, y0, **k): seen.append((span, k['t_eval'], k['rtol'], k['atol'])); r = R(); r.y = np.asarray(y0)[:, None]; return r
    monkeypatch.setattr(W, 'solve_ivp', fake); W.settle('vsn1x2', two(y), g[None], [[cls_of(y)]]*2); assert seen == [((600., 3000.), [3000.], 1e-10, 1e-12)]*2


def test_batch_extends_the_run_and_settles_from_the_last_state(monkeypatch):
    got = {}
    def settle(k, st, gains, end, to, t0): got.update(kinetics=k, st=st, gains=gains, end=end, to=to, t0=t0); return []
    monkeypatch.setattr(W, 'settle', settle); st_seen = {}
    rb = Q.run_batch
    def run(*a, **k): r, st = rb(*a, **k); st_seen['st'] = st; return r, st
    monkeypatch.setattr(Q, 'run_batch', run); W.run_batch(('kin2x0.5', 25, .10), seed=5, noise_units=1, total_units=3, histories=(0, 8))
    assert np.array_equal(got['st'], st_seen['st'][:, -1]) and got['t0'] == 3 and got['to'] == 3000 and got['kinetics'] == 'kin2x0.5' and np.array(got['end']).shape == (2, 2, 16)
    assert np.array_equal(got['gains'], Q.gain_matrix(.10, 5, (0, 8)))


# ------------------------------------------------------------- prefix and freshness
@needs_v1
@pytest.mark.parametrize('task', [('kin2x0.5', 100, .10), ('none', 25, 0.)])
def test_prefix_reproduces_v1_bitwise_on_a_short_run(task):
    """Part A's first units equal v1's saved arrays for two histories; only known v1 trajectories are touched."""
    old = Q.Cases(W.V1)(task); n = 25; gains = Q.gain_matrix(task[2], Q.SEED, [0, 8]); _, c, g, T, _ = Q.integrate(task[0], task[1], gains, [0, 8], Q.SEED, 3, 3)
    assert np.array_equal(c, old['cls'][:, :n][:, :, [0, 8]][:, :c.shape[1]]) and np.array_equal(g, old['GN'][:, :n][:, :, [0, 8]][:, :g.shape[1]]) and np.array_equal(gains, old['gains'][[0, 8]])


def case_(n, extra=0, seed=0, end=None):
    rng = np.random.default_rng(seed); t = np.arange(n+extra, dtype=float); c = rng.integers(0, 4, (2, n+extra, 48, 16)).astype(np.int8)
    if end is not None: c[:, -1] = end
    return dict(cls=c, GN=rng.random((2, n+extra, 48, 16, 2)).astype(np.float32), times=t, gains=rng.random((48, 16)))


def cut(c, n): return dict(cls=c['cls'][:, :n], GN=c['GN'][:, :n], times=c['times'][:n], gains=c['gains'])


def test_prefix_equal_accepts_a_longer_run_and_flags_each_change():
    full = case_(10, 5); old = cut(full, 10); assert W.prefix_equal(full, old)
    for k in ('cls', 'GN', 'gains', 'times'):
        b = {q: v.copy() for q, v in full.items()}; b[k].flat[0] += 1; assert not W.prefix_equal(b, old)
    b = {q: v.copy() for q, v in full.items()}; b['cls'][1, 9, 5, 3] += 1; assert not W.prefix_equal(b, old)
    b = {q: v.copy() for q, v in full.items()}; b['cls'][1, 12, 5, 3] += 1; assert W.prefix_equal(b, old)
    short = cut(full, 8); assert not W.prefix_equal(short, old)


def test_prefix_gate_visits_every_batch(monkeypatch):
    full = case_(6, 3); old = cut(full, 6); seen = []
    class C:
        def __init__(self, out): pass
        def __call__(self, t): return old
    monkeypatch.setattr(Q, 'Cases', C); g = lambda t: (seen.append(t), full)[1]; assert W.prefix_gate(g) and seen == Q.tasks()
    bad = {q: v.copy() for q, v in full.items()}; bad['cls'][0, 0, 0, 0] += 1; assert not W.prefix_gate(lambda t: bad if t == Q.tasks()[-1] else full)


def test_fresh_gate_needs_different_gains_and_trajectories():
    a = {t: case_(4, seed=1) for t in Q.tasks()}; b = {t: case_(4, seed=2) for t in Q.tasks()}; assert W.fresh_gate(a.__getitem__, b.__getitem__) and not W.fresh_gate(a.__getitem__, a.__getitem__)
    t = ('none', 25, .05); c = dict(b); c[t] = dict(b[t], gains=a[t]['gains']); assert not W.fresh_gate(a.__getitem__, c.__getitem__)
    z = ('none', 25, 0.); c = dict(b); c[z] = dict(b[z], GN=a[z]['GN']); assert not W.fresh_gate(a.__getitem__, c.__getitem__)


# ------------------------------------------------------------- gates
def lv(end, tail=True): return lambda i: dict(level=i, end_cls=end, noise_end_cls=end, end_G=[[1.]*16]*48, end_N=[[1.]*16]*48, constant_tail=tail, budget=1e-14, hit_fraction=0., projection_rate=0.)


def settle_(**k): return [dict(dict(level=i, rate=1e-9, eigenvalue=-.02, completed=True, final_class=True), **k) for i in (0, 1)]


def toy_end(rng):
    return np.stack([np.argsort(rng.standard_normal(16)) % 2 for _ in range(48)])


def rows_for(st=None, tail=True):
    rng = np.random.default_rng(0); e = toy_end(rng).tolist(); out = []
    for t in Q.tasks():
        out.append(dict(task=list(t), histories=list(range(48)), gains=Q.gain_matrix(t[2], 1, range(48)).tolist(), levels=[lv(e, tail)(0), lv(e, tail)(1)], settle=st or settle_()))
    return out


def test_rest_gates_flag_each_failure():
    r = rows_for(); g, v = W.rest_gates(r); assert all(g.values()) and v['rest_rate'] == 1e-9 and v['rest_eigenvalue'] == -.02
    for k, bad, gate in (('rate', 1.1e-6, 'rest_rate'), ('eigenvalue', -.0009, 'rest_stable'), ('eigenvalue', .1, 'rest_stable'), ('completed', False, 'rest_completed'), ('final_class', False, 'final_class')):
        q = rows_for(); q[17]['settle'][1][k] = bad; g, _ = W.rest_gates(q); assert not g[gate] and sum(not x for x in g.values()) == 1
    for k, edge in (('rate', 1e-6), ('eigenvalue', -.001)):
        q = rows_for(); q[0]['settle'][0][k] = edge; assert all(W.rest_gates(q)[0].values())


class FakeCases:
    def __init__(self, end): self.end = end
    def __call__(self, t): return dict(cls=np.stack([np.stack([self.end]*2)]*2))


def refs_(n=8, **k):
    r = dict(case=['x', .2], success=dict(BDF=True, Radau=True), solver_difference=1e-8, em_difference=[.01, .02], em_endpoint=[1e-9, 1e-9], end_classes_equal=[True, True], class_agreement=[1., 1.], order_ratio=2.)
    return [dict(r, **k) for _ in range(n)]


def test_part_gates_require_all_batches_references_and_replay():
    e = np.asarray(rows_for()[0]['levels'][0]['end_cls']); s = M.start_point(); rep = dict(classes=True, levels=True, times=True); c = FakeCases(e)
    g, _ = W.part_gates(rows_for(), refs_(), s, c, rep); assert g['complete'] and g['two_implementations'] and g['normals_shared'] and g['constant_tail'] and g['rest_rate'] and g['replay_identity']
    for rows, refs, r in ((rows_for()[:-1], refs_(), rep), (rows_for(), refs_(7), rep), (rows_for(), refs_(), None)): assert not W.part_gates(rows, refs, s, c, r)[0]['complete']
    assert not W.part_gates(rows_for(tail=False), refs_(), s, c, rep)[0]['constant_tail'] and not W.part_gates(rows_for(), refs_(solver_difference=2e-6), s, c, rep)[0]['reference_solver']
    assert not W.part_gates(rows_for(st=settle_(rate=1.)), refs_(), s, c, rep)[0]['rest_rate']


def test_two_implementations_gate_is_live(monkeypatch):
    e = np.asarray(rows_for()[0]['levels'][0]['end_cls']); monkeypatch.setattr(Q, 'gain_share_loop', lambda x: .5)
    assert not W.part_gates(rows_for(), refs_(), M.start_point(), FakeCases(e), dict(classes=True, levels=True, times=True))[0]['two_implementations']


def test_dropped_reference_class_agreement_is_judged_rescaled():
    assert not Q.gates(rows_for(), refs_(class_agreement=[.9899, 1.]), M.start_point(), None)[0]['reference_class_agreement'] and Q.gates(rows_for(), refs_(class_agreement=[.99, 1.]), M.start_point(), None)[0]['reference_class_agreement']


# ------------------------------------------------------------- readouts
def test_share_general_matches_v1_at_six_vectors_and_pools_twelve():
    rng = np.random.default_rng(3); e = rng.choice(4, size=(48, 16)); assert W.share_general(e, 6) == pytest.approx(Q.gain_share(e), abs=1e-13)
    assert W.share_general(ALT, 6) == pytest.approx(1.) and W.share_general(np.full((48, 16), 2), 6) is None and W.share_general(np.concatenate([e, e]), 12) is not None
    z = np.concatenate([ALT, rng.choice(2, size=(48, 16))]); assert 0 < W.share_general(z, 12) < 1 and W.share_general(z, 12) != pytest.approx(W.share_general(z[:48], 6))


def test_pooled_share_interval_brackets_the_estimate():
    rng = np.random.default_rng(3); e = [np.array([rng.permutation(ALT[0]) for _ in range(48)]) for _ in 'ab']
    for v in range(6): e[0][8*v:8*v+8] = e[0][8*v]                                        # part A: every vector repeats its own pattern
    ca = lambda t: dict(cls=np.stack([e[0][None], e[0][None]])); cb = lambda t: dict(cls=np.stack([e[1][None], e[1][None]]))
    r = W.pooled_share(ca, cb, ('vsn1x2', 100, .10), n=200); assert r['low'] <= r['S'] <= r['high'] and 0 < r['S'] < 1 and r['high']-r['low'] > .05
    assert W.pooled_share(ca, cb, ('vsn1x2', 100, .10), n=200) == r
    flat = lambda t: dict(cls=np.full((2, 1, 48, 16), 2)); assert W.pooled_share(flat, flat, ('vsn1x2', 100, .10), n=5) == dict(S=None, low=None, high=None)


def test_late_reports_the_last_change_and_the_300_difference():
    c = np.full((2, 5, 48, 16), 2, np.int8); c[0, 4, 0, 0] = 0; c[1, 2:, 1, 1] = 1; cs = dict(cls=c, times=np.array([0., 100., 200., 300., 600.])); r = W.late(cs)
    assert r[0] == dict(last_change=600., changed_after_300=pytest.approx(1/768)) and r[1] == dict(last_change=200., changed_after_300=0.)
    assert W.late(dict(cls=c, times=np.array([0., 1., 2., 3., 4.])))[0]['changed_after_300'] is None


# ------------------------------------------------------------- jobs, failures, run
def test_worker_dispatch_uses_the_seed_of_its_part(tmp_path, monkeypatch):
    got = {}; monkeypatch.setattr(W.resource, 'setrlimit', lambda *a: None)
    monkeypatch.setattr(W, 'run_batch', lambda t, d, seed, **k: got.update(b=(t, str(d), seed, k)) or dict(task=t)); monkeypatch.setattr(W, 'reference', lambda c, s, **k: dict(case=c, seed=s)); monkeypatch.setattr(Q, 'replay', lambda: 'r')
    assert W.run_job(('batch', 'B', 't'), tmp_path, {}) == dict(part='B', row=dict(task='t')) and got['b'] == ('t', str(tmp_path/'B'), 20261210, {})
    assert W.run_job(('batch', 'A', 't'), tmp_path, {})['part'] == 'A' and got['b'][2] == 20261205
    assert W.run_job(('reference', 'A', 'c'), tmp_path, {})['reference'] == dict(case='c', seed=20261205) and W.run_job(('replay', None, None), tmp_path, {}) == dict(replay='r')
    assert W.run_job(('batch', 'B', 't'), tmp_path, dict(seeds=dict(B=9)))['part'] == 'B' and got['b'][2] == 9


def test_failures_block_their_own_part_and_shared_jobs_block_both():
    b = dict(kind='batch', part='A', error='x'); r = dict(kind='replay', part=None, error='x'); f = dict(kind='reference', part='B', error='x')
    assert W.blocks_part([b], 'A') and not W.blocks_part([b], 'B') and W.blocks_part([r], 'A') and W.blocks_part([r], 'B') and W.blocks_part([f], 'A') and W.blocks_part([f], 'B') and not W.blocks_part([], 'A')


def test_assess_with_a_failure_in_part_a_still_judges_b(tmp_path, monkeypatch):
    monkeypatch.setattr(W, 'part_gates', lambda *a: (dict(x=True), {})); monkeypatch.setattr(Q, 'items', lambda c: dict(level0=dict(collapse=3, values={}, I1=True), level1=dict(I1=True)))
    monkeypatch.setattr(W, 'late', lambda c: []); monkeypatch.setattr(Q.Cases, '__call__', lambda self, t: {})
    r = W.assess(tmp_path, dict(A=[], B=[]), dict(A=[], B=[]), [], [dict(kind='batch', part='A', error='boom', job=[])], M.start_point())
    assert not r['parts']['A']['qualified'] and r['parts']['A']['gates'] == dict(complete=False) and 'items' not in r['parts']['A'] and r['parts']['B']['qualified'] and 'pooled' not in r and r['parts']['B']['gates']['fresh']


def test_assess_adds_prefix_and_fresh_and_any_failed_gate_unqualifies(tmp_path, monkeypatch):
    monkeypatch.setattr(W, 'part_gates', lambda *a: (dict(x=True), {})); monkeypatch.setattr(Q, 'items', lambda c: dict(level0=dict(collapse=3, values={}, I1=True), level1=dict(I1=True)))
    monkeypatch.setattr(W, 'late', lambda c: []); monkeypatch.setattr(Q.Cases, '__call__', lambda self, t: {}); monkeypatch.setattr(W, 'pooled_share', lambda *a: dict(S=.5))
    for prefix, fresh in ((True, True), (False, True), (True, False)):
        monkeypatch.setattr(W, 'prefix_gate', lambda c, q=prefix: q); monkeypatch.setattr(W, 'fresh_gate', lambda a, b, q=fresh: q)
        r = W.assess(tmp_path, dict(A=[], B=[]), dict(A=[], B=[]), [], [], M.start_point()); assert r['parts']['A']['qualified'] is prefix and r['parts']['B']['qualified'] is fresh and len(r['pooled']) == 27


def test_gates_use_all_eight_references_in_both_parts(tmp_path, monkeypatch):
    seen = []; monkeypatch.setattr(W, 'part_gates', lambda rows, refs, *a: (seen.append(refs), (dict(x=True), {}))[1]); monkeypatch.setattr(Q, 'items', lambda c: dict(level0=dict(collapse=3, values={}, I1=True), level1=dict(I1=True)))
    monkeypatch.setattr(W, 'late', lambda c: []); monkeypatch.setattr(Q.Cases, '__call__', lambda self, t: {}); monkeypatch.setattr(W, 'prefix_gate', lambda c: True); monkeypatch.setattr(W, 'fresh_gate', lambda a, b: True); monkeypatch.setattr(W, 'pooled_share', lambda *a: {})
    W.assess(tmp_path, dict(A=[], B=[]), dict(A=['a'], B=['b']), [], [], M.start_point()); assert seen == [['a', 'b'], ['a', 'b']]


def test_run_refuses_without_or_with_changed_registration(tmp_path, monkeypatch):
    monkeypatch.setattr(W, 'PROTOCOL', tmp_path/'p.json')
    with pytest.raises(SystemExit, match='not registered'): W.main(['--mode', 'run', '--output', str(tmp_path/'o')])
    (tmp_path/'p.json').write_text('{"input_sha256": {}}')
    with pytest.raises(SystemExit, match='inputs differ'): W.main(['--mode', 'run', '--output', str(tmp_path/'o')])
    assert not (tmp_path/'o').exists()


def registered(tmp_path, monkeypatch, change=None):
    p = tmp_path/'p.json'; d = {str(q): M.sha(q) for q in W.input_paths()}
    if change: d[str(W.input_paths()[change])] = '0'*64
    p.write_text(json.dumps(dict(input_sha256=d))); monkeypatch.setattr(W, 'PROTOCOL', p)


@needs_v1
def test_run_refuses_a_changed_v1_case(tmp_path, monkeypatch):
    registered(tmp_path, monkeypatch, change=10)
    with pytest.raises(SystemExit, match='inputs differ'): W.main(['--mode', 'run', '--output', str(tmp_path/'o')])


@needs_v1
def test_full_run_path_on_short_runs_and_scoring(tmp_path, monkeypatch):
    registered(tmp_path, monkeypatch); monkeypatch.setattr(Q, 'REFERENCES', ()); monkeypatch.setattr(Q, 'replay', lambda: dict(classes=True, levels=True, times=True))
    monkeypatch.setattr(Q, 'NOISE_UNITS', 1); monkeypatch.setattr(W, 'SEEDS', dict(A=5, B=6))                    # never the registered seeds
    monkeypatch.setattr(W, 'jobs_for', lambda parts, refs=(), batches=None, f=W.jobs_for: f(parts, refs, batches))
    rb = W.run_batch; monkeypatch.setattr(W, 'run_batch', lambda t, d, seed, **k: rb(t, d, seed=seed, noise_units=1, total_units=2, to=3)); monkeypatch.setattr(W, 'pooled_share', lambda *a, **k: dict(S=.5, low=.4, high=.6))
    r = W.main(['--mode', 'run', '--output', str(tmp_path/'o'), '--workers', '4'])
    assert not r['failures'] and r['parts']['A']['gates']['normals_shared'] and r['parts']['B']['gates']['fresh'] and r['parts']['A']['gates']['two_implementations'] and r['parts']['A']['gates']['complete']
    assert not r['parts']['A']['gates']['rest_rate'] and not r['parts']['A']['qualified']                                # 2 units is not at rest, and the prefix is not v1's
    assert not r['parts']['A']['gates']['prefix']
    for p in 'AB': assert len(list((tmp_path/f'o/{p}/cases').glob('*.npz'))) == 36 and (tmp_path/f'o/{p}/rows.json').exists()
    with np.load(tmp_path/'o/A/cases/none-O25-CV0.05.npz') as a, np.load(tmp_path/'o/B/cases/none-O25-CV0.05.npz') as b: assert not np.array_equal(a['gains'], b['gains']) and np.array_equal(a['gains'], Q.gain_matrix(.05, 5, range(48))) and np.array_equal(b['gains'], Q.gain_matrix(.05, 6, range(48)))
    S.main(str(tmp_path/'o'), forecasts={k: .5 for k in S.ITEMS})
    with pytest.raises(FileExistsError): W.main(['--mode', 'run', '--output', str(tmp_path/'o')])


# ------------------------------------------------------------- scorer
def res(a=True, b=True, ia=None, ib=None):
    it = lambda d: dict(dict.fromkeys(S.TEN, True), **(d or {})); return dict(parts=dict(A=dict(qualified=a, items=it(ia)), B=dict(qualified=b, items=it(ib))))


def test_scorer_compare_covers_each_fixed_reading():
    v1 = dict.fromkeys(S.TEN, True)
    r = S.compare(res(), v1); assert any('Part A qualified' in q for q in r) and any('differs from v1 at t = 300 in: none' in q for q in r) and any('Part B qualified' in q for q in r) and sum('replicated' in q for q in r) == 10
    r = S.compare(res(ib=dict(I4=False)), v1); assert sum('not resolved' in q for q in r) == 1 and any(q.startswith('I4: A 1 B 0 not resolved') for q in r) and sum('replicated' in q for q in r) == 9
    r = S.compare(res(ia=dict(I4=False)), v1); assert any('in: I4' in q for q in r)
    r = S.compare(res(a=False), v1); assert any('v1 stays unqualified' in q for q in r) and any('nothing is said about replication' in q for q in r) and not any('replicated' in q for q in r) and any('Part B qualified' in q for q in r)
    r = S.compare(res(b=False), v1); assert any('items do not count' in q for q in r) and any('nothing is said about replication' in q for q in r) and any('Part A qualified' in q for q in r)
    r = S.compare(res(False, False), v1); assert any('no second extension' in q for q in r) and not any('differs from v1' in q for q in r)


def test_scorer_brier_and_entries():
    assert len(S.ITEMS) == 12 and set(S.TEN)|{'A_checks', 'B_checks'} == set(S.ITEMS)
    assert S.brier(dict.fromkeys(S.ITEMS, 1.), dict.fromkeys(S.ITEMS, True)) == 0. and S.brier(dict.fromkeys(S.ITEMS, .5), dict.fromkeys(S.ITEMS, False)) == .25
    with pytest.raises(SystemExit): S.brier({'I1': .5}, dict.fromkeys(S.ITEMS, True))


def test_scorer_stops_without_part_b_items(tmp_path):
    (tmp_path/'result.json').write_text(json.dumps(dict(failures=[], parts=dict(A=dict(qualified=False, gates={}), B=dict(qualified=False, gates={})))))
    v = tmp_path/'v1.json'; v.write_text(json.dumps(dict(items=dict.fromkeys(S.TEN, True))))
    with pytest.raises(SystemExit, match='no Part B items'): S.main(str(tmp_path), forecasts=dict.fromkeys(S.ITEMS, .5), v1_result=v)


def test_scorer_without_part_b_still_gives_part_a_verdict(tmp_path, capsys):
    a = dict(qualified=True, gates=dict(a=True), items=dict.fromkeys(S.TEN, True), items_coarse={}, collapse_kinetics=2, all_batches={}, late={})
    (tmp_path/'result.json').write_text(json.dumps(dict(failures=[], parts=dict(A=a, B=dict(qualified=False, gates=dict(complete=False))))))
    v = tmp_path/'v1.json'; v.write_text(json.dumps(dict(items=dict.fromkeys(S.TEN, True))))
    with pytest.raises(SystemExit, match='no Part B items'): S.main(str(tmp_path), forecasts=dict.fromkeys(S.ITEMS, .5), v1_result=v)
    t = capsys.readouterr().out; assert 'Part A qualified: v1 outcomes count' in t and 'Part B UNQUALIFIED' in t and 'nothing is said about replication' in t and 'replicated' not in t and 'Brier' not in t


def test_scorer_outcomes_use_part_b_and_the_right_verdicts(tmp_path, capsys):
    part = lambda q, it: dict(qualified=q, gates=dict(a=True), items=dict(dict.fromkeys(S.TEN, False), **it), items_coarse={}, collapse_kinetics=2, all_batches={}, late={})
    (tmp_path/'result.json').write_text(json.dumps(dict(failures=[], parts=dict(A=part(False, {}), B=part(True, dict(I3=True))))))
    v = tmp_path/'v1.json'; v.write_text(json.dumps(dict(items=dict.fromkeys(S.TEN, True)))); S.main(str(tmp_path), forecasts=dict.fromkeys(S.ITEMS, .5), v1_result=v); t = capsys.readouterr().out
    t = {q.split()[0]: q for q in t.splitlines() if ' outcome ' in q} | {'all': t}; assert 'outcome 1' in t['I3'] and 'outcome 0' in t['I4'] and 'outcome 0' in t['A_checks'] and 'outcome 1' in t['B_checks']; t = t['all']; assert 'reading, Part B' in t and 'reading, Part A' not in t


# ------------------------------------------------------------- added after the mutation check (survivors)
def test_settle_takes_the_worst_eigenvalue(monkeypatch):
    y, g = rest_state(gain=None); vals = iter([-.5, -.002, -.5, -.5]); monkeypatch.setattr(W, 'jacobian', lambda f, x: np.diag(np.full(65, next(vals))))
    class R: success = True
    def fake(f, span, y0, **k): r = R(); r.y = np.asarray(y0)[:, None]; return r
    monkeypatch.setattr(W, 'solve_ivp', fake); r = W.settle('vsn1x2', np.stack([np.stack([y, y])]*2), np.stack([g, g]), [[cls_of(y)]*2]*2); assert [x['eigenvalue'] for x in r] == [-.002, -.5]


def test_share_general_matches_pooled_mean_squares_at_twelve_vectors():
    rng = np.random.default_rng(9); p = np.repeat(rng.uniform(.05, .95, (12, 1, 16)), 8, 1).reshape(96, 16); e = np.where(rng.random((96, 16)) < p, 0, 1); B = e.reshape(12, 8, 16); msb = mse = 0.
    for k in (0, 1):
        for y in (B == k).astype(float): msb += 8*np.var(y.mean(0), ddof=1)/24; mse += ((y-y.mean(0)-y.mean(1, keepdims=True)+y.mean())**2).sum()/(7*15)/24
    assert W.share_general(e, 12) == pytest.approx((msb-mse)/(msb+7*mse), abs=1e-12)


def test_late_uses_the_last_of_several_changes():
    c = np.full((2, 4, 48, 16), 2, np.int8); c[:, 1:, 0, 0] = 0; c[:, 3, 0, 0] = 1; assert W.late(dict(cls=c, times=np.array([0., 300., 400., 600.])))[0]['last_change'] == 600.
    c[:, 3, 0, 0] = 0; assert W.late(dict(cls=c, times=np.array([0., 300., 400., 600.])))[0]['last_change'] == 300.


@pytest.mark.parametrize('a,b', [(True, False), (False, True)])
def test_scorer_check_entries_follow_each_part(tmp_path, capsys, a, b):
    part = lambda q: dict(qualified=q, gates=dict(a=q), items=dict.fromkeys(S.TEN, False), items_coarse={}, collapse_kinetics=0, all_batches={}, late={})
    (tmp_path/'result.json').write_text(json.dumps(dict(failures=[], parts=dict(A=part(a), B=part(b))))); v = tmp_path/'v1.json'; v.write_text(json.dumps(dict(items=dict.fromkeys(S.TEN, True))))
    S.main(str(tmp_path), forecasts=dict.fromkeys(S.ITEMS, .5), v1_result=v); t = {q.split()[0]: q for q in capsys.readouterr().out.splitlines() if ' outcome ' in q}
    assert f'outcome {int(a)}' in t['A_checks'] and f'outcome {int(b)}' in t['B_checks']
