import importlib.util
import json

import numpy as np
import pytest

from benchmarks.stage_response import commitment_speed as M
from benchmarks.stage_response import high_both_progenitor as H
from benchmarks.stage_response import noise_gain_map as Q

P = H.REPO/'archive/study-launches/2026-11-24-noise-gain-map/design/score_noise_gain.py'
spec = importlib.util.spec_from_file_location('score_ng', P); S = importlib.util.module_from_spec(spec); spec.loader.exec_module(S)


def test_grid_is_thirty_six_unique_batches_and_seeds_differ():
    t = Q.tasks(); assert len(t) == 36 == len(set(t)) and len({Q.name_of(x) for x in t}) == 36 and Q.SEED not in (Q.PILOT_SEED, M.SEED, M.PILOT_SEED) and Q.HISTORIES == 48


def test_gains_are_shared_within_vectors_and_scale_with_cv():
    g = Q.gain_matrix(.10, 1, range(48)); assert g.shape == (48, 16) and all((g[8*v:8*v+8] == g[8*v]).all() for v in range(6)) and len({tuple(g[8*v]) for v in range(6)}) == 6
    a, b = Q.gain_matrix(.05, 1, range(48)), Q.gain_matrix(.20, 1, range(48)); s = lambda cv: np.sqrt(np.log(1+cv**2)); z = lambda x, cv: (np.log(x)+s(cv)**2/2)/s(cv)
    assert np.allclose(z(a, .05), z(b, .20)) and (Q.gain_matrix(0., 1, range(48)) == 1).all()
    assert np.array_equal(Q.gain_matrix(.1, 1, [9]), g[9:10])
    big = np.concatenate([Q.gain_matrix(.20, s, range(0, 48, 8)).ravel() for s in range(60)]); assert np.std(np.log(big)) == pytest.approx(.198, abs=.006) and big.mean() == pytest.approx(1., abs=.01)


def test_system_size_is_set_and_restored_even_on_error():
    assert H.OMEGA == 100.
    with Q.system_size(25): assert H.OMEGA == 25.
    assert H.OMEGA == 100.
    with pytest.raises(ValueError):
        with Q.system_size(25): raise ValueError
    assert H.OMEGA == 100.


def small(task, hs=(0, 8), noise=2, total=4, seed=5):
    return Q.run_batch(task, seed=seed, noise_units=noise, total_units=total, histories=hs, capture=True)


@pytest.mark.parametrize('omega', [25, 400])
def test_batch_matches_a_direct_euler_loop_at_its_omega(omega):
    row, st = small(('kin2x0.5', omega, .10), hs=(8,), noise=1, total=1); p, l = M.modify(M.factors('kin2x0.5')); g = Q.gain_matrix(.10, 5, [8])[0]; s = M.start_point()
    for li, dt in ((0, H.FINE), (1, 2*H.FINE)):
        x = np.tile(s['state'], (16, 1)); F = s['F']; gens = [np.random.default_rng([5, 7, 8, c]) for c in range(16)]
        z = np.stack([q.standard_normal((H.PER_UNIT, 3)) for q in gens], 1); z = z if li == 0 else (z[::2]+z[1::2])/np.sqrt(2)
        for zz in z:
            pG, dG, pN, dN, pR, dR, dE = H.terms(p, x, F, 0., g); y = x.copy()
            for j, (a, b) in enumerate(((pG, dG), (pN, dN), (pR, dR))): y[:, j] = x[:, j]+dt*(a-b)+np.sqrt(dt*(a+b)/omega)*zz[:, j]
            y[:, 3] = np.clip(x[:, 3]+dt*dE, 0, 1); F = F+dt*(H.ligand_production(l, x[:, 1]).mean()-l['kdf']*F); x = np.maximum(y, 0)
        assert np.allclose(st[li, 0, 0], np.r_[x.ravel(), F], rtol=0, atol=1e-12)


def test_noise_streams_depend_on_history_not_on_gain_omega_or_neighbours(monkeypatch):
    got = {}
    def keep(self, t, arm, xi, mask): got.setdefault(id(self), []).append(xi.copy())
    monkeypatch.setattr(H.Batch, 'step', keep)
    def noise(task, hs):
        got.clear(); Q.run_batch(task, seed=5, noise_units=1, total_units=1, histories=hs); return [np.array(v) for v in got.values()]
    a, b, c = noise(('none', 25, 0.), (0, 1)), noise(('vsn1x2', 400, .2), (0, 1)), noise(('none', 25, 0.), (1,))
    assert np.array_equal(a[0], b[0]) and np.array_equal(a[1], b[1]) and np.array_equal(a[0][:, 1:], c[0]) and not np.array_equal(a[0][:, 0], a[0][:, 1])
    assert np.allclose(a[1], (a[0][::2]+a[0][1::2])/np.sqrt(2), atol=1e-14)


def test_noise_stops_at_the_noise_end():
    _, st = small(('kin2x0.5', 25, .10), hs=(0,), noise=2, total=4); p, l = M.modify(M.factors('kin2x0.5')); g = Q.gain_matrix(.10, 5, [0])[0]
    for li, dt in ((0, H.FINE), (1, 2*H.FINE)):
        x, F = st[li, 1, 0, :64].reshape(16, 4).copy(), st[li, 1, 0, 64]
        for _ in range(int(round(2/dt))):
            dx, dF, _ = H.drift(p, l, x, F, 0., g); x = np.maximum(x+dt*dx, 0); x[:, 3] = np.minimum(x[:, 3], 1); F = F+dt*dF
        assert np.allclose(st[li, 3, 0], np.r_[x.ravel(), F], rtol=0, atol=1e-11)


def test_omega_changes_the_noise_and_gain_changes_the_path():
    _, a = small(('kin2x0.5', 25, .10)); _, b = small(('kin2x0.5', 400, .10)); _, c = small(('kin2x0.5', 25, .20)); assert not np.array_equal(a, b) and not np.array_equal(a, c)


def test_replay_reproduces_the_scored_study_bitwise():
    if not Q.REPLAY_CASE.exists(): pytest.skip('saved case not on this machine')
    # a short prefix is enough here; the full-length replay is a run gate
    with np.load(Q.REPLAY_CASE) as a: cls, GN = a['cls'][:, :25, :1], a['GN'][:, :25, :1]
    gains = np.stack([M.gain_vector('b', 0, M.SEED)]); _, c, g, T, _ = Q.integrate('kin2x0.5', 100, gains, [0], M.SEED, 3, 3)
    assert np.array_equal(c, cls[:, :c.shape[1]]) and np.array_equal(g, GN[:, :g.shape[1]])


def test_replay_reads_histories_in_the_right_axis(monkeypatch):
    if not Q.REPLAY_CASE.exists(): pytest.skip('saved case not on this machine')
    with np.load(Q.REPLAY_CASE) as a: shape = a['cls'].shape, a['GN'].shape
    monkeypatch.setattr(Q, 'integrate', lambda *a, **k: (None, np.zeros((2, shape[0][1], 2, 16), np.int8), np.zeros((2, shape[1][1], 2, 16, 2), np.float32), np.zeros(shape[0][1]), None))
    r = Q.replay(); assert not r['classes'] and not r['levels'] and not r['times']


# ------------------------------------------------------------- gain share and composition
def toy(w, rng, k=8):
    z = rng.standard_normal((6, 16)); E = np.full((48, 16), 1)
    for v in range(6):
        for r in range(8):
            s = w*z[v]+np.sqrt(1-w*w)*rng.standard_normal(16); E[8*v+r, np.argsort(s)[:k]] = 0
    return E


def test_gain_share_limits_and_second_implementation():
    rng = np.random.default_rng(0); assert Q.gain_share(toy(1., rng)) == pytest.approx(1.) and abs(np.mean([Q.gain_share(toy(0., rng)) for _ in range(30)])) < .015
    vals = [Q.gain_share(toy(w, rng)) for w in (.3, .6, .9)]; assert vals[0] < vals[1] < vals[2] < 1
    for E in (toy(.5, rng), rng.choice(4, size=(48, 16)), np.where(rng.random((48, 16)) < .1, 0, 2)): assert Q.gain_share(E) == pytest.approx(Q.gain_share_loop(E), abs=1e-12)
    assert Q.gain_share(np.full((48, 16), 2)) is None and Q.gain_share_loop(np.full((48, 16), 2)) is None and Q.gain_share(np.full((48, 16), 1)) is None


def test_gain_share_matches_a_textbook_anova_for_one_indicator():
    """For fates with only N and 'other', S is the ICC of the N indicator alone, from pooled mean squares with the replicate effect removed."""
    rng = np.random.default_rng(4); E = np.where(rng.random((48, 16)) < np.repeat(np.repeat(rng.uniform(.1, .7, (6, 1, 16)), 8, 1), 1, 0).reshape(48, 16), 0, 2)
    y = (E == 0).astype(float).reshape(6, 8, 16); msb = mse = 0
    for v in y:
        msb += 8*np.var(v.mean(0), ddof=1); res = v-v.mean(0)-v.mean(1, keepdims=True)+v.mean(); mse += (res**2).sum()/(7*15)
    msb, mse = msb/6, mse/6; assert Q.gain_share(E) == pytest.approx((msb-mse)/(msb+7*mse), abs=1e-12)


def test_gain_share_ignores_the_replicate_effect_and_pools_vectors_not_mixes_them():
    rng = np.random.default_rng(1); E = toy(0., rng); E2 = E.copy(); E2[:8] = E2[0]     # vector 0 repeats exactly: S rises, the other vectors do not matter
    assert Q.gain_share(E2) > Q.gain_share(E)+.05
    F = np.zeros((48, 16), int); F[8:] = 1; assert Q.gain_share(F) is None               # vectors differ only between, never within: no within-vector variance
    G = np.where(np.arange(48)[:, None] % 2 == 0, 0, 1)*np.ones((1, 16), int); assert Q.gain_share(G) is None  # only the replicate effect varies
    cells = np.tile(np.r_[np.zeros(8, int), np.ones(8, int)], (48, 1)); assert Q.gain_share(cells) == pytest.approx(1.)


def test_composition_ratio_and_range():
    rng = np.random.default_rng(2); fixed = toy(.0, rng); v, n = Q.composition(fixed); assert v == pytest.approx(0.) and n == 6
    E = np.where(rng.random((48, 16)) < .4, 0, 1); r = [Q.composition(np.where(rng.random((48, 16)) < .4, 0, 1))[0] for _ in range(200)]; assert np.mean(r) == pytest.approx(1., abs=.08)
    assert Q.composition(np.ones((48, 16), int)) == (None, 0)
    low = np.ones((48, 16), int); low[:, 0] = 0; assert Q.composition(low)[1] == 0            # fraction 1/16 is outside the range
    three = np.full((48, 16), 2); three[:8, :4] = 0; three[:4, 4:8] = 1; assert Q.composition(three) == (0., 1)      # N counts, not G counts
    two = np.ones((48, 16), int); two[:8, :4] = 0; two[0, 4:8] = 0; assert Q.composition(two)[1] == 1


def test_changed_lineage_counts_first_against_final():
    c = np.full((4, 1, 4), 2); c[1:, 0, 0] = 0; c[1:, 0, 1] = 0; c[3, 0, 1] = 1; c[2:, 0, 2] = 1; assert Q.changed_lineage(c) == pytest.approx(1/3)
    assert Q.changed_lineage(np.full((3, 1, 2), 2)) is None


# ------------------------------------------------------------- items
def fake(end, gains=None, t=(0., 60., 300.)):
    e = np.asarray(end, np.int8); c = np.stack([np.full_like(e, 2), e, e]); return dict(cls=np.stack([c, c]), times=np.array(t), gains=np.ones((48, 16)) if gains is None else gains)


def build(S=None, both=None, V=.2, n=8):
    """Cases whose batches carry a wanted gain share and both-lineage outcome through describe (monkeypatched by the tests below)."""
    return S, both, V, n


def patched(monkeypatch, S, both=None, V=None):
    def desc(case, li):
        t = case['task']; return dict(S=S(t), both=both(t) if both else 1., V=V(t) if V else .3)
    monkeypatch.setattr(Q, 'describe', desc)
    return lambda t: dict(task=t)


def default_S(t):
    k, o, c = t; base = dict(none=.55, **{'kin2x0.5': .2, 'vsn1x2': .7})[k]
    return min(.95, base*(np.sqrt(o)*c/1.))                 # follows CV*sqrt(Omega), 1 at the reference point


def check(monkeypatch, S=default_S, both=lambda t: 1. if not (t[0] == 'none' and t[1] == 400 and t[2] == 0) else 0., V=lambda t: .3):
    c = patched(monkeypatch, S, both, V); return Q.items(c)['level0']


def test_items_hold_on_a_designed_map(monkeypatch):
    v = check(monkeypatch); assert all(v[f'I{i}'] for i in range(1, 11)) and v['collapse'] == 3


@pytest.mark.parametrize('item,S', [('I1', lambda t: .4 if t[0] == 'vsn1x2' and t == ('vsn1x2', 100, .10) else default_S(t)), ('I2', lambda t: .5 if t == ('kin2x0.5', 100, .10) else default_S(t)),
                                    ('I3', lambda t: .2 if t == ('none', 100, .10) else default_S(t)), ('I4', lambda t: .6 if t == ('none', 100, .05) else default_S(t)),
                                    ('I5', lambda t: .9 if t[0] != 'none' and t == (t[0], 25, .10) else default_S(t)), ('I10', lambda t: .9 if t[1] == 25 and t[2] == .10 else default_S(t))])
def test_each_share_item_fails_on_its_own_change(monkeypatch, item, S):
    v = check(monkeypatch, S=S); assert not v[item]


def test_both_and_composition_items(monkeypatch):
    f = lambda t: 1.
    assert not check(monkeypatch, both=lambda t: 0. if t == ('kin2x0.5', 400, 0.) else f(t))['I6'] and not check(monkeypatch, both=lambda t: 0. if t == ('kin2x0.5', 25, 0.) else f(t))['I6']
    assert not check(monkeypatch, both=lambda t: 0. if t == ('vsn1x2', 400, 0.) else f(t))['I7'] and check(monkeypatch, both=lambda t: 0. if t == ('vsn1x2', 25, 0.) else f(t))['I7']
    assert not check(monkeypatch, both=lambda t: .5)['I8'] and not check(monkeypatch, V=lambda t: .6 if t == ('none', 100, .10) else .3)['I9'] and not check(monkeypatch, V=lambda t: None if t == ('vsn1x2', 100, .10) else .3)['I9']
    assert check(monkeypatch, V=lambda t: .6 if t[1] == 25 else .3)['I9']


def test_edges_of_the_lines(monkeypatch):
    at = lambda val, key: (lambda t: val if t == key else default_S(t))
    assert check(monkeypatch, S=at(.50, ('vsn1x2', 100, .10)))['I1'] and not check(monkeypatch, S=at(.499, ('vsn1x2', 100, .10)))['I1']
    assert check(monkeypatch, S=at(.35, ('kin2x0.5', 100, .10)))['I2'] and not check(monkeypatch, S=at(.351, ('kin2x0.5', 100, .10)))['I2']
    assert check(monkeypatch, both=lambda t: .75)['I6'] and not check(monkeypatch, both=lambda t: .74)['I6'] and check(monkeypatch, both=lambda t: .25)['I8'] and not check(monkeypatch, both=lambda t: .26)['I8']


def test_undefined_share_never_holds(monkeypatch):
    v = check(monkeypatch, S=lambda t: None); assert not any(v[i] for i in ('I1', 'I2', 'I3', 'I4', 'I5', 'I10'))


def test_collapse_needs_two_kinetics_and_uses_all_diagonals():
    S = {t: default_S(t) for t in Q.tasks()}; assert Q.collapse(S) == 3
    for k in ('none', 'kin2x0.5'): S[(k, 100, .10)] = .95
    assert Q.collapse(S) == 1
    S = {t: default_S(t) for t in Q.tasks()}; S[('none', 400, .10)] = 0.; assert Q.collapse(S) == 2
    S = {t: default_S(t) for t in Q.tasks()}; S[('none', 25, .20)] = None; assert Q.collapse(S) == 2


def test_diagonals_are_equal_products():
    for d in Q.DIAGONALS:
        x = [c*np.sqrt(o) for c, o in d]; assert np.allclose(x, x[0]); assert all((Q.KINETICS[0], o, c) in Q.tasks() for c, o in d)
    assert sorted(len(d) for d in Q.DIAGONALS) == [2, 2, 3]


def test_describe_on_a_small_case_uses_the_right_frames():
    rng = np.random.default_rng(0); e1, e2 = toy(1., rng), toy(0., rng); c = np.stack([np.full_like(e1, 2), e1, e2]); cs = dict(cls=np.stack([c, c]).astype(np.int8), times=np.array([0., 60., 300.]), gains=np.ones((48, 16)))
    d = Q.describe(cs, 0); assert d['S_noise_end'] == pytest.approx(1.) and abs(d['S']) < .2 and d['both'] == 1.


# ------------------------------------------------------------- gates and run
def gate_rows(cv=0., tail=True, band=0, gains=None, end=None, share=None):
    rng = np.random.default_rng(0); e = toy(0., rng).tolist() if end is None else end; f = [list(x) for x in e]
    for i in range(band): f[i] = [1 if v == 0 else v for v in f[i]]
    lv = lambda i, q: dict(level=i, end_cls=q, noise_end_cls=q, end_G=[[1.]*16]*48, end_N=[[1.]*16]*48, constant_tail=tail, budget=1e-14, hit_fraction=0., projection_rate=0.)
    g = Q.gain_matrix(cv, 1, range(48)) if gains is None else gains
    return [dict(task=['none', 100, cv], histories=list(range(48)), gains=np.asarray(g).tolist(), levels=[lv(0, e), lv(1, f)])]


def test_gates_flag_each_failure():
    s = M.start_point(); g, v = Q.gates(gate_rows(), [], s, None); assert all(g.values()) and 'null_share' in g
    assert not Q.gates(gate_rows(tail=False), [], s, None)[0]['constant_tail'] and not Q.gates(gate_rows(band=10), [], s, None)[0]['fine_coarse_end']
    bad = toy(1., np.random.default_rng(0)).tolist(); assert not Q.gates(gate_rows(end=bad), [], s, None)[0]['null_share'] and Q.gates(gate_rows(cv=.10, end=bad), [], s, None)[0].get('null_share', True)
    big = Q.gain_matrix(.10, 1, range(48)).copy(); big[3, 0] *= 1.01; assert not Q.gates(gate_rows(cv=.10, gains=big), [], s, None)[0]['replicate_gains']
    same = np.repeat(Q.gain_matrix(.10, 1, [0]), 48, 0); assert not Q.gates(gate_rows(cv=.10, gains=same), [], s, None)[0]['replicate_gains']
    assert not Q.gates(gate_rows(), [], s, None, dict(classes=True, levels=False, times=True))[0]['replay_identity'] and Q.gates(gate_rows(), [], s, None, dict(classes=True, levels=True, times=True))[0]['replay_identity']
    for key in ('budget', 'hit_fraction', 'projection_rate'):
        r = gate_rows(); r[0]['levels'][1][key] = 1.; assert not all(Q.gates(r, [], s, None)[0].values())
    ref = dict(case=['x', .2], success=dict(BDF=True, Radau=True), solver_difference=1e-7, em_difference=[.01, .02], em_endpoint=[1e-9, 1e-9], end_classes_equal=[True, True], class_agreement=[1., 1.], order_ratio=2.)
    assert all(Q.gates(gate_rows(), [ref], s, None)[0].values())
    for k, v, gate in (('solver_difference', 2e-6, 'reference_solver'), ('em_endpoint', [1e-3, 3e-3], 'reference_endpoint'), ('success', dict(BDF=True, Radau=False), 'reference_solver'), ('end_classes_equal', [True, False], 'reference_endpoint'),
                       ('class_agreement', [1., .98], 'reference_class_agreement'), ('order_ratio', 1.1, 'reference_order'), ('order_ratio', 3., 'reference_order')):
        assert not Q.gates(gate_rows(), [dict(ref, **{k: v})], s, None)[0][gate]
    assert Q.gates(gate_rows(), [dict(ref, order_ratio=None)], s, None)[0]['reference_order'] and not Q.gates(gate_rows(), [], dict(s, residual=1e-6), None)[0]['start_residual']


def test_normals_shared_detects_a_changed_vector():
    rows = [dict(task=['none', 100, c], gains=Q.gain_matrix(c, 1, range(48)).tolist()) for c in (.05, .10, .20, 0.)]; assert Q.normals_shared(rows)
    rows[1]['gains'][0][0] *= 1.001; assert not Q.normals_shared(rows) and not Q.normals_shared([rows[3]])


def test_references_agree_on_a_short_horizon(monkeypatch):
    monkeypatch.setattr(Q, 'NOISE_UNITS', 2); monkeypatch.setattr(Q, 'TAIL_UNITS', 3)
    for c in (('kin2x0.5', .20), ('none', 0.)):
        r = Q.reference(c, seed=5, rtol=1e-10, atol=1e-12); assert r['solver_difference'] < 1e-6 and r['em_endpoint'][0] < 1e-2 and all(r['success'].values()) and len(r['class_agreement']) == 2
    assert len(Q.REFERENCES) == 4


def test_run_refuses_without_or_with_changed_registration(tmp_path, monkeypatch):
    monkeypatch.setattr(Q, 'PROTOCOL', tmp_path/'p.json')
    with pytest.raises(SystemExit, match='not registered'): Q.main(['--mode', 'run', '--output', str(tmp_path/'o')])
    (tmp_path/'p.json').write_text('{"input_sha256": {}}')
    with pytest.raises(SystemExit, match='inputs differ'): Q.main(['--mode', 'run', '--output', str(tmp_path/'o')])
    assert not (tmp_path/'o').exists()


def registered(tmp_path, monkeypatch):
    p = tmp_path/'p.json'; p.write_text(json.dumps(dict(input_sha256={str(q): M.sha(q) for q in Q.input_paths()}))); monkeypatch.setattr(Q, 'PROTOCOL', p)


def test_full_run_path_on_short_runs(tmp_path, monkeypatch):
    if not Q.REPLAY_CASE.exists(): pytest.skip('saved case not on this machine')
    monkeypatch.setattr(Q, 'NOISE_UNITS', 1); monkeypatch.setattr(Q, 'TAIL_UNITS', 1); monkeypatch.setattr(Q, 'REFERENCES', ()); monkeypatch.setattr(Q, 'replay', lambda: dict(classes=True, levels=True, times=True))
    rb = Q.run_batch; monkeypatch.setattr(Q, 'run_batch', lambda t, d, **k: rb(t, d, seed=5, noise_units=1, total_units=2)); registered(tmp_path, monkeypatch)
    r = Q.main(['--mode', 'run', '--output', str(tmp_path/'o'), '--workers', '4'])
    assert not r['failures'] and r['gates']['complete'] and r['gates']['two_implementations'] and r['gates']['normals_shared'] and r['gates']['replicate_gains'] and set(r['items'])|{'checks_pass'} == set(S.ITEMS)
    res = json.loads((tmp_path/'o/result.json').read_text()); assert len(res['all_batches']) == 36 and len(list((tmp_path/'o/cases').glob('*.npz'))) == 36
    S.main(str(tmp_path/'o'), forecasts={k: .5 for k in S.ITEMS})
    with pytest.raises(FileExistsError): Q.main(['--mode', 'run', '--output', str(tmp_path/'o')])


def test_failures_are_preserved_and_unqualify(tmp_path, monkeypatch):
    monkeypatch.setattr(Q, 'execute', lambda *a: ([], [], [], [dict(job=['batch'], error='boom')])); registered(tmp_path, monkeypatch)
    r = Q.main(['--mode', 'run', '--output', str(tmp_path/'o')]); assert not r['qualified'] and r['failures']
    with pytest.raises(SystemExit): S.main(str(tmp_path/'o'), forecasts={k: .5 for k in S.ITEMS})


def test_worker_returns_each_kind_and_restores_omega(tmp_path, monkeypatch):
    monkeypatch.setattr(Q, 'run_batch', lambda t, d, **k: dict(task=t)); monkeypatch.setattr(Q, 'reference', lambda c, **k: dict(case=c)); monkeypatch.setattr(Q, 'replay', lambda: 'r'); monkeypatch.setattr(Q.resource, 'setrlimit', lambda *a: None)
    assert Q.run_job(('batch', 't'), 'd', {})['row'] == dict(task='t') and Q.run_job(('reference', 'c'), 'd', {})['reference'] == dict(case='c') and Q.run_job(('replay', None), 'd', {})['replay'] == 'r'


# ------------------------------------------------------------- scorer
def test_scorer_readings_and_brier():
    b = {'none-O100-CV0.10': dict(S=.8), 'kin2x0.5-O100-CV0.10': dict(S=.2), 'x-O100-CV0.00': dict(S=.0), 'y': dict(S=None), 'z': dict(S=.5)}
    it = dict.fromkeys(S.ITEMS, False); r = S.reading(it, b); assert any('gain decides' in q for q in r) and any('chance decides' in q for q in r) and any('undefined' in q for q in r) and any('mixed' in q for q in r) and not any('CV0.00' in q for q in r)
    assert any('I5 fails' in q for q in r) and any('I9 fails' in q for q in r) and not any('I6+I7' in q for q in r) and not any('I8 with' in q for q in r) and not any('I1+I2' in q for q in r)
    r = S.reading(dict.fromkeys(S.ITEMS, True), b); assert any('I6+I7' in q for q in r) and any('I8 with' in q for q in r) and any('one number' in q for q in r) and any('holds the count' in q for q in r) and any('I1+I2' in q for q in r)
    r = S.reading(dict(dict.fromkeys(S.ITEMS, True), I8=False), b); assert not any('I8 with' in q for q in r) and any('I6+I7' in q for q in r)
    r = S.reading(dict(dict.fromkeys(S.ITEMS, False), I8=True, I6=True), b); assert any('I8 with' in q for q in r) and not any('I6+I7' in q for q in r)
    assert S.point(.65) == 'gain decides which cells' and S.point(.35) == 'chance decides which cells' and S.point(.649) == 'mixed' and S.point(.351) == 'mixed'
    with pytest.raises(SystemExit): S.brier({'I1': .5}, it)
    assert S.brier(dict.fromkeys(S.ITEMS, 1.), dict.fromkeys(S.ITEMS, True)) == 0. and S.brier(dict.fromkeys(S.ITEMS, .5), it) == .25
