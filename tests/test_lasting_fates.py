import importlib.util
import json
import math

import numpy as np
import pytest
from scipy.stats import chi2

from benchmarks.stage_response import commitment_speed as M
from benchmarks.stage_response import high_both_progenitor as H
from benchmarks.stage_response import lasting_fates as F
from benchmarks.stage_response import noise_gain_map as Q

P = H.REPO/'archive/study-launches/2026-11-25-lasting-fates/design/score_lasting_fates.py'
spec = importlib.util.spec_from_file_location('score_lf', P); S = importlib.util.module_from_spec(spec); spec.loader.exec_module(S)
needs_settled = pytest.mark.skipif(not (F.SETTLED_A/'cases').exists(), reason='noise-gain-settled outputs not on this machine')
T = F.sample_times()


# ------------------------------------------------------------- constants and tasks
def test_seeds_are_distinct_and_fresh():
    assert F.SEED == 20261215 and F.PILOT_SEED == Q.PILOT_SEED == 20261206 and F.REPLAY_SEED == Q.SEED == 20261205
    assert len({F.SEED, F.PILOT_SEED, F.REPLAY_SEED, 20261210}) == 4


def test_grid_and_tasks():
    assert (F.OMEGAS, F.CVS, F.KINETICS) == ((25, 50, 100), (0., .15, .30), ('none', 'kin2x0.5', 'vsn1x2'))
    t = F.tasks(); assert len(t) == len(set(t)) == 30 and sum(x[3] == 'coloured' for x in t) == 3
    assert [x[:3] for x in t if x[3] == 'coloured'] == [(k, 25, .15) for k in F.KINETICS]
    assert len({F.name_of(x) for x in t}) == 30 and F.name_of(('none', 25, .15, 'coloured')) == 'none-O25-CV0.15-coloured'


def test_time_constants():
    assert F.TOTAL == 600 and F.WINDOW == (200, 600) and F.SAMPLE == .125 and len(T) == 4801 and T[-1] == 600 and np.allclose(np.diff(T), .125)
    hours_per_unit = 2.3/math.log(2); assert F.LAG == round(24/hours_per_unit/F.SAMPLE) == 58
    assert F.TAU_C == pytest.approx(4.72/2.1) and F.C_MATCH == pytest.approx(math.sqrt((1+F.TAU_C)/(2*F.TAU_C))) and F.C_MATCH == pytest.approx(.850, abs=5e-4)
    assert 2*F.TAU_C*F.C_MATCH**2 == pytest.approx(1+F.TAU_C)                 # low-frequency power ratio coloured/white = 3.25


def test_limits_change_only_the_hit_fraction():
    changed = {k for k in M.LIMITS if F.LIMITS[k] != M.LIMITS[k]}; assert changed == {'projection_hit_fraction'} and F.LIMITS['projection_hit_fraction'] == .10
    assert F.LIMITS['normalized_projection_rate'] == .005 and F.LIMITS['eta_variance'] == F.LIMITS['eta_autocorrelation'] == .02
    assert F.LINES == dict(P24=.99, K400=.90, dN=.05, P24_all=.98, colour_factor=2., colour_min=3)
    assert F.FORECASTS == dict(L1=.93, L2=.80, L3=.75, L4=.85, L5=.85, L6=.70, L7=.60, L8=.55, L9=.85, L10=.65) == S.FORECAST


def test_jobs_and_inputs():
    j = F.jobs_for(); assert len(j) == 1+4+30 == len(set(j)) and j[0] == ('replay', None)
    assert [x[1] for x in j if x[0] == 'reference'] == list(Q.REFERENCES) and [x[1] for x in j if x[0] == 'batch'] == F.tasks()
    q = F.input_paths(); assert len(q) == len(set(q)) == 4 and all(p.exists() for p in q if 'noise-gain-settled-v1' not in str(p))
    assert all(t in F.tasks() for t in F.FEASIBILITY)


def test_run_mode_refuses_without_protocol(tmp_path):
    if F.PROTOCOL.exists():
        pytest.skip('registered')
    with pytest.raises(SystemExit, match='not registered'):
        F.main(['--mode', 'run', '--output', str(tmp_path/'x')])


# ------------------------------------------------------------- labels and readouts
def test_labels_carry_forward():
    c = np.array([2, 0, 2, 3, 1, 2, 0]); assert F.labels(c).tolist() == [-1, 0, 0, 0, 1, 1, 0] == F.labels_loop(c).tolist() == S.carry(c).tolist()


def test_label_implementations_agree():
    rng = np.random.default_rng(1); c = rng.integers(0, 4, (300, 3, 5)).astype(np.int8); c[:40, 0, 0] = 2
    assert np.array_equal(F.labels(c), F.labels_loop(c)) and np.array_equal(F.labels(c), S.carry(c))


def synthetic():
    """Two histories, two cells: one stays N, one switches N->G at t = 300 via class 2, one G throughout, one never labelled."""
    c = np.full((len(T), 2, 2), 2, np.int8); c[:, 0, 0] = 0
    c[:, 0, 1] = 0; c[(T > 299) & (T < 300), 0, 1] = 2; c[T >= 300, 0, 1] = 1
    c[:, 1, 0] = 1
    return c


def test_readouts_on_a_known_case():
    r = F.readouts(synthetic(), T)
    assert r['switches'] == 1 and r['n_to_g'] == 1 and r['g_to_n'] == 0 and r['labelled'] == 3
    assert r['r'] == pytest.approx(100/(3*400)) and r['K400'] == pytest.approx(2/3)
    i0, i1 = F.window_index(T); pairs = 3*(i1-i0+1-58); bad = 58                    # pairs straddling the switch
    assert r['P24'] == pytest.approx((pairs-bad)/pairs)
    assert r['dN'] == pytest.approx(.25) and r['formation'] == [None, None] and r['formed'] == 0.


def test_poisson_interval():
    r = F.readouts(synthetic(), T); s = 100/(3*400)
    assert r['r_low'] == pytest.approx(chi2.ppf(.05, 2)/2*s) and r['r_high'] == pytest.approx(chi2.ppf(.95, 4)/2*s)
    c = np.zeros((len(T), 1, 2), np.int8); z = F.readouts(c, T); assert z['switches'] == 0 and z['r'] == 0. and z['r_low'] == 0. and z['r_high'] == pytest.approx(chi2.ppf(.95, 2)/2*100/(2*400))


def test_readouts_unlabelled_gives_none():
    z = F.readouts(np.full((len(T), 1, 2), 3, np.int8), T); assert z['r'] is None and z['P24'] is None and z['K400'] is None and z['r_low'] is None


def test_formation_time():
    c = np.full((len(T), 1, 4), 2, np.int8); c[T >= 10, 0, :2] = 0; c[T >= 12.5, 0, 2:] = 1
    assert F.readouts(c, T)['formation'] == [12.5]


def test_three_implementations_agree_on_random_switching():
    rng = np.random.default_rng(3); c = np.zeros((len(T), 3, 4), np.int8)
    for h in range(3):
        for k in range(4):
            flips = np.sort(rng.choice(len(T), rng.integers(0, 6), replace=False)); v = rng.integers(0, 2)
            for i in range(len(T)):
                if i in flips: v = 1-v
                c[i, h, k] = v
    c[rng.random(c.shape) < .05] = 2
    a, b, s = F.readouts(c, T), F.readouts_loop(c, T), S.quantities(c, T)
    for k in ('r', 'P24', 'K400', 'dN'):
        assert a[k] == pytest.approx(b[k], abs=1e-12) and a[k] == pytest.approx(s[k], abs=1e-12)
    assert a['switches'] == s['switches']


# ------------------------------------------------------------- items
def base(P24=.995, K400=.95, r=.01, sw=10, dN=.01):
    return dict(P24=P24, K400=K400, r=r, switches=sw, dN=dN)


def grid(over=None):
    R = {}
    for t in F.tasks():
        o, c = t[1], t[2]; R[t] = base(r=.01*(100/o)*(1 if c else 1.2), sw=10)
        if t[3] == 'coloured': R[t] = base(r=.10, sw=50)
    for t, v in (over or {}).items():
        R[t] = dict(R[t], **v)
    return R


def test_items_all_hold_on_a_good_grid():
    assert all(F.items(grid()).values())


@pytest.mark.parametrize('val,expect', [(.99, True), (.99-1e-9, False)])
def test_P24_edge(val, expect):
    assert F.items(grid({('none', 25, .15, 'white'): dict(P24=val)}))['L1'] is expect


def test_L5_L9_L10_edges():
    assert F.items(grid({('none', 25, .15, 'white'): dict(K400=.90)}))['L5'] and not F.items(grid({('none', 25, .15, 'white'): dict(K400=.8999)}))['L5']
    assert F.items(grid({('none', 25, .15, 'white'): dict(dN=.05)}))['L9'] and not F.items(grid({('none', 25, .15, 'white'): dict(dN=.0501)}))['L9']
    g = grid({('vsn1x2', 100, 0., 'white'): dict(P24=.98)}); assert F.items(g)['L10']
    g = grid({('vsn1x2', 100, 0., 'white'): dict(P24=.9799)}); assert not F.items(g)['L10']
    g = grid({('vsn1x2', 25, .15, 'coloured'): dict(P24=.5)}); assert F.items(g)['L10']          # coloured not in L10


def test_L6_tie_fails():
    g = grid({('kin2x0.5', 25, .15, 'white'): dict(r=0.), ('kin2x0.5', 100, .15, 'white'): dict(r=0.)}); assert not F.items(g)['L6']


def test_L7_rules():
    k = ('none', 25, .15)
    assert not F.items(grid({k+('coloured',): dict(r=.0199), k+('white',): dict(r=.01), ('kin2x0.5', 25, .15, 'coloured'): dict(r=.0199), ('kin2x0.5', 25, .15, 'white'): dict(r=.01)}))['L7']
    assert F.items(grid({k+('coloured',): dict(r=.02), k+('white',): dict(r=.01), ('kin2x0.5', 25, .15, 'coloured'): dict(r=.0199), ('kin2x0.5', 25, .15, 'white'): dict(r=.01)}))['L7']
    zero = {k+('white',): dict(r=0., switches=0), ('kin2x0.5', 25, .15, 'white'): dict(r=0., switches=0), ('vsn1x2', 25, .15, 'white'): dict(r=0., switches=0)}
    assert not F.items(grid({**zero, **{t+('coloured',): dict(switches=2, r=.001) for t in [(q, 25, .15) for q in F.KINETICS]}}))['L7']
    assert F.items(grid({**zero, **{t+('coloured',): dict(switches=3, r=.001) for t in [(q, 25, .15) for q in F.KINETICS][:2]}}))['L7']


def test_L8_equal_holds_and_none_fails():
    g = grid({**{(k, 25, .30, 'white'): dict(r=.04) for k in F.KINETICS}, **{(k, 25, 0., 'white'): dict(r=.04) for k in F.KINETICS}}); assert F.items(g)['L8']
    g = grid({('vsn1x2', 25, .30, 'white'): dict(r=.0401), ('vsn1x2', 25, 0., 'white'): dict(r=.04)}); assert not F.items(g)['L8']
    g = grid({('vsn1x2', 25, 0., 'white'): dict(r=None)}); assert not F.items(g)['L8']


def test_brier():
    o = {k: True for k in F.FORECASTS}; assert F.brier(o) == pytest.approx(np.mean([(1-v)**2 for v in F.FORECASTS.values()]))


def write_fake(out, rng):
    (out/'cases').mkdir(parents=True); R = {}
    for t in F.tasks():
        c = np.zeros((2, len(T), 2, 3), np.int8); c[:, :, 1, :] = 1
        for li in (0, 1):
            for h in range(2):
                for k in range(3):
                    for i in sorted(rng.choice(np.arange(1600, len(T)), rng.integers(0, 3), replace=False)):
                        c[li, i:, h, k] = 1-c[li, i, h, k]
        np.savez_compressed(out/'cases'/f'{F.name_of(t)}.npz', cls=c, times=T)
        R[t] = F.readouts(c[0], T)
    return R


def test_scorer_agrees_with_runner_end_to_end(tmp_path):
    R = write_fake(tmp_path, np.random.default_rng(7)); it = F.items(R)
    (tmp_path/'result.json').write_text(json.dumps(dict(items=it, qualified=True, gates={}, brier=F.brier(it))))
    L, b, agree = S.main(tmp_path); assert agree and L == it and b == pytest.approx(F.brier(it))


# ------------------------------------------------------------- integrator
def test_white_path_is_noise_gain_map_bitwise():
    g = Q.gain_matrix(.15, 11, range(2))
    _, c1, G1, T1, d = F.integrate('kin2x0.5', 25, g, range(2), 11, total=2, noise='white')
    _, c0, G0, T0, _ = Q.integrate('kin2x0.5', 25, g, range(2), 11, 2, 2)
    assert d is None and np.array_equal(T1, T0) and np.array_equal(c1, c0) and np.array_equal(G1, G0[:, ::8])


def test_noise_kind_is_checked():
    with pytest.raises(ValueError):
        F.integrate('none', 25, np.ones((1, H.N0)), [0], 1, total=1, noise='pink')


def test_coloured_differs_from_white_and_is_deterministic():
    g = Q.gain_matrix(.15, 12, range(2))
    a = F.integrate('none', 25, g, range(2), 12, total=2, noise='coloured'); b = F.integrate('none', 25, g, range(2), 12, total=2, noise='coloured')
    w = F.integrate('none', 25, g, range(2), 12, total=2, noise='white')
    assert np.array_equal(a[2], b[2]) and not np.array_equal(a[2], w[2]) and a[4]['samples'] == 2*H.N0*3*2*H.PER_UNIT//F.ETA_EVERY


def test_coloured_levels_track_each_other():
    g = Q.gain_matrix(.15, 13, range(4)); lev, c, G, _, _ = F.integrate('none', 25, g, range(4), 13, total=3, noise='coloured')
    assert np.abs(G[0]-G[1]).max() < .05 and np.isfinite(G).all()


def test_eta_stats_on_an_exact_ou():
    rng = np.random.default_rng(5); a = F.ou_factor(F.ETA_EVERY*H.FINE); b = math.sqrt(1-a*a); e = rng.standard_normal(4000)
    acc = F.EtaStats(round(F.TAU_C/(F.ETA_EVERY*H.FINE)))
    for _ in range(3000):
        acc.add(e); e = a*e+b*rng.standard_normal(4000)
    r = acc.result(); assert abs(r['variance']-1) < .01 and abs(r['autocorrelation']-r['expected']) < .01 and r['expected'] == pytest.approx(math.exp(-1), abs=1e-3)


def test_variance_matching_on_a_linear_gene():
    """dx = (1-x)dt + noise with p+d = 2 and Omega 1: white and matched coloured both give stationary variance 1."""
    rng = np.random.default_rng(6); n, dt = 3000, H.FINE; a = F.ou_factor(dt); b = math.sqrt(1-a*a)
    xw = np.ones(n); xc = np.ones(n); eta = rng.standard_normal(n); vw, vc = [], []
    for k in range(int(40/dt)):
        z = rng.standard_normal(n)
        xw = xw+dt*(1-xw)+math.sqrt(dt*2)*z
        xc = xc+dt*(1-xc)+math.sqrt(dt*2)*F.C_MATCH*math.sqrt(dt)*eta; eta = a*eta+b*z
        if k*dt > 15 and k % 400 == 0:
            vw.append(xw.var()); vc.append(xc.var())
    assert np.mean(vw) == pytest.approx(1, abs=.04) and np.mean(vc) == pytest.approx(1, abs=.06)


# ------------------------------------------------------------- batches, gates, replay
def small_rows(seed=14):
    return [F.run_batch(t, None, seed=seed, total=2, histories=range(8)) for t in (('none', 25, .15, 'white'), ('none', 25, .15, 'coloured'), ('kin2x0.5', 50, 0., 'white'))]


def test_batch_rows_and_gates_pass_structurally():
    rows = small_rows(); g, v = F.gates(rows, [], M.start_point(), full=False)
    for k in ('start_residual', 'start_stable', 'start_coexpressing', 'budget', 'projection_rate', 'replicate_gains', 'normals_shared', 'fine_coarse_end', 'fine_coarse_mean_GN'):
        assert g[k], k
    assert rows[1]['eta'] is not None and rows[0]['eta'] is None and 'complete' not in g


def test_gate_edges():
    rows = small_rows(); start = M.start_point()
    rows[0]['levels'][0]['hit_fraction'] = .10; assert F.gates(rows, [], start, full=False)[0]['projection_hits']
    rows[0]['levels'][0]['hit_fraction'] = .1001; assert not F.gates(rows, [], start, full=False)[0]['projection_hits']
    rows[1]['eta'] = dict(variance=1.0199, autocorrelation=.3899, expected=.37); assert F.gates(rows, [], start, full=False)[0]['eta']
    rows[1]['eta'] = dict(variance=1.0201, autocorrelation=.37, expected=.37); assert not F.gates(rows, [], start, full=False)[0]['eta']
    rows[1]['eta'] = dict(variance=1., autocorrelation=.3901, expected=.37); assert not F.gates(rows, [], start, full=False)[0]['eta']
    rows[1]['eta'] = None; assert not F.gates(rows, [], start, full=False)[0]['eta']


def test_complete_needs_every_task_and_the_replay():
    rows = small_rows(); g, _ = F.gates(rows, [], M.start_point(), rep=dict(a=True)); assert not g['complete'] and g['replay_identity']
    g, _ = F.gates(rows, [], M.start_point(), rep=dict(a=True, b=False)); assert not g['replay_identity']


def test_assess_marks_failures_unqualified(tmp_path):
    rows = small_rows(); r = F.assess(tmp_path, rows, [], [dict(a=True)], [dict(job=['x'], error='boom')], M.start_point())
    assert r['qualified'] is False and r['gates']['no_failed_job'] is False and 'items' not in r


def test_replicate_gain_blocks_detected():
    rows = small_rows(); G = np.array(rows[0]['gains']); G[1, 0] *= 1.01; rows[0]['gains'] = G.tolist()
    assert not F.gates(rows, [], M.start_point(), full=False)[0]['replicate_gains']


@needs_settled
def test_replay_is_bitwise_for_one_history():
    assert all(F.replay(histories=[5]).values())


# ------------------------------------------------------------- added after mutation testing
def test_coloured_inputs_match_the_recursion():
    rng = np.random.default_rng(31); z = rng.standard_normal((8, 2, 3, 3)); e0 = rng.standard_normal((2, 3, 3)); a, b = .9, math.sqrt(1-.81)
    fine, coarse, e, used = F.coloured_inputs(e0, z, a, b)
    ref = [e0]
    for k in range(8): ref.append(a*ref[-1]+b*z[k])
    assert np.allclose(used, np.array(ref[:8])) and np.allclose(e, ref[8]) and np.allclose(fine, F.C_MATCH*math.sqrt(H.FINE)*used)
    assert np.allclose(coarse, F.C_MATCH*math.sqrt(2*H.FINE)*(used[0::2]+used[1::2])/2) and coarse.shape[0] == 4


def test_eta_start_has_its_own_stream():
    e = F.eta_start(41, [0, 3]); assert e.shape == (2, H.N0, 3)
    assert np.array_equal(e[1, 5], np.random.default_rng([41, 9, 3, 5]).standard_normal(3)) and not np.allclose(e[1, 5], np.random.default_rng([41, 7, 3, 5]).standard_normal(3))


def test_integrated_eta_stays_unit_variance():
    g = Q.gain_matrix(.15, 42, range(4)); d = F.integrate('none', 25, g, range(4), 42, total=3, noise='coloured')[4]
    assert abs(d['variance']-1) < .35 and d['expected'] == pytest.approx(math.exp(-round(F.TAU_C/(F.ETA_EVERY*H.FINE))*F.ETA_EVERY*H.FINE/F.TAU_C), abs=1e-12)


def test_eta_expected_is_exact_at_the_lag():
    acc = F.EtaStats(225); acc.add(np.ones(3)); acc.add(np.ones(3)); assert acc.result()['expected'] == pytest.approx(math.exp(-2.25/F.TAU_C), abs=1e-12)


def test_row_diagnostics_come_from_the_batch():
    t = ('kin2x0.5', 25, .30, 'white'); g = Q.gain_matrix(.30, 43, range(8)); lev = F.integrate(t[0], 25, g, range(8), 43, total=15)[0]
    row = F.run_batch(t, None, seed=43, total=15, histories=range(8)); sc = M.scale_bounds(M.factors(t[0]))
    for li, b in enumerate(lev):
        hf = b.hits/np.maximum(b.cell_steps, 1); assert hf.max() > hf.min() > 0
        assert row['levels'][li]['hit_fraction'] == float(hf.max())
        assert row['levels'][li]['projection_rate'] == float((b.correction/(H.N0*15*sc)).max()) > 0


def test_replay_detects_differences(tmp_path, monkeypatch):
    monkeypatch.setattr(F, 'REPLAY_UNITS', 2); monkeypatch.setattr(F, 'SETTLED_A', tmp_path); (tmp_path/'cases').mkdir()
    g = Q.gain_matrix(F.REPLAY_TASK[2], F.REPLAY_SEED, range(48))
    _, c, G, T2, _ = F.integrate(F.REPLAY_TASK[0], F.REPLAY_TASK[1], g[:1], [0], F.REPLAY_SEED, 2)
    GS = np.repeat(G, 8, axis=1)[:, :len(T2)]
    def save(c, GS):
        np.savez(tmp_path/'cases'/f'{Q.name_of(F.REPLAY_TASK)}.npz', cls=c, GN=GS, times=T2, gains=g)
    save(c, GS); assert all(F.replay(histories=[0]).values())
    c2 = c.copy(); c2[0, 5, 0, 3] = 3 if c2[0, 5, 0, 3] != 3 else 2; save(c2, GS); r = F.replay(histories=[0]); assert not r['classes'] and r['levels']
    G2 = GS.copy(); G2[1, 8, 0, 2, 0] += 1e-6; save(c, G2); r = F.replay(histories=[0]); assert r['classes'] and not r['levels']


def test_becoming_labelled_inside_the_window_is_not_a_switch():
    c = np.full((len(T), 1, 2), 2, np.int8); c[:, 0, 0] = 0; c[T >= 300, 0, 1] = 1
    r = F.readouts(c, T); s = S.quantities(c, T); b = F.readouts_loop(c, T)
    assert r['switches'] == s['switches'] == 0 and r['labelled'] == 1 and r['P24'] == 1. == s['P24'] == b['P24'] and r['K400'] == 1. == s['K400'] == b['K400'] and b['r'] == 0.


def test_L2_and_L3_read_their_own_batches():
    i = F.items(grid({('none', 25, 0., 'white'): dict(P24=.9)})); assert not i['L2'] and i['L1'] and i['L3']
    i = F.items(grid({('kin2x0.5', 25, .15, 'white'): dict(P24=.9)})); assert not i['L3'] and i['L1'] and i['L4'] and i['L2']


def full_rows():
    r0 = F.run_batch(('none', 25, .15, 'white'), None, seed=44, total=2, histories=range(8)); rows = []
    for t in F.tasks():
        r = json.loads(json.dumps(r0)); r['task'] = list(t); r['histories'] = list(range(48)); rows.append(r)
    return rows


def test_complete_needs_the_references():
    rows = full_rows(); refs = [dict(em_endpoint=[0, 0], end_classes_equal=[True, True], class_agreement=[1, 1], order_ratio=None, solver_difference=0, success=dict(BDF=True))]
    assert F.gates(rows, refs*4, M.start_point(), rep=dict(a=True))[0]['complete'] and not F.gates(rows, refs*3, M.start_point(), rep=dict(a=True))[0]['complete']
    assert not F.gates(rows[:-1], refs*4, M.start_point(), rep=dict(a=True))[0]['complete']


def test_fine_coarse_gate_edges():
    rows = small_rows(); start = M.start_point(); B = H.published_bounds(H.params())
    G = np.array(rows[0]['levels'][1]['GN_end']); G[..., 1] += .031*B[1]; rows[0]['levels'][1]['GN_end'] = G.tolist(); assert not F.gates(rows, [], start, full=False)[0]['fine_coarse_mean_GN']
    rows = small_rows(); c = np.array(rows[0]['levels'][1]['cls_end']); c[:3] = (c[:3]+1) % 4; rows[0]['levels'][1]['cls_end'] = c.tolist(); assert not F.gates(rows, [], start, full=False)[0]['fine_coarse_end']


def test_hit_gate_reads_white_batches_only():
    rows = small_rows(); start = M.start_point()
    for q in rows[1]['levels']: q['hit_fraction'] = .5
    g, v = F.gates(rows, [], start, full=False); assert g['projection_hits'] and v['hit_fraction_coloured'] == .5 and v['hit_fraction'] < .5
    rows[2]['levels'][1]['hit_fraction'] = .11; assert not F.gates(rows, [], start, full=False)[0]['projection_hits']


def fake_case(switches=0, dense=False):
    c = np.zeros((2, len(T), 2, 3), np.int8); c[:, :, 1] = 1
    for i in range(switches):
        k = 1700+200*i; c[:, k:, 0, 0] = 1-c[:, k, 0, 0][:, None]
    if dense:
        for k in range(1600, len(T), 30): c[:, k:] = 1-c[:, k:]
    return c


def scenario(tmp_path, spec, flip=False):
    (tmp_path/'cases').mkdir(); R = {}
    for t in F.tasks():
        c = fake_case(**spec.get(t, {})); np.savez_compressed(tmp_path/'cases'/f'{F.name_of(t)}.npz', cls=c, times=T); R[t] = F.readouts(c[0], T)
    it = F.items(R); shown = {k: (not v if flip else v) for k, v in it.items()}
    (tmp_path/'result.json').write_text(json.dumps(dict(items=shown, qualified=True, gates={}, brier=F.brier(it))))
    L, b, agree = S.main(tmp_path); return it, L, agree


def test_scorer_colour_needs_three_switches_when_white_is_silent(tmp_path):
    it, L, agree = scenario(tmp_path, {(k, 25, .15, 'coloured'): dict(switches=2) for k in F.KINETICS}); assert not it['L7'] and not L['L7'] and agree


def test_scorer_L6_reads_every_kinetics(tmp_path):
    it, L, agree = scenario(tmp_path, {(k, 25, .15, 'white'): dict(switches=3) for k in F.KINETICS[:2]}); assert not it['L6'] and not L['L6'] and agree


def test_scorer_L10_ignores_coloured(tmp_path):
    it, L, agree = scenario(tmp_path, {('none', 25, .15, 'coloured'): dict(dense=True)}); assert it['L10'] and L['L10'] and agree


def test_scorer_reports_disagreement(tmp_path):
    _, _, agree = scenario(tmp_path, {}, flip=True); assert not agree
