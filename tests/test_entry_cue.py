import importlib.util
import json

import numpy as np
import pytest

from benchmarks.stage_response import entry_cue as E
from embryo.regulation import RegulatoryNetwork

P = E.REPO/'archive/study-launches/2026-11-26-entry-cue/design/score_entry_cue.py'
spec = importlib.util.spec_from_file_location('score_ec', P); S = importlib.util.module_from_spec(spec); spec.loader.exec_module(S)
needs_geometry = pytest.mark.skipif(not E.source(1201, 'fine').exists(), reason='recorded geometry not on this machine')
ADDR = [format(i, '05b') for i in range(32)]                     # lineage 0 = first 16
XM, GS = S.levels()


# ------------------------------------------------------------- design constants
def test_ladder_arms_and_jobs():
    assert E.EPSILONS == (0., 1e-6, 1e-4, 1e-3, 1e-2, 3e-2, .1, .3) and E.SIDES == (1, -1) and E.HISTORIES == (1201, 1202, 1203) and E.CLOCKS == ('fine', 'refined')
    a = E.arms(); assert len(a) == 15 == len(set(a)) and a[0] == (0., 1)
    j = E.jobs(); assert len(j) == 108 and sum(x['method'] == 'BDF' for x in j) == 90 and sum(x['method'] == 'Radau' for x in j) == 18
    assert {(x['eps'], x['side']) for x in j if x['method'] == 'Radau'} == {(0., 1), (.1, 1), (.1, -1)}
    assert len({E.key(x) for x in j}) == 108 and E.key(dict(history=1202, clock='fine', eps=1e-6, side=-1, method='BDF')) == 'h1202_fine_eps1e-06_minus_BDF'
    assert S.LADDER == E.EPSILONS[1:] and S.HIST == E.HISTORIES


def test_limits_lines_forecasts():
    assert E.LIMITS == dict(budget=1e-8, event=1e-10, birth=1e-7, volume=1e-7, impulse=1e-14, online=1e-3, solver_log=1e-5)
    assert (E.RTOL, E.ATOL, E.MAX_STEP) == (1e-12, 1e-14, .0046875) and E.PRIMARY == (.2, .8) and E.THRESHOLDS == ((.15, .85), (.2, .8), (.25, .75))
    assert E.FORECASTS == S.FORECAST and E.SUSTAIN == 1.
    assert E.LINES == dict(changed=4, sign_effect=1., n_low=13, n_high=19, n_shift=4, eps_star=1e-3, eps_cue=.1, eps_small=1e-2, eps_large=.3, eps_tiny=1e-6)


def test_inputs_and_sources():
    q = E.input_paths(); assert len(q) == len(set(q)) == 25
    assert E.source(1201, 'refined').name == 'h1201_control_refined' and E.source(1203, 'fine').parent.name == 'control'
    if E.source(1201, 'fine').exists():
        assert all(p.exists() for p in q)
        for h in (1202, 1203):
            assert json.loads((E.STUDIES/f'fresh-regulatory-h{h}'/'protocol.json').read_text())['config']['chemistry'] == E.chemistry()


def test_run_mode_refuses_without_protocol(tmp_path):
    if E.PROTOCOL.exists():
        pytest.skip('registered')
    with pytest.raises(SystemExit, match='not registered'):
        E.main(['--mode', 'run', '--output', str(tmp_path/'x')])


# ------------------------------------------------------------- the cue
def two_cell_state():
    return np.r_[3., 5., 1., 1.2, .2, .3, 0., 0., 0.]


@pytest.mark.parametrize('side', [1, -1])
def test_cue_side_and_size(side):
    s = two_cell_state(); after, rec = E.apply_cue(s, [7, 8], [7, 8], .1, side)
    d = .1*(3+5)/2; assert rec['delta'] == pytest.approx(d) and rec['side'] == side
    if side > 0:
        assert after[0] == pytest.approx(3+d) and after[1] == pytest.approx(5-d) and rec['receiving_child'] == 7
    else:
        assert after[0] == pytest.approx(3-d) and after[1] == pytest.approx(5+d) and rec['receiving_child'] == 8
    assert after[:2].sum() == pytest.approx(8.) and np.array_equal(after[2:], s[2:])


def test_cue_order_follows_children_not_ids():
    s = two_cell_state(); after, rec = E.apply_cue(s, [8, 7], [7, 8], .1, 1)   # ids listed in the other order
    assert rec['receiving_child'] == 7 and after[1] > s[1] and after[0] < s[0]


def test_cue_zero_and_invalid():
    s = two_cell_state(); after, rec = E.apply_cue(s, [7, 8], [7, 8], 0., 1); assert np.array_equal(after, s) and rec['conservation_error'] == 0.
    with pytest.raises(ValueError):
        E.apply_cue(s, [7, 8], [7, 8], .1, 0)
    with pytest.raises(ValueError):
        E.apply_cue(s, [7, 8], [7, 8], 1.2, 1)


@needs_geometry
def test_replay_two_epochs_applies_cue_once():
    r, s = E.replay(dict(history=1202, clock='fine', eps=.3, side=-1, method='BDF'), epochs=3)
    _, _, mech, _, _ = E.load(E.source(1202, 'fine'))
    assert r['cue']['epsilon'] == .3 and r['cue']['side'] == -1 and r['cue']['receiving_child'] == mech[0]['children'][1]
    assert r['errors']['impulse'] < 1e-14 and r['errors']['budget'] < 1e-8 and r['addresses'] is None and len(s) > 0
    r0, s0 = E.replay(dict(history=1202, clock='fine', eps=0., side=1, method='BDF'), epochs=3)
    assert r0['online'] < 1e-3 and r0['cue']['delta'] == 0. and r['online'] is None
    first = [x for x in s if len(x['ids']) == 2]; base = [x for x in s0 if len(x['ids']) == 2]
    assert first and np.array(first[0]['concentrations'])[0][list(first[0]['ids']).index(mech[0]['children'][1])] > np.array(base[0]['concentrations'])[0][list(base[0]['ids']).index(mech[0]['children'][1])]


@needs_geometry
def test_full_baseline_replay_reproduces_saved_profiles():
    """The eps = 0 replay of 1201 (fine, BDF) reproduces the saved GPU history's profiles at all three thresholds (about 2 minutes)."""
    r, s = E.replay(dict(history=1201, clock='fine', eps=0., side=1, method='BDF'))
    d = E.describe(r, s); h = json.loads((E.source(1201, 'fine')/'history.json').read_text())
    assert len(s) == 161 and r['online'] < 1e-3 and all(d[k] == h[-1]['profiles'][k] for k in h[-1]['profiles'])
    assert d['n_count'] == 16 and d['both'] and d['addresses'] == h[-1]['addresses']


# ------------------------------------------------------------- readouts
def conc_for(p):
    p = np.asarray(p); N = np.where(p == 1, .9*XM, np.where(p == -1, .1*XM, .5*XM)); G = np.where(p == 1, .5*GS, 2*GS); return np.stack([N, G, np.ones(len(p))])


def test_profiles_match_classify_and_scorer():
    rng = np.random.default_rng(1); m = RegulatoryNetwork(np.eye(32), **{k: E.chemistry()[k] for k in ('alpha', 'K', 'tau_g', 'tau_f')})
    for _ in range(50):
        c = np.stack([rng.uniform(0, 1.2*XM, 32), rng.uniform(0, 3*GS, 32), rng.uniform(.5, 2, 32)])
        for th in E.THRESHOLDS:
            assert np.array_equal(E.profiles(c, th), m.classify(c.ravel(), th)) and np.array_equal(E.profiles(c, th), S.classify(c, XM, GS, *th))
    assert XM == pytest.approx(9.1302532702) and GS == pytest.approx(m.uniform()[32])


def test_onset_rule():
    pat = np.r_[[1]*16, [-1]*16]; mixed = np.zeros(32, int)
    mk = lambda ts, ps: [dict(time=t, ids=list(range(32)), concentrations=conc_for(p).tolist()) for t, p in zip(ts, ps)]
    assert E.onset(mk([0, .5, 1., 1.5], [mixed, pat, pat, pat])) == .5
    assert E.onset(mk([0, .5, .9, 1.4, 2.4], [pat, pat, mixed, pat, pat])) == 1.4
    assert E.onset(mk([0, .5, .9], [pat, pat, pat])) is None


def test_lineage_bias_and_changed():
    p = np.r_[[1]*16, [-1]*16]; assert E.lineage_bias(p, ADDR) == 1. and E.lineage_bias(-p, ADDR) == -1.
    q = p.copy(); q[:4] = 0; assert E.lineage_bias(q, ADDR) == pytest.approx(.75) and E.changed(q, p) == 4 and E.changed(p, p) == 0


def test_describe_counts_and_thresholds():
    p = np.r_[[1]*10, [-1]*20, [0]*2]; s = [dict(time=23., ids=list(range(32)), concentrations=conc_for(p).tolist()), dict(time=24., ids=list(range(32)), concentrations=conc_for(p).tolist())]
    d = E.describe(dict(addresses=ADDR), s)
    assert d['n_count'] == 10 and d['g_count'] == 20 and d['both'] and d['onset'] == 23. and all(d[f'{a:g}/{b:g}'] == p.tolist() for a, b in E.THRESHOLDS)


# ------------------------------------------------------------- items on synthetic tables
def make_D(fn, clocks=E.CLOCKS):
    """fn(h, clock, eps, side) -> 32 profiles; builds D for every BDF arm."""
    D = {}
    for h in E.HISTORIES:
        for c in clocks:
            for e, s in E.arms():
                p = np.asarray(fn(h, c, e, s)); D[(h, c, e, s, 'BDF')] = {'0.2/0.8': p.tolist(), 'addresses': ADDR, 'n_count': int((p == 1).sum()), 'both': bool((p == 1).sum() >= 2 and (p == -1).sum() >= 2)}
    return D


GEOM = np.tile([1, -1], 16)                                     # geometry's own pattern: no lineage bias
CUE = np.r_[[1]*16, [-1]*16]                                    # lineage 0 N-high


def cue_takeover(threshold=.03):
    """Geometry pattern below threshold; at and above it the favoured lineage becomes N-high."""
    return lambda h, c, e, s: GEOM if e < threshold else (CUE if s > 0 else -CUE)


def scorer_items(D, clock):
    F = {(h, c, e, s): (np.asarray(v['0.2/0.8']), v['addresses']) for (h, c, e, s, m), v in D.items()}
    return S.per_clock(F, clock)[0]


def test_items_cue_takeover():
    D = make_D(cue_takeover()); T = E.tables(D, 'fine')
    assert T[1201]['delta']['1e-06+'] == 0 and T[1201]['delta']['0.03+'] == 16 and T[1201]['eps_star'] == .03 and T[1201]['sign_effect']['0.1'] == 2.
    it, unres, a, b = E.items(D); assert it == dict(E1=True, E2=True, E3=True, E4=True, E5=True, E6=True, E7=True, E8=False) and not any(unres.values())
    assert scorer_items(D, 'fine') == a == b


def test_items_geometry_wins():
    D = make_D(lambda h, c, e, s: GEOM); it = E.items(D)[0]
    assert it['E1'] and it['E2'] and not it['E3'] and not it['E4'] and it['E5'] and it['E6'] and it['E7'] and not it['E8']
    assert E.tables(D, 'fine')[1202]['eps_star'] is None and scorer_items(D, 'fine') == E.items(D)[2]


def scenario(kind):
    if kind == 'tiny_moves':
        return lambda h, c, e, s: GEOM if e == 0 or (e == 1e-6 and h != 1203) else np.r_[GEOM[:-1], -GEOM[-1]]
    if kind == 'early_star':
        return cue_takeover(1e-4)
    if kind == 'non_mono':
        return lambda h, c, e, s: CUE*s if e in (1e-3, .1, .3) else GEOM
    if kind == 'one_sign':
        return lambda h, c, e, s: (CUE*s if e >= .03 else GEOM) if h != 1201 else (CUE if e >= .03 and s > 0 else GEOM)
    if kind == 'composition':
        return lambda h, c, e, s: np.r_[[1]*26, [-1]*6] if e == .3 else (np.r_[[1]*12, [-1]*20] if e == 1e-2 and h == 1202 else GEOM)
    if kind == 'no_form':
        return lambda h, c, e, s: np.r_[[1]*31, [-1]*1] if (e, s, h) == (.1, -1, 1203) else GEOM
    if kind == 'bias_weak':
        half = np.r_[[1]*12, [-1]*4, [1]*4, [-1]*12]
        return lambda h, c, e, s: (half if s > 0 else -half) if e >= .03 else GEOM
    if kind == 'clock_split':
        return lambda h, c, e, s: (cue_takeover()(h, c, e, s) if c == 'fine' else GEOM)
    raise KeyError(kind)


def test_item_edges():
    f = lambda k: E.items(make_D(scenario(k)))[0]
    assert not f('tiny_moves')['E1'] and not f('early_star')['E5'] and f('early_star')['E3']
    assert not f('non_mono')['E6'] and f('non_mono')['E3']
    o = f('one_sign'); assert not o['E4'] and o['E3']                 # 1201 sign effect 1.0 at +, 0 at -: bias(+)=1, bias(-)=0
    c = f('composition'); assert c['E8'] and not c['E7']
    assert not f('no_form')['E2']
    w = f('bias_weak'); assert w['E4'] and w['E3']                    # bias +-0.5: sign effect exactly 1.0, the line is inclusive


def test_sign_effect_line_inclusive():
    half = np.r_[[1]*12, [-1]*4, [1]*4, [-1]*12]                       # bias = 12/16 - 4/16 = 0.5
    assert E.lineage_bias(half, ADDR) == .5
    D = make_D(lambda h, c, e, s: (half if s > 0 else -half) if e >= .03 else GEOM)
    assert E.tables(D, 'fine')[1201]['sign_effect']['0.1'] == 1. and E.items(D)[0]['E3']


def test_clock_disagreement_is_unresolved():
    it, unres, a, b = E.items(make_D(scenario('clock_split')))
    assert a['E3'] and not b['E3'] and not it['E3'] and unres['E3'] and not unres['E2']


def test_scorer_items_match_runner_on_scenarios():
    seen = set()
    for k in ('tiny_moves', 'early_star', 'non_mono', 'one_sign', 'composition', 'no_form', 'bias_weak', 'clock_split'):
        D = make_D(scenario(k)); it, _, a, b = E.items(D)
        assert scorer_items(D, 'fine') == a and scorer_items(D, 'refined') == b, k; seen.add(tuple(sorted(it.items())))
    assert len(seen) >= 6


def test_brier():
    o = {k: True for k in E.FORECASTS}; assert E.brier(o) == pytest.approx(np.mean([(1-v)**2 for v in E.FORECASTS.values()]))


# ------------------------------------------------------------- gates and end to end
def fake_output(tmp, fn, solver_shift=0., online=1e-6, budget=1e-14, bad_cue=None):
    results = []
    for j in E.jobs():
        p = np.asarray(fn(j['history'], j['clock'], j['eps'], j['side'])); folder = tmp/'jobs'/E.key(j); folder.mkdir(parents=True)
        c = conc_for(p)*(1+(solver_shift if j['method'] == 'Radau' else 0.))
        samples = [dict(time=t, ids=list(range(32)), concentrations=c.tolist(), index=i, kind='record') for i, t in enumerate((23., 24.))]
        (folder/'samples.json').write_text(json.dumps(samples))
        cue = dict(epsilon=j['eps'], side=j['side'], delta=0., conservation_error=0.)
        if bad_cue == E.key(j):
            cue['side'] = -j['side']
        results.append(dict(job=j, errors=dict(budget=budget, event=0., birth=1e-9, volume=1e-9, impulse=0.), online=online if j['eps'] == 0. else None,
                            cue=cue, addresses=ADDR, final_ids=list(range(32)), seconds=1.))
    (tmp/'results.json').write_text(json.dumps(results))
    return results


def test_gates_and_assess(tmp_path):
    res = fake_output(tmp_path, cue_takeover()); out = E.assess(tmp_path, res, [])
    assert out['qualified'], {k: v for k, v in out['gates'].items() if not v}
    assert out['items'] == dict(E1=True, E2=True, E3=True, E4=True, E5=True, E6=True, E7=True, E8=False)
    (tmp_path/'result.json').write_text(json.dumps(out, default=float)); sc = S.score(tmp_path); assert sc['agree'] and sc['brier'] == pytest.approx(out['brier'])


@pytest.mark.parametrize('kw,gate', [(dict(online=2e-3), 'online'), (dict(budget=2e-8), 'numerics'), (dict(solver_shift=2e-5), 'solver_log'),
                                     (dict(bad_cue='h1203_refined_eps0.3_minus_BDF'), 'cue_exact')])
def test_gates_fail(tmp_path, kw, gate):
    res = fake_output(tmp_path, cue_takeover(), **kw); out = E.assess(tmp_path, res, [])
    assert not out['gates'][gate] and not out['qualified']


def test_solver_profile_gate(tmp_path):
    def fn(h, c, e, s):
        return GEOM
    res = fake_output(tmp_path, fn)
    k = 'h1202_fine_eps0.1_plus_Radau'; f = tmp_path/'jobs'/k/'samples.json'; s = json.loads(f.read_text())
    p = GEOM.copy(); p[0] = 0; c = conc_for(p); s[-1]['concentrations'] = c.tolist(); f.write_text(json.dumps(s))
    out = E.assess(tmp_path, res, []); assert not out['gates']['solver_profiles']


def test_incomplete_and_failures(tmp_path):
    res = fake_output(tmp_path, cue_takeover()); out = E.assess(tmp_path, res[:-1], [dict(job={}, error='x')])
    assert not out['gates']['complete'] and not out['gates']['no_failed_job'] and not out['qualified'] and 'items' not in out


def test_scorer_needs_qualified_and_detects_disagreement(tmp_path):
    res = fake_output(tmp_path, scenario('one_sign')); out = E.assess(tmp_path, res, [])
    out['items']['E4'] = not out['items']['E4']; (tmp_path/'result.json').write_text(json.dumps(out, default=float)); assert not S.score(tmp_path)['agree']
    out['qualified'] = False; (tmp_path/'result.json').write_text(json.dumps(out, default=float)); assert S.score(tmp_path)['items'] is None


def test_scorer_reads_fine_and_refined(tmp_path):
    res = fake_output(tmp_path, scenario('clock_split')); out = E.assess(tmp_path, res, [])
    (tmp_path/'result.json').write_text(json.dumps(out, default=float)); sc = S.score(tmp_path)
    assert sc['agree'] and sc['fine']['E3'] and not sc['refined']['E3'] and not sc['items']['E3']
