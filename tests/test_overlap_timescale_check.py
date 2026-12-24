import math

import numpy as np
import pytest

from benchmarks.stage_response import high_both_progenitor as H
from benchmarks.stage_response import overlap_timescale_check as T


def test_quadrant_matches_a_loop_and_ties_are_low():
    cuts = (3., 4.)
    x = np.random.default_rng(0).uniform(1, 6, (300, 2))
    x[0] = cuts
    def one(n, g):
        if n > 3. and g > 4.: return T.DP
        if n > 3.: return T.EPI
        return T.PRE if g > 4. else T.DN
    assert T.quadrant(x, cuts).tolist() == [one(*v) for v in x]
    assert T.quadrant(x[:1], cuts)[0] == T.DN


def test_fast_auc_matches_brute_force_with_ties():
    rng = np.random.default_rng(1)
    for _ in range(20):
        a, b = rng.integers(0, 6, 17).astype(float), rng.integers(0, 6, 23).astype(float)
        assert T.fast_auc(a, b) == pytest.approx(H.auc(a, b), abs=1e-14)


def test_small_classes_are_unavailable_not_zero():
    x = np.random.default_rng(2).normal(size=(40, 2))
    s = T.statistics(x, np.r_[np.full(9, T.EPI), np.full(15, T.PRE), np.full(16, T.DP)])
    assert math.isnan(s['auc_N']) and math.isfinite(s['auc_G']) and math.isfinite(s['sd_dp_N'])


def test_affine_map_hits_medians_and_never_has_negative_background():
    med = dict(EPI=np.array([5.69, 3.14]), PRE=np.array([1.66, 5.33]))
    lev = dict(N=(1.8436, 0.1042), G=(1.9252, 0.0037))
    m = T.affine_map(lev, med)
    assert m['N'][1] == 0. and not m['N'][2] and m['G'][2] and m['G'][1] > 0
    x = T.to_signal(np.array([[0.0037, 1.8436], [1.9252, 0.1042]]), m)
    assert x[0, 0] == pytest.approx(5.69) and x[1, 1] == pytest.approx(5.33) and x[0, 1] == pytest.approx(3.14)


def synthetic_pool(seed=3):
    rng = np.random.default_rng(seed)
    c = lambda g, n: np.column_stack([np.full(50, g)*np.exp(.02*rng.normal(size=50)), np.full(50, n)*np.exp(.02*rng.normal(size=50))])
    return dict(N=c(.0037, 1.84), G=c(1.93, .104), D=c(1.26, 1.26))


SIG = T.affine_map(dict(N=(1.8436, 0.1042), G=(1.9252, 0.0037)), dict(EPI=np.array([5.69, 3.14]), PRE=np.array([1.66, 5.33])))
COUNTS = dict(N=25, G=44, D=118)
CUTS = (3.675, 4.235)


def test_zero_noise_gives_full_separation_and_noise_increases_overlap():
    grid = np.array([0., .4, .8])
    m, av = T.synthetic_means(synthetic_pool(), lambda q: T.to_signal(q, SIG), COUNTS, CUTS, 1, 0, grid, 10)
    assert m[0, 0, 0] == 1. and m[0, 0, 1] == 1. and np.all(av[0, 0] == 10)
    assert m[2, 0, 0] < m[1, 0, 0] < 1.


def test_attainability_recovers_a_planted_noise_pair_and_rejects_impossible_sds():
    grid = np.array([0., .2, .4, .6])
    m, _ = T.synthetic_means(synthetic_pool(), lambda q: T.to_signal(q, SIG), COUNTS, CUTS, 1, 0, grid, 20)
    t = m[2, 1]
    iv = {q: dict(lo=t[i]-1e-9, hi=t[i]+1e-9) for i, q in enumerate(T.CHOSEN+T.HELD_BACK)}
    r = T.attainability(m, iv, grid)
    assert r['attains'] and [.4, .2] in r['attaining_pairs']
    iv['sd_dp_G'] = dict(lo=5., hi=6.)
    r = T.attainability(m, iv, grid)
    assert not r['attains'] and r['matching_pairs']


def test_unavailable_pairs_cannot_attain():
    means = np.full((2, 2, 4), np.nan)
    iv = {q: dict(lo=-1e9, hi=1e9) for q in T.CHOSEN+T.HELD_BACK}
    assert not T.attainability(means, iv, np.array([0., 1.]))['attains']


def test_data_intervals_contain_point_and_leave_one_out():
    rng = np.random.default_rng(5)
    n = 360
    d = dict(x=np.column_stack([rng.normal(4, 1.2, n), rng.normal(4.3, 1., n)]), embryo=np.array([f'e{i % 6}' for i in range(n)]),
             litter=np.array([f'l{(i % 6)//2}' for i in range(n)]))
    iv, _ = T.data_intervals(d, (3.7, 4.2), boots=100)
    for v in iv.values():
        assert v['lo'] <= v['point'] <= v['hi'] and all(v['lo'] <= u <= v['hi'] for u in v['loo'])
        assert v['unavailable'] == 0.


def test_durations_agree_and_handle_never():
    rng = np.random.default_rng(6)
    cls = np.full((60, 3, 10), 2, np.int8)
    for u in range(60):
        k = min(10, u//4)
        cls[u, :, :k] = rng.integers(0, 2, (3, k))
    s = T.fraction_series(cls)
    d = T.duration(s)
    assert d == T.duration_loop(cls) and d > 0
    assert T.duration(np.ones(10)) is None and T.duration_loop(np.full((5, 2, 4), 4)) is None
    assert T.duration(T.fraction_series(np.full((5, 2, 4), 3))) == 0.
    assert T.duration(T.fraction_series(np.full((5, 2, 4), 3), (2, 4, 3))) is None


def test_unavailable_statistics_are_saved_as_null(tmp_path):
    v = T.finite(dict(a=math.nan, b=[1., math.inf, np.float64('nan')], c=(True, 2, 'x')))
    assert v == dict(a=None, b=[1., None, None], c=[True, 2, 'x'])
    T.write_json(tmp_path/'r.json', v)


def test_hours_conversion():
    assert T.to_hours(math.log(2.), 2.3) == pytest.approx(2.3)
    assert T.feasible(2.4, 8., 2.3) and not T.feasible(2.5, 8., 2.3) and not T.feasible(None, 8., 2.3)


def test_run_refuses_without_protocol(tmp_path, monkeypatch):
    monkeypatch.setattr(T, 'PROTOCOL', tmp_path/'missing.json')
    with pytest.raises(SystemExit, match='not registered'):
        T.main(['--mode', 'run', '--output', str(tmp_path/'o')])
    assert not (tmp_path/'o').exists()


def test_run_refuses_changed_inputs(tmp_path, monkeypatch):
    f = tmp_path/'p.json'; f.write_text('{"input_sha256": {}}')
    monkeypatch.setattr(T, 'PROTOCOL', f)
    with pytest.raises(SystemExit, match='inputs differ'):
        T.main(['--mode', 'run', '--output', str(tmp_path/'o')])
    assert not (tmp_path/'o').exists()


def test_exact_threshold_fractions_are_reached_despite_rounding():
    cls = np.zeros((2, 3, 10), np.int8)
    cls[0] = 2
    cls[0, :, :3] = 0                                # fraction 0.7, below 0.77
    cls[1, :, 0] = 2                                 # exactly 0.1
    assert T.duration(T.fraction_series(cls)) == T.duration_loop(cls) == 1.
