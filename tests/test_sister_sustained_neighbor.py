from types import SimpleNamespace

import numpy as np

from benchmarks.stage_response.sister_sustained_neighbor import Scene, design, fit, measure, shuffled_slopes


def test_exposure_counts_time_at_the_boundary_and_ignores_later_frames():
    # One sister's third neighbor ties with a high nucleus at hour zero.
    tied = [1, 2, 3, 8, 9, 10, 3, 12]
    far = [1, 2, 3, 4, 5, 6, 7, 8]
    near = [9, 8, 7, 6, 5, 4, 3, 2]
    scenes = [
        Scene('e', h*4, list(range(8)), np.arange(8), np.arange(8), np.array([a, b]), 8)
        for h, (a, b) in enumerate([(tied, far), (far, near), (far, near), (far, far), (near, far)])
    ]
    trace = np.zeros((2, 9, 2))
    trace[0, 0, 1] = 100
    trace[0, 4, 1] = 10
    trace[0, 8, 1] = 13
    p = SimpleNamespace(embryo='e', mother='m', daughters=['a','b'], trace=trace, iqr=np.ones(2))
    rows = measure([(p, scenes)])
    assert rows[0]['exposure_h'] == [1., 2.]
    assert rows[0]['scenes'][0]['local_high_ids'] == [[6], []]
    _, y, _, _ = design(rows, (4,))
    assert y[0] == 3


def test_partial_slopes_recover_known_effect_and_keep_equal_duration_pairs():
    rng = np.random.default_rng(57)
    x = rng.integers(-4, 5, size=30) / 2
    x[:5] = 0
    cov = rng.normal(size=(30,2))
    y = .2*x + cov @ [-.6,.4]
    rows = [dict(embryo='A' if j<20 else 'B', delta_h=h, iqr=[1.,1.],
                 markers_h4=[baseline.tolist(), [0,0]], gata6_h8=[baseline[1]+change,0.])
            for j,(h,baseline,change) in enumerate(zip(x,cov,y))]
    answer = fit(rows)
    assert answer['unequal'] == np.count_nonzero(x)
    assert answer['pairs'] == 30
    np.testing.assert_allclose(answer['coefficient'], .2, atol=1e-12)
    baseline, change, _, weights = design(rows, (4,))
    np.testing.assert_allclose(shuffled_slopes(np.column_stack((x,-x)), baseline, change, weights),
                               [.2,-.2], atol=1e-12)
