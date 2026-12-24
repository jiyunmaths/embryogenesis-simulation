import numpy as np

from benchmarks.stage_response import zygote_tension_belt as belt


def test_exposure_matched_permutations_and_rotated_frame():
    rng = np.random.default_rng(1)
    axes = belt.frame([.3, -.7, .2])
    np.testing.assert_allclose(axes @ axes.T, np.eye(3), atol=1e-14)
    exposed = np.linspace(.7, 1., 64)
    native = rng.uniform(.76, 1.2, 64)
    maps, contrasts = belt.make_maps(native, exposed, rng.normal(size=(64,3)), np.zeros(3), axes)
    mean = np.average(native, weights=exposed)
    for arm, assignment in maps.items():
        assert abs(np.average(assignment, weights=exposed)/mean-1.) <= belt.TOL
        if arm != 'uniform':
            np.testing.assert_array_equal(assignment[:32], native[:32])
            np.testing.assert_array_equal(np.sort(assignment), np.sort(native))
    for arm, by_arm in contrasts.items():
        assert by_arm[arm] > max(0., by_arm['native'], by_arm['shuffled'])


def test_shape_decision_distinguishes_narrowing_extension_and_release(tmp_path, monkeypatch):
    monkeypatch.setattr(belt, 'ROOT', tmp_path)
    belt.write_json(tmp_path/'assignments.json', dict(axes=np.eye(3)))
    for arm in belt.ARMS:
        (tmp_path/arm).mkdir()
        rows = []
        for i in range(41):
            lengths = np.ones(3)
            if arm == 'belt_a' and 0 < i <= 20:
                lengths[0] = 1.01
            if arm == 'belt_b' and i > 0:
                lengths[[0,2]] = .99
            rows.append(dict(time=belt.START+i*belt.SAMPLE, tissue=dict(covariance=np.diag(lengths**2))))
        belt.write_json(tmp_path/arm/'trajectory.json', rows)
    belt.summarize()
    results = belt.read(tmp_path/'comparison.json')['belts']
    assert results['belt_a']['forced'] and not results['belt_a']['persists']
    assert not results['belt_b']['forced']
