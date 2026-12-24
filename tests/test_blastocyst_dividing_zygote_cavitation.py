import numpy as np
import pytest

from benchmarks import blastocyst_dividing_zygote_cavitation as bdz


def test_tj_weak_link_continuity_requires_complete_outer_ring():
    areas = np.array([
        [0.0, 1.0, 1.0, 1.0],
        [1.0, 0.0, 1.0, 1.0],
        [1.0, 1.0, 0.0, 1.0],
        [1.0, 1.0, 1.0, 0.0],
    ])
    walls = np.array([1.0, 1.0, 1.0, 0.0])  # cell 3 is inner (ICM)

    # All 3 outer cells strongly polarized -> high TJ ring continuity
    s_high, rim_mask = bdz.compute_tj_continuity(areas, walls, np.array([0.9, 0.9, 0.9, 0.0]))
    assert s_high == pytest.approx(0.81, rel=1e-6)
    assert not rim_mask[3].any()

    # Single unpolarized outer blastomere breaks the weak-link epithelial seal
    s_gap, _ = bdz.compute_tj_continuity(areas, walls, np.array([0.9, 0.9, 0.02, 0.0]))
    assert s_gap < 0.05


def test_cleavage_pocket_remap_conserves_water_and_tracks_rank_swap():
    old_edges = [(0, 1), (0, 2), (1, 2)]
    old_V = np.array([0.020, 0.006, 0.001])
    old_tracks = {0: 10, 1: 20}

    # Cell 0 divides into (0, 3); contact (0, 1) splits 75:25 across (0, 1) and (3, 1)
    areas_new = np.array([
        [0.0, 0.75, 0.50, 1.00],
        [0.75, 0.0, 0.80, 0.25],
        [0.50, 0.80, 0.0, 0.50],
        [1.00, 0.25, 0.50, 0.0],
    ])
    walls_new = np.ones(4)
    new_graph = bdz.build_contact_hydraulic_graph(areas_new, walls_new)
    new_V, new_tracks, next_id, err = bdz.remap_pockets_across_cleavage(
        old_edges, old_V, old_tracks, 21, new_graph, areas_new, {0: (0, 3)},
    )
    assert err < 1e-15
    assert float(new_V.sum()) == pytest.approx(float(old_V.sum()), rel=1e-14)
    # Dominant daughter branch (0, 1) gets 0.75 * 0.020 = 0.015 (>= 30% of min) and uniquely keeps track 10
    e_01 = new_graph['edge_index'][(0, 1)]
    assert new_V[e_01] == pytest.approx(0.015, rel=1e-12)
    assert new_tracks[e_01] == 10

    # Exact 50:50 symmetric split refuses unique identity assignment (ambiguous fission)
    areas_sym = areas_new.copy()
    areas_sym[0, 1] = areas_sym[1, 0] = 0.50
    areas_sym[3, 1] = areas_sym[1, 3] = 0.50
    sym_graph = bdz.build_contact_hydraulic_graph(areas_sym, walls_new)
    _, sym_tracks, _, sym_err = bdz.remap_pockets_across_cleavage(
        old_edges, old_V, old_tracks, 30, sym_graph, areas_sym, {0: (0, 3)},
    )
    assert sym_err < 1e-15
    assert 10 not in sym_tracks.values()


def test_paired_sample_size_estimator_monotonicity():
    strong = bdz.paired_sample_size_80pct_power([0.15, 0.17, 0.16])
    noisy = bdz.paired_sample_size_80pct_power([0.08, 0.22, 0.04])
    assert strong['required_n_80pct_power'] < noisy['required_n_80pct_power']
    assert strong['required_n_80pct_power'] >= 3


def test_hydraulic_interval_assumed_vs_slit_null_and_unsealed_leak():
    # Complete 4-cell tetrahedron (6 contacts, all outer-exposed)
    areas = np.ones((4, 4)) - np.eye(4)
    walls = np.ones(4)
    graph = bdz.build_contact_hydraulic_graph(areas, walls)
    m = len(graph['edges'])
    gamma = np.full(m, bdz.GAMMA0_HYD)
    v0 = np.linspace(0.95, 1.05, m) * bdz.V_REF_HYD

    # Assumed conductance + sealed outer rim -> single dominant pocket
    v_sealed, loss_sealed = bdz.integrate_hydraulic_interval(
        v0, graph, gamma, bdz.J_PUMP_INTACT_U, bdz.F_TARGET_INTACT, g_leak_u=0.0, dt=8.0, conduit_scale=1.0,
    )
    assert loss_sealed == 0.0
    assert float(v_sealed.max() / v_sealed.sum()) > 0.85

    # Resolved wide-slit conductance + sealed outer rim -> water accumulates but stays fragmented
    v_slit, _ = bdz.integrate_hydraulic_interval(
        v0, graph, gamma, bdz.J_PUMP_INTACT_U, bdz.F_TARGET_INTACT, g_leak_u=0.0, dt=8.0,
        conduit_scale=bdz.SLIT_CONDUCTANCE_SCALE,
    )
    assert float(v_slit.sum()) > float(v0.sum())
    assert float(v_slit.max() / v_slit.sum()) < 0.30

    # Unsealed outer rim -> drains toward U_MIN floor
    v_leak, loss_leak = bdz.integrate_hydraulic_interval(
        v0, graph, gamma, bdz.J_PUMP_INTACT_U, bdz.F_TARGET_INTACT, g_leak_u=bdz.G_LEAK_OPEN_U, dt=8.0,
    )
    assert loss_leak > 0.0
    assert float(v_leak.sum()) < 0.05 * float(v_sealed.sum())
