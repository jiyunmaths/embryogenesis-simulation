import numpy as np
from scipy.integrate import solve_ivp

from benchmarks import blastocyst_pumped_shared_cells as psc
from benchmarks import blastocyst_shared_cells as sc


def test_unpumped_unit_fluidity_matches_shared_cells_solver():
    arm = psc.Arm('check', 'compliant', 1., False, False, 'mobile', 1, 0)
    track_new, _ = psc.solve_arm(arm, 'fine')
    track_old, _ = sc.solve(sc.CAPS['compliant'], 1, 'mobile', 0, 'fine')
    end = track_new['time'][-1]
    idx_old = np.searchsorted(track_old['time'], end)
    np.testing.assert_allclose(track_new['volume'][-1], track_old['volume'][idx_old], rtol=1e-9, atol=1e-12)
    np.testing.assert_allclose(track_new['radius'][-1], track_old['radius'][idx_old], rtol=1e-9, atol=1e-12)


def test_pumped_thermodynamic_work_and_independent_dop853():
    arm = psc.Arm('pumped_check', 'compliant', 1e4, True, True, 'mobile', 1, 0)
    track, stats = psc.solve_arm(arm, 'fine')
    assert stats['errors']['water_global'] < 1e-10
    assert stats['errors']['solute_global'] < 1e-10
    assert stats['errors']['energy'] < 1e-9

    # Independent explicit DOP853 integration over [0, 2.0] in (b, V, c) coordinates
    cap_r = sc.CAPS['compliant']
    _, _, p_eq, _, _ = sc.read_geometry(np.full(3, 0.55), np.full(3, sc.BASE_VOLUME), cap_r)
    c0 = 1. + float(p_eq[0])
    v0 = sc.BASE_VOLUME * (1. + np.array([0.01, 0., -0.01]))
    nodes, weights = np.polynomial.legendre.leggauss(48)
    nodes, weights = (nodes + 1) / 2, weights / 2

    def rhs_vc(t, state):
        b, v, c = state.reshape(3, 3)
        d, _, p, grad, _ = sc.read_geometry(b, v, cap_r)
        area_wet = 2. * np.pi * (b * b + d * d)
        qb = area_wet * 0.05 * (c - 1. - p)
        jp = area_wet * 0.0006
        g = psc.branch_conductance(b, d, v, arm, nodes, weights)
        q, s, _ = sc.hub_flux(g, p, c)
        dv = qb - q
        dc = (jp - s - c * dv) / v
        return np.r_[-6. * grad, dv, dc]

    t_check = min(2.0, stats['time_end'])
    ref = solve_ivp(rhs_vc, (0., t_check), np.r_[np.full(3, 0.55), v0, np.full(3, c0)],
                    method='DOP853', rtol=1e-10, atol=1e-12)
    idx = np.searchsorted(track['time'], t_check)
    np.testing.assert_allclose(track['volume'][idx], ref.y[3:6, -1], rtol=1e-7, atol=1e-10)
    np.testing.assert_allclose(track['solute'][idx] / track['volume'][idx], ref.y[6:9, -1], rtol=1e-7, atol=1e-10)


def test_compliant_vs_stiff_dominance_switch_at_L30000():
    _, comp = psc.solve_arm(psc.Arm('comp', 'compliant', 3e4, True, True, 'mobile', 1, 0), 'coarse')
    _, stiff = psc.solve_arm(psc.Arm('stiff', 'stiff', 3e4, True, True, 'mobile', 1, 0), 'coarse')
    assert comp['dominance_from'] is not None and comp['dominance_from'] <= 36.
    assert comp['largest_end_share'] > 0.80
    assert stiff['dominance_from'] is None
    assert abs(stiff['largest_end_share'] - 1. / 3.) < 1e-4

