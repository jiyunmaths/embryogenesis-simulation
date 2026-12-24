import numpy as np
from scipy.integrate import solve_ivp

from benchmarks.stage_response.zygote_single_cell_pulse import advance


def test_reciprocal_single_target_replay_matches_separate_continuous_solutions():
    c = dict(eta=.1, theta=.5, alpha=10., K=.9, tau_g=.1, tau_f=.1, length_squared=.45)
    v0, v1 = np.array([.08, .07]), np.array([.079, .074])
    g0 = np.array([[0., .35], [.35, 0.]])
    g1 = .9*g0
    q, u = np.array([.007, .006]), np.array([.003, .0035])
    levels = np.array([[8., 0.], [0., .25]])
    y0 = np.array([[.7, .02], [.01, .23], [.022, .022]])
    y = np.repeat(y0[:, :, None], 2, axis=2)
    duration = .1
    ledger = advance(y, v0, v1, g0, g1, q, u, c, levels, duration, .00025)
    np.testing.assert_allclose(ledger, (y[2] - y0[2, :, None]).sum(0), atol=1e-12)
    for arm in range(2):
        def reference(t, x):
            w = t / duration
            v = (1-w)*v0 + w*v1
            g = (1-w)*g0 + w*g1
            n, gata, f = x.reshape(3, 2) / (np.array([1, 1, c['eta']])[:, None]*v)
            sensed = f.copy()
            sensed[arm] = levels[arm, arm]
            ligand = (q*n - u*f - c['theta']*c['eta']*v*f +
                      c['length_squared']*(g@f - g.sum(1)*f)) / c['tau_f']
            return np.r_[v*(c['alpha']/(1+(sensed*gata/c['K']**2)**2)-n),
                         v*(sensed/(1+n*n)-gata)/c['tau_g'], ligand]

        ref = solve_ivp(reference, (0, duration), y0.ravel(), method='Radau',
                        rtol=1e-10, atol=1e-12)
        assert ref.success
        np.testing.assert_allclose(y[:, :, arm], ref.y[:, -1].reshape(3, 2), rtol=1e-5)
