import numpy as np
from scipy.integrate import solve_ivp

from benchmarks.stage_response.zygote_sham_ligand_replay import donor_indices
from benchmarks.stage_response.zygote_single_cell_pulse import advance, perceived_ligand


def test_sham_source_follows_each_daughter_and_cue_sign():
    targets = [(2,'plus','00000',1,0), (3,'minus','00000',-1,1)]
    for addresses in (['00001','00000'], ['000001','00001','000000']):
        routes = donor_indices(addresses, targets)
        ligand = np.arange(1, len(addresses)*4+1).reshape(-1,4)
        expected = ligand.copy()
        for i, address in enumerate(addresses):
            if address.startswith('00000'):
                expected[i, 2:] = ligand[i, :2]
        np.testing.assert_array_equal(perceived_ligand(ligand,None,routes), expected)
        np.testing.assert_array_equal(ligand, np.arange(1,ligand.size+1).reshape(-1,4))


def test_replay_drives_only_marker_reception_against_adaptive_solver():
    c = dict(eta=.1, theta=.5, alpha=10., K=.9, tau_g=.1, tau_f=.1, length_squared=.45)
    v = np.array([.08,.07])
    g = np.array([[0.,.2],[.2,0.]])
    q = np.array([.007,.006])
    u = q/2
    state = np.array([[[.7,.02],[.02,.3]], [[.01,.23],[.23,.1]], [[.04,.006],[.015,.025]]])
    routes = np.array([[0],[1],[0]])  # Only cell zero in the second arm receives sham.

    def reference(t, flattened):
        y = flattened.reshape(3,2,2)
        n, gata = y[:2] / v[:,None]
        f = y[2] / (c['eta']*v[:,None])
        sensed = f.copy()
        sensed[0,1] = f[0,0]
        dn = v[:,None]*(c['alpha']/(1+(sensed*gata/c['K']**2)**2)-n)
        dg = v[:,None]*(sensed/(1+n*n)-gata)/c['tau_g']
        df = (q[:,None]*n-c['theta']*y[2]-u[:,None]*f+
              c['length_squared']*(g@f-g.sum(1)[:,None]*f))/c['tau_f']
        return np.stack((dn,dg,df)).ravel()

    expected = solve_ivp(reference, (0,.1), state.ravel(), method='Radau', rtol=1e-10, atol=1e-12)
    assert expected.success
    actual = state.copy()
    ledger = advance(actual,v,v,g,g,q,u,c,None,.1,.0001,replay_indices=routes)
    np.testing.assert_allclose(actual.ravel(), expected.y[:,-1], rtol=1e-5)
    np.testing.assert_allclose(ledger,(actual[2]-state[2]).sum(0),atol=1e-12)
