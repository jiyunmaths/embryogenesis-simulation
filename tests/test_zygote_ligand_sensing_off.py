import numpy as np
from scipy.integrate import solve_ivp

from benchmarks.stage_response.zygote_single_cell_pulse import advance, perceived_ligand


def test_zero_reception_preserves_actual_ligand_and_ordinary_neighbors():
    cells = (np.array([0]),np.array([1]))
    ligand = np.array([[1.,2.],[3.,4.]])
    np.testing.assert_array_equal(perceived_ligand(ligand,None,None,cells), [[1.,0.],[3.,4.]])
    np.testing.assert_array_equal(ligand, [[1.,2.],[3.,4.]])
    v = np.array([.08,.07])
    graph = np.array([[0.,.2],[.2,0.]])
    q = np.array([.007,.006])
    u = q/2
    c = dict(eta=.1, theta=.5, alpha=10., K=.9, tau_g=.1, tau_f=.1, length_squared=.45)
    y = np.array([[[.6,.03],[.02,.25]], [[.01,.24],[.23,.12]], [[.04,.006],[.015,.025]]])
    initial = y.copy()

    def rhs(t, flat):
        amounts = flat.reshape(3,2,2)
        n, g = amounts[:2]/v[:,None]
        f = amounts[2]/(c['eta']*v[:,None])
        sensed = f.copy()
        sensed[0,1] = 0.
        dn = v[:,None]*(c['alpha']/(1+(sensed*g/c['K']**2)**2)-n)
        dg = v[:,None]*(sensed/(1+n*n)-g)/c['tau_g']
        df = (q[:,None]*n-u[:,None]*f-c['theta']*amounts[2] +
              c['length_squared']*(graph@f-graph.sum(1)[:,None]*f))/c['tau_f']
        return np.stack((dn,dg,df)).ravel()

    ref = solve_ivp(rhs,(0,.1),initial.ravel(),method='Radau',rtol=1e-10,atol=1e-12)
    assert ref.success
    ledger = advance(y,v,v,graph,graph,q,u,c,None,.1,.0001,blocked=cells)
    np.testing.assert_allclose(y.ravel(),ref.y[:,-1],rtol=1e-5)
    np.testing.assert_allclose(y[1,0,1],initial[1,0,1]*np.exp(-.1/c['tau_g']),rtol=1e-12)
    np.testing.assert_allclose(ledger,(y[2]-initial[2]).sum(0),atol=1e-12)
