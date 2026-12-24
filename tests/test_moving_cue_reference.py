"""Independent finite moving-cue physics, remaps and adaptive reference output."""
from copy import deepcopy

import numpy as np
import pytest
from scipy.integrate import solve_ivp
from scipy.optimize._numdiff import approx_derivative

from embryo.moving_cue_reference import Geometry, VARIANTS, equations, solve, scales


def chemistry():
    return dict(eta=.1, theta=.5, alpha=10., K=.9, tau_g=.1, tau_f=.1, length_squared=.4)


def config(**changes):
    c = dict(chemistry=chemistry(), reservoir_capacity=30., initial_reservoir_amount=240.,
        connected_start=0., withdrawal_time=.1, end_time=.2, exchange_rate=20.,
        delivery_start_time=.04, tolerances=dict(original=[1e-9,1e-11], tighter=[1e-11,1e-13]),
        max_step=.005, limits=dict(online=1e-5, budget=1e-8, event=1e-10))
    c.update(changes)
    return c


def quiet_record(moving=False):
    t = np.linspace(0., .2, 41); v0 = np.array([1., .6])
    slope = np.array([.1, -.1]) if moving else np.zeros(2)
    v = v0+t[:, None]*slope
    g = np.tile([[0., 3.], [3., 0.]], (len(t),1,1))*(1.+t[:,None,None])
    a = np.array([[9., .1], [.01, 3.], [2., 2.]])*np.array([v0, v0, .1*v0])
    return dict(geometry=dict(times_0=t,volumes_0=v,graphs_0=g,ids_0=np.array([10,20])),
        initial_amounts=a, secretion=.1*v0, uptake=.05*v0,
        initial_budgets=[20.,10.,5.], initial_transfer=.25, events=[])


def test_moving_rhs_jacobian_and_instantaneous_exchange_balance():
    r = quiet_record(True); c = config(); geo = Geometry(r['geometry'], 0)
    y = np.r_[r['initial_amounts'].ravel(),r['initial_budgets'],240.,.25]
    on, jac = equations(geo,r['secretion'],r['uptake'],c['chemistry'],30.,20.,True)
    off = equations(geo,r['secretion'],r['uptake'],c['chemistry'],30.,20.,False)[0]
    for t in (0., .053, .2):
        fd = approx_derivative(lambda z:on(t,z),y,method='3-point')
        np.testing.assert_allclose(jac(t,y),fd,rtol=2e-6,atol=2e-7)
        delta = on(t,y)-off(t,y)
        assert abs(delta[4:6].sum()+delta[-2])<1e-12
        assert abs(delta[4:6].sum()-delta[-1])<1e-12
        np.testing.assert_array_equal(delta[:4],0.)
        np.testing.assert_array_equal(delta[6:9],0.)


def test_finite_exchange_matches_analytic_solution_and_exact_withdrawal():
    r = quiet_record(); r['secretion']*=0; r['uptake']*=0
    c = config(); c['chemistry'].update(theta=0.,length_squared=0.)
    reference = None
    for variant in VARIANTS:
        out = solve(r,c,variant)
        assert out['passed']
        native = out['native_epochs'][0]; t = native['times']; y = native['amount_states']
        E = .1*r['geometry']['volumes_0'][0]; C = c['reservoir_capacity']; rate = c['exchange_rate']
        effective = np.minimum(t,c['withdrawal_time'])
        mean = (E.sum()*2+C*8)/(E.sum()+C)
        difference = 6*np.exp(-rate*(1+E.sum()/C)*effective)
        F = mean-C/(C+E.sum())*difference
        reservoir = mean+E.sum()/(C+E.sum())*difference
        tolerance = 2e-8 if variant.endswith('original') else 2e-10
        np.testing.assert_allclose(y[:,4:6]/E,F[:,None]*np.ones((1,2)),rtol=tolerance,atol=tolerance*.1)
        np.testing.assert_allclose(y[:,-2]/C,reservoir,rtol=tolerance*.01,atol=tolerance*.01)
        post = t>=c['withdrawal_time']
        np.testing.assert_allclose(y[post,-2],y[post,-2][0],rtol=1e-13)
        np.testing.assert_allclose(y[post,-1],y[post,-1][0],rtol=1e-13)
        at = [x for x in out['boundaries'] if x['time']==c['withdrawal_time']]
        assert len(at)==2 and at[0]['connected'] and not at[1]['connected']
        np.testing.assert_array_equal(at[0]['state'],at[1]['state'])
        assert out['metadata']['budget_error']<1e-12
        assert out['metadata']['minimum_amount']>0
        assert out['metadata']['retained_internal_states']==1
        if reference is not None:
            assert np.max(abs(np.log(y[:,:6]/reference[:,:6])))<1e-6
        reference = y


def independent_concentration_rhs(t,y,v0,dv,q,u,c,C,rate,withdraw):
    """Independent variable-volume concentration equations including dilution."""
    n = len(v0); v = v0+dv*t; E = c['eta']*v; dlog = dv/v
    N,G,F = y[:3*n].reshape(3,n); P,B,U,R,T = y[3*n:]
    z = F*G/c['K']**2
    graph = np.array([[0.,3.],[3.,0.]])*(1+t)
    transport = np.sum(graph*(F[None,:]-F[:,None]),axis=1)
    flux = rate*E*(R/C-F) if t<withdraw else np.zeros(n)
    production = q*N/c['tau_f']; bulk = c['theta']*E*F/c['tau_f']; uptake = u*F/c['tau_f']
    dN = c['alpha']/(1+z*z)-N-N*dlog
    dG = (F/(1+N*N)-G)/c['tau_g']-G*dlog
    dF = (production-bulk-uptake+c['length_squared']*transport/c['tau_f']+flux)/E-F*dlog
    return np.r_[dN,dG,dF,production.sum(),bulk.sum(),uptake.sum(),-flux.sum(),flux.sum()]


def test_amount_reference_matches_independent_concentration_with_moving_volumes():
    r = quiet_record(True); c = config(); got = solve(r,c,'Radau_tighter')
    t = got['native_epochs'][0]['times']; v0 = r['geometry']['volumes_0'][0]; dv = np.array([.1,-.1])
    state = np.r_[r['initial_amounts'].ravel()/scales(v0,.1),r['initial_budgets'],240.,.25]
    pieces = []
    for start,end in ((0.,.1),(.1,.2)):
        # Use an exact protocol segment rather than allow a step across withdrawal.
        withdrawal = np.inf if start==0. else -np.inf
        f = lambda s,y: independent_concentration_rhs(s,y,v0,dv,r['secretion'],r['uptake'],c['chemistry'],30.,20.,withdrawal)
        sol = solve_ivp(f,(start,end),state,method='Radau',rtol=2e-12,atol=2e-14,dense_output=True,max_step=.001)
        assert sol.success
        mask = (t>=start)&(t<=end) if start==0 else (t>start)&(t<=end)
        pieces.append(sol.sol(t[mask]).T)
        state = sol.y[:,-1]
    y = np.concatenate(pieces)
    amounts = got['native_epochs'][0]['amount_states']
    scales_t = scales(r['geometry']['volumes_0'],.1)
    np.testing.assert_allclose(amounts[:,:6]/scales_t,y[:,:6],rtol=2e-9,atol=2e-10)
    np.testing.assert_allclose(amounts[:,6:],y[:,6:],rtol=2e-10,atol=2e-10)


def divided_record():
    r = quiet_record(); d = r['geometry']; cut = 20; birth = d['times_0'][cut]
    T = np.array([[.4,0.],[0.,1.],[.6,0.]])
    v = d['volumes_0'][cut:]; new_v = v@T.T
    d['times_1'] = d['times_0'][cut:].copy(); d['volumes_1'] = new_v
    d['graphs_1'] = np.tile(np.ones((3,3))-np.eye(3),(len(new_v),1,1)); d['ids_1'] = np.array([11,20,12])
    for key in ('times_0','volumes_0','graphs_0'):
        d[key] = d[key][:cut+1]
    r['events'] = [dict(time=float(birth),ids_before=[10,20],ids_after=[11,20,12],transfer=T,
        q_before=r['secretion'].copy(),u_before=r['uptake'].copy(),
        q_after=T@r['secretion'],u_after=T@r['uptake'])]
    return r


def test_division_withdrawal_same_boundary_and_streamed_native_outputs(tmp_path):
    r = divided_record(); c = config()
    out = solve(r,c,'BDF_tighter',output_dir=tmp_path,progress=lambda p:None)
    assert out['passed'] and not out['native_epochs']
    assert len(out['files'])==2 and len(out['event_witnesses'])==1
    e = out['event_witnesses'][0]; before = np.array(e['before']); after = np.array(e['after'])
    T = r['events'][0]['transfer']
    np.testing.assert_array_equal(after[:9].reshape(3,3),before[:6].reshape(3,2)@T.T)
    np.testing.assert_array_equal(after[-5:],before[-5:])
    np.testing.assert_array_equal(e['q_after'],T@r['secretion'])
    assert e['error']<1e-15
    with np.load(out['files'][0]['path']) as z:
        assert z['ids'].tolist()==[10,20]
        np.testing.assert_array_equal(z['amount_states'][-1],before)
    with np.load(out['files'][1]['path']) as z:
        assert z['ids'].tolist()==[11,20,12]
        np.testing.assert_array_equal(z['amount_states'][0],after)
    with pytest.raises(FileExistsError):
        solve(r,c,'BDF_tighter',output_dir=tmp_path)
    bounds = out['metadata']['local_ligand_bounds']
    assert all(bounds[k]['checked']>0 and bounds[k]['minimum']>0 for k in bounds)
    assert out['metadata']['internal_states_checked']>0


def test_native_stock_disconnected_exact_observations_and_mismatch_rejected():
    r = quiet_record(True); c = config(case='native',initial_reservoir_amount=135.)
    original = solve(r,c,'Radau_tighter'); epoch = original['native_epochs'][0]
    np.testing.assert_allclose(epoch['amount_states'][:,-2],135.,rtol=1e-14)
    np.testing.assert_allclose(epoch['amount_states'][:,-1],.25,rtol=1e-14)
    r['observations'] = [dict(time=float(epoch['times'][k]),ids=epoch['ids'].tolist(),
        amounts=epoch['amount_states'][k,:6].reshape(3,2),budgets=epoch['amount_states'][k,-5:]) for k in (0,20,40)]
    repeat = solve(r,c,'Radau_tighter')
    assert repeat['passed'] and len(repeat['samples'])==3
    assert repeat['errors']['online']==repeat['errors']['online_budget']==0.
    r['observations'][1]['amounts'] = r['observations'][1]['amounts']*1.01
    wrong = solve(r,c,'Radau_tighter')
    assert not wrong['passed'] and wrong['errors']['online']>.009
    r['observations'][1]['time'] += .001
    with pytest.raises(ValueError,match='native geometry knot'):
        solve(r,c,'Radau_tighter')


def test_rejects_nonconservative_map_or_inconsistent_epoch():
    r = divided_record(); c = config(); r['events'][0]['transfer'][0,0]=.5
    with pytest.raises(ValueError,match='columns summing'):
        solve(r,c,'Radau_original')
    r = divided_record(); r['events'][0]['time'] += .001
    with pytest.raises(ValueError,match='epoch boundaries'):
        solve(r,c,'Radau_original')
    r = quiet_record(); r['geometry']['times_0'][1]=0.
    with pytest.raises(ValueError,match='increasing'):
        solve(r,c,'Radau_original')
