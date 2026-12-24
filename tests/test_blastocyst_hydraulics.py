import numpy as np
from scipy.integrate import solve_ivp

from benchmarks import blastocyst_hydraulics as hydraulics


def test_channel_flux_changes_donor_when_pressure_reverses():
    case = hydraulics.Case('transport', ratio=1.01, channel=np.pi, diffusion=.1)
    y = hydraulics.initial(case)
    y[1] = y[0]*np.array([8.,2.])
    change, external, (q, j) = hydraulics.fluxes(y, case)
    assert q > 0
    np.testing.assert_allclose(j,8*q+.1*6)
    np.testing.assert_array_equal(external,0)
    np.testing.assert_allclose(change[:,0],[-q,-j])
    flipped, _, backward = hydraulics.fluxes(y[:,::-1],case)
    np.testing.assert_allclose(flipped,change[:,::-1])
    np.testing.assert_allclose(backward,[-q,-j])


def test_bath_and_pump_against_independent_event_solver():
    # Integrate directly in V1,V2,c1,c2 coordinates; the production path uses amounts.
    case = next(c for c in hydraulics.cases() if c.name=='strong_channel')
    v = hydraulics.initial(case)[0]
    def rhs(t,y):
        v1,v2,c1,c2 = y
        r = np.cbrt(3*y[:2]/(4*np.pi))
        a = 4*np.pi*r**2
        p = 2/r
        q = np.pi*(p[0]-p[1])
        j = q*(c1 if q>=0 else c2)+.1*(c1-c2)
        dv = a*.08*(y[2:]-1-p)+[-q,q]
        dc = (a*.025+[-j,j]-y[2:]*dv)/y[:2]
        return np.r_[dv,dc]
    def half(t,y):
        return y[0]-v[0]/2
    half.terminal = True
    half.direction = -1
    ref = solve_ivp(rhs,(0,6),[*v,3.,3.],method='DOP853',rtol=1e-11,atol=1e-13,events=half)
    track,out = hydraulics.simulate(case,1/128)
    np.testing.assert_allclose(out['half_time'],ref.t_events[0][0],rtol=1e-8)
    np.testing.assert_allclose(track['state'][-1,1]/track['state'][-1,0],ref.y[2:,-1],rtol=1e-8)
