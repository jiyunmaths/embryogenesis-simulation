"""Actual first-division impulse and short independent concentration checks."""
import importlib.util
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('tiny_preflight_worker',HERE/'run.py')
W=importlib.util.module_from_spec(spec);sys.modules[spec.name]=W;spec.loader.exec_module(W)
R,np=W.R,W.np
from scipy.integrate import solve_ivp
import torch
from embryo.regulatory_feedback_gpu import response_coefficients


def run():
    p=R.read(R.SOURCE/'protocol.json');c=p['config']['chemistry'];checks=[]
    for clock in ('fine','refined'):
        folder=R.SOURCE/f'h1201_control_{clock}'
        signature=R.read(folder/'initial-signature.json')
        assert all(signature['feedback_spec'][k]==0 for k in ('cg','ca','chi'))
        event=R.read(folder/'events.json')[0];mechanics=R.read(folder/'mechanical-events.json')[0]
        state=np.r_[np.array(event['paths']['2']['after'])[0].ravel(),0.,0.,0.]
        after,kick=W.redistribute_first_daughters(state,event['ids_after'],mechanics['children'],1e-6)
        assert kick['conservation_error']<1e-14
        np.testing.assert_array_equal(after[2:],state[2:])
        q,u=np.array(event['q_after']),np.array(event['u_after'])
        with np.load(folder/'native-geometry.npz') as z:
            t=z['times_1'][:4];v=z['volumes_1'][:4];g=z['graphs_1'][:4];ids=z['ids_1']
        geo=R.REF.Geometry(dict(times_0=t,volumes_0=v,graphs_0=g,ids_0=ids),0)
        independent=np.r_[state[:6]/R.REF.scales(v[0],c['eta']),0.,0.,0.]
        delta=1e-6*(state[0]+state[1])/2
        plus,minus=[ids.tolist().index(x) for x in mechanics['children']]
        independent[plus]+=delta/v[0,plus];independent[minus]-=delta/v[0,minus]
        expected=[independent.copy()]
        for i in range(len(t)-1):
            lo,hi=t[i:i+2];dv=(v[i+1]-v[i])/(hi-lo)
            def rhs(time,y):
                w=(time-lo)/(hi-lo);V=(1-w)*v[i]+w*v[i+1];graph=(1-w)*g[i]+w*g[i+1]
                N,G,F=y[:6].reshape(3,2);E=c['eta']*V
                P=q*N/c['tau_f'];B=c['theta']*E*F/c['tau_f'];U=u*F/c['tau_f']
                return np.r_[c['alpha']/(1+(F*G/c['K']**2)**2)-N-dv/V*N,
                    (F/(1+N*N)-G)/c['tau_g']-dv/V*G,
                    (P-B-U-c['length_squared']*(np.diag(graph.sum(1))-graph)@F/c['tau_f'])/E-dv/V*F,
                    P.sum(),B.sum(),U.sum()]
            sol=solve_ivp(rhs,(lo,hi),independent,method='DOP853',rtol=1e-13,atol=1e-15,max_step=(hi-lo)/4)
            assert sol.success;independent=sol.y[:,-1];expected.append(independent.copy())
        expected=np.array(expected)
        for method in ('Radau','BDF'):
            actual,_,_=R.integrate(geo,after,q,u,c,method,1e-13,1e-15,.0046875)
            conc=actual[:,:6]/R.REF.scales(v,c['eta'])
            error=float(abs(np.log(conc/expected[:,:6])).max())
            budget=float(abs(actual[:,-3:]-expected[:,-3:]).max())
            assert error<1e-10 and budget<1e-10
            checks.append(dict(clock=clock,method=method,first_division=event['time'],
                impulse_conservation=kick['conservation_error'],concentration_log_error=error,budget_difference=budget))
    low=torch.tensor([.01,1.,100.],dtype=torch.float64)
    high=torch.tensor([100.,3.,.01],dtype=torch.float64)
    a=response_coefficients(low,4.2,1.,.3,0.,0.);b=response_coefficients(high,4.2,1.,.3,0.,0.)
    assert torch.equal(a[0],b[0]) and torch.equal(a[1],b[1])
    report=dict(passed=True,checks=checks,material_coefficients_independent_of_N=True,
        created_utc=R.now(),source_hashes={str(R.SOURCE/f'h1201_control_{clock}'/name):R.sha(R.SOURCE/f'h1201_control_{clock}'/name)
            for clock in ('fine','refined') for name in ('events.json','mechanical-events.json','native-geometry.npz','initial-signature.json')})
    R.write(HERE/'preflight.json',report)
    print(report,flush=True)


if __name__=='__main__':run()
