"""Post hoc solver check of the first dominant equal-volume case and one lower-conductance case."""
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.integrate import solve_ivp
from replay import OUTPUT, pn, rc

def check(spec):
    tag,s=spec
    emb=pn.reconstruct_power_embryo(rc.checkpoint_paths()[tag])
    emb['L_pj']*=s
    pn.G_PORT*=s
    pn.HORIZON=360.
    pn.SAMPLE_TIMES=np.round(np.arange(1801)*.2,10)
    n=emb['n_contacts']
    v0=rc.area_seed_volumes(emb,0)
    assert np.ptp(v0)==0
    def homogeneous_rhs(t,v):
        return pn.J_PUMP*pn.pv_laws(v,np.array([2.]))[2]
    scalar=solve_ivp(homogeneous_rhs,(0.,360.),v0[:1],t_eval=pn.SAMPLE_TIMES,
        method='DOP853',rtol=1e-11,atol=1e-13)
    assert scalar.success
    gamma=np.full(n,2.)
    for volume in scalar.y[0]:
        pressure,_,pump,_=pn.pv_laws(np.full(n,volume),gamma)
        assert np.ptp(pressure)==0 and np.ptp(pump)==0
    checks={}
    for clock in ('coarse','lsoda'):
        tr,st=pn.solve_whole_embryo(emb,'backbone',False,0,False,False,clock)
        assert st['water_budget_error']<1e-7
        checks[clock]=dict(share36=tr['largest_share'][180],share360=tr['largest_share'][-1],
            dominance_from=st['dominance_from'],budget=st['water_budget_error'])
    return dict(tag=tag,scale=s,exact_uniform_share=1/n,exact_uniform_water_ratio=scalar.y[0,-1]/v0[0],
                initial_volume_spread=np.ptp(v0),clocks=checks)

if __name__=='__main__':
    path=OUTPUT/'uniform_diagnostic.json'
    if path.exists(): raise FileExistsError(path)
    with ProcessPoolExecutor(2) as pool:
        rc.write_json(path,list(pool.map(check,[('h1301',1.),('h1304',.1)])))
