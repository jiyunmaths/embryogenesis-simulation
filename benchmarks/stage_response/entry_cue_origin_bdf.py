"""Independent BDF spot-check of two new interventions on the aligned fine case."""
import numpy as np
from scipy.integrate import solve_ivp

from embryo.reference_streaming import reference_equations
from . import entry_cue_part_b as B
from .entry_cue_origin import GENERATIONS, OUTPUT, source_case, volumes_with_shares, wave


def check(condition):
    folder=B.OUT/'aligned_fine'
    study=OUTPUT/'aligned_fine'
    first,lineage,events=source_case(folder)
    spatial=condition=='spatial'
    expected=B.read(study/('spatial.json' if spatial else 'origin.json'))['conditions'][condition]
    arm='pole_plus_0.05' if spatial else 'zero'
    reference=B.A.R.REF
    equations=reference_equations(B.A.R)
    chemistry=B.read(B.REG)['chemistry']
    state=np.r_[np.array(first['paths']['2']['amounts'])[0].ravel(),[0.,0.,0.]]
    q,u=np.array(first['q']),np.array(first['u'])
    shares=np.ones(1)
    outputs={}

    def compare(anchor,v,ids):
        n=len(ids)
        c=(state[:-3]/reference.scales(v,chemistry['eta'])).reshape(3,n)
        order=np.argsort([lineage[i] for i in ids])
        c=c[:,order]
        target=expected['anchors'][anchor]['arms'][arm]
        return dict(labels_match=np.array_equal(B.A.profiles(c),target['labels']),
                    max_log_error=float(abs(np.log(c/target['concentrations'])).max()))

    with np.load(folder/'native-geometry.npz') as src:
        for depth,i in enumerate(GENERATIONS):
            geo=reference.Geometry(src,i)
            if not spatial:
                geo.v=volumes_with_shares(geo.v,shares,geo.v[0],True)
            if depth==5:
                outputs['last_cleavage']=compare('last_cleavage',geo.v[0],geo.ids)
            rhs,jac=equations(geo,q,u,chemistry)
            scale=np.r_[reference.scales(geo.v.min(axis=0),chemistry['eta']),np.ones(3)]
            sol=solve_ivp(rhs,(geo.t[0],geo.t[-1]),state,jac=jac,method='BDF',rtol=1e-11,
                          atol=1e-13*scale,max_step=.0046875,t_eval=[geo.t[-1]])
            if not sol.success or np.min(sol.y[:-3,-1])<=0:
                raise RuntimeError('Independent BDF integration failed')
            state=sol.y[:,-1].copy()
            if depth==5:
                outputs['t24']=compare('t24',geo.v[-1],geo.ids)
                break
            nxt=GENERATIONS[depth+1]
            ids=src[f'ids_{nxt}']
            T=wave(events[i:nxt],np.array(geo.ids),ids,geo.t[-1],measured=spatial)
            amounts=state[:-3].reshape(3,-1)@T.T
            q,u=T@q,T@u
            shares=(T@geo.v[-1])/geo.v[-1].sum()
            if spatial and depth==0:
                # Apply the independently integrated spatial excess directly in amount units.
                delta=B.read(study/'projection.json')['arms'][arm]['delta']
                amounts[0]+=np.array([delta[int(lineage[x])] for x in ids])
            state=np.r_[amounts.ravel(),state[-3:]]
            del geo
    return outputs


if __name__=='__main__':
    for condition in ('between_births_only','spatial'):
        results=check(condition)
        print(condition,results,flush=True)
        if not all(r['labels_match'] and r['max_log_error']<1e-5 for r in results.values()):
            raise SystemExit('Independent comparison exceeds reference criteria')
