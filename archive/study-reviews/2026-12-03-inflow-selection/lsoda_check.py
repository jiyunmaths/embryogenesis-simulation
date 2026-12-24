"""Supplementary integrator check. Does not change registered qualification."""
import json,sys
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from prepare import mod,pn,rc

def main(root):
    tag='h1307_zero';z=dict(np.load(root/(tag+'.npz')));v0=z['initial'];w0=v0.sum()
    a=mod.pocket_strengths(mod.cell_strengths('I2',z['inner'],6,0),z['pairs'])
    out={}
    for s,scale in ((.03,1),(.003,1),(.003,13)):
        k=s*z['k']
        def components(v):
            p,dp,af,daf=pn.pv_laws(v,z['gamma'])
            q,dq,col=mod.pump(v,p,dp,af,daf,a,scale,True,w0)
            return p,dp,q,dq,col
        def rate(t,v):
            p,dp,q,dq,col=components(v)
            return q-k@(p-p[0])
        def jac(t,v):
            p,dp,q,dq,col=components(v)
            j=col[:,None]-k*dp
            j[np.diag_indices(len(v))]+=dq
            return j
        times=np.arange(451)/5
        sol=solve_ivp(rate,(0,90),v0,method='LSODA',rtol=1e-9,atol=1e-11,jac=jac,t_eval=times)
        if not sol.success or not np.isfinite(sol.y).all() or np.min(sol.y)<=0:raise RuntimeError(sol.message)
        name=f'A_{tag}_I2_s{s:g}_x{scale:g}_d00'
        w=sol.y.sum(axis=0);sh=sol.y/w;dom=rc.dominance_time(times,sh.T,w);hits=[]
        for end in (36,90):
            i=end*5;lead=int(sol.y[:,i].argmax())
            hits.append(dict(t=end,leader=lead,share=float(sh[lead,i]),water=float(w[i]/w0),
                             dominant=bool(dom is not None and round(dom*5)+2<=i)))
        out[name]=hits
    (root/'lsoda.json').write_text(json.dumps(out,indent=2)+'\n')
    print('Completed the three supplementary LSODA integrations.',flush=True)
if __name__=='__main__':main(Path(sys.argv[1]))
