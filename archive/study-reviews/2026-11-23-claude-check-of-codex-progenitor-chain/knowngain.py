"""Known-gain arms rerun on regenerated readings with Codex's integrator and my own 16-unit readout. Post hoc."""
import numpy as np
from concurrent.futures import ProcessPoolExecutor
from benchmarks.stage_response import progenitor_snapshot_noise as NZ
def callN(w,g):
    s=g*w/(2+w); tt=np.arange(0,2600.01,.02); b=np.interp(tt,NZ.T,s)<.027952; e=np.flatnonzero(np.diff(np.r_[0,b.astype(int),0])); return max((e[1::2]-e[::2]),default=0)*.02>=16
def one(h):
    f,rf,ts=NZ.source_files(h); z,ref,t=np.load(f),np.load(rf),np.load(ts); M,F0,keep,ros,gt=z['markers'],float(z['f0']),z['N_keep'],z['roster'],t['gain']
    ix=np.flatnonzero(ros[keep]=='C'); tg=keep[ix]; e=ref['radau'][-1,:-3].reshape(-1,4)[ix]; P=((e[:,1]/1.856>=.8)&(e[:,0]/2.202<=.1))
    p,l=NZ.parent.parent.model.params(),NZ.parent.parent.model.ligand(); pp,ll=np.array([p[k] for k in NZ.P_NAMES]),np.array([l[k] for k in NZ.L_NAMES]); u=NZ.T<=100; Fr=ref['radau'][:,-3]; out={}
    for cv in (.02,.05,.1):
        for j in range(16):
            m,F=NZ.observe(M,F0,cv,'joint',h,j); inf,_=NZ.parent.infer_gains(m,F,p); wi=NZ.integrate(m[keep],F,inf[keep],pp,ll)[:,-1]; we=NZ.integrate(m[keep],F,gt[keep],pp,ll)[:,-1]
            for a,w,g in (('neither',wi,inf),('readout',wi,gt),('dynamics',we,inf),('both',we,gt)):
                q=np.array([callN(w,g[i]) for i in tg],bool); c=out.setdefault((cv,a),np.zeros(5)); c+=[(P&q).sum(),(~P&q).sum(),(~P&~q).sum(),(P&~q).sum(),np.trapezoid(abs(w[u]-Fr[u])/F0,NZ.T[u])/100/16/36]
    return out
if __name__=='__main__':
    with ProcessPoolExecutor(8) as ex: R=list(ex.map(one,NZ.IDS))
    for k in R[0]: print(k,sum(r[k] for r in R).round(5).tolist())
