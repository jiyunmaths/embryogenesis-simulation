"""Switchback brackets, both donors and receiver coupled (no interpolation). Post hoc."""
import numpy as np, json, glob, sys
sys.path.insert(0,'archive/study-reviews/2026-11-23-claude-check-of-codex-progenitor-chain')
from coupled import *
def two(t,y,g,n1,n2):   # donor1 (peers removed), donor2 (native), receiver reads donor flag
    pass
def job2(f):
    j=json.load(open(f)); q=np.load(f.replace('ligand-switchback','peer-ligand-replay').replace('.json','.npz')); s,h=j['spread'],j['history']
    gains=np.load(f'{B}progenitor-matched-erk-v1/adapted-{s}-{h}-BDF.npz')['gains']; orig=np.load(f'{B}progenitor-matched-erk-v1/adapted-{s}-{h}-BDF.npz')
    X=orig['original'][:-1].reshape(16,4); F0=orig['original'][-1]; foc=int(q['focal'])%16; ids=q['G_ids']%16
    keepN=orig['variable_G_indices']                           # native survivors of G loss
    # peers-removed tissue: do native survivors minus peers match G_ids?
    assert set(ids)<=set(keepN); n1,n2=len(ids),len(keepN); g=np.r_[gains[ids],gains[keepN],j['gain']]
    def f2(t,y,use):
        a=rhs(t,np.r_[y[:4*n1],y[-2]],g[:n1],n1); b=rhs(t,np.r_[y[4*n1:4*(n1+n2)],y[-1]],g[n1:n1+n2],n2)
        F=y[-2] if use==1 else y[-1]; G,N,R,E=y[4*(n1+n2):4*(n1+n2)+4]; c=cell_terms(p,G,N,R,E,F)
        dE=j['gain']*p['va']*R*F/(F+p['Kd'])*(1-E)/(p['Ka']+1-E)-p['vin']*E/(p['Ki']+E)
        return np.r_[a[:-1],b[:-1],c[0]-c[1],c[2]-c[3],c[4]-c[5],dE,a[-1],b[-1]]
    y0=np.r_[X[ids].ravel(),X[keepN].ravel(),X[foc],F0,F0]; out=[]
    for T in j['brackets'][0]:
        y=y0
        for (lo,hi),u in (((0,T),1),((T,2600),2)):
            if hi>lo: y=solve_ivp(f2,(lo,hi),y,method='LSODA',rtol=1e-10,atol=1e-12,args=(u,),max_step=10).y[:,-1]
        out.append(lab(y[4*(n1+n2):4*(n1+n2)+4]))
    return h,foc,j['brackets'][0],out,len(j['brackets'])
if __name__=='__main__':
    with ProcessPoolExecutor(6) as ex: R=list(ex.map(job2,[f for f in sorted(glob.glob(B+'progenitor-ligand-switchback-v1/s*cell*.json'))]))
    print('brackets reproduced',sum(r[3]==['C','G'] for r in R),'/',len(R),[r for r in R if r[3]!=['C','G']])
