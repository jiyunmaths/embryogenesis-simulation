"""Codex's 360 new histories (72-431), its saved noisy readings, integrator and 16-unit rule; only the gain estimate changes.
Bound 0.78-1.28 and the CV-0.1 prior were fixed in my 23 Nov 11:35 review from the old 36 histories, before these histories were scored.
Arms: marker (Codex, no ERK), marker_clip, marker_post (no ERK, prior), matched (Codex, ERK), matched_clip, one (all gains 1). Post hoc relative to Codex's outcomes."""
import sys, json
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np
sys.path.insert(0,'archive/study-reviews/2026-11-23-claude-check-of-codex-progenitor-chain'); sys.path.insert(0,'.')
import estimators as E
from benchmarks.stage_response import progenitor_erk_replication as R
NZ,use=R.noise,R.T<=100
def one(h):
    z=np.load(R.OUTPUT/'forecast'/f'h{h}.npz')
    if not z['keep'].size: return []
    ref=np.load(R.OUTPUT/'reference'/f'h{h}.npz'); keep=z['keep']; ix=np.flatnonzero(z['roster'][keep]=='C'); e=ref['radau'][-1,:-3].reshape(-1,4)[ix]
    P=(e[:,1]/1.856>=.8)&(e[:,0]/2.202<=.1); Fr=ref['radau'][:,-3]; F0=Fr[0]
    p,l=R.model.model.params(),R.model.model.ligand(); pp,ll=np.array([p[k] for k in NZ.P_NAMES]),np.array([l[k] for k in NZ.L_NAMES]); out={}
    for j in range(len(z['ligand'])):
        m,F=z['markers'][j],float(z['ligand'][j]); ga={'marker':z['marker_gain'][j],'matched':z['matched_gain'][j],'assigned':z['assigned_gain'][j]}
        ga.update(marker_clip=np.clip(ga['marker'],.78,1.28),matched_clip=np.clip(ga['matched'],.78,1.28),marker_post=E.posterior(m,F,.02),one=np.ones(len(m)))
        for a,g in ga.items():
            path=NZ.integrate(m,F,g,pp,ll); q=NZ.calls(path,g,ix)[0]; q=NZ.BANDS[q]=='N' if len(ix) else np.zeros(0,bool); c=out.setdefault(a,np.zeros(6))
            c+=[(P&q).sum(),(~P&q).sum(),(~P&~q).sum(),(P&~q).sum(),np.trapezoid(abs(path[use,-1]-Fr[use])/F0,R.T[use])/100/len(z['ligand']),1/len(z['ligand'])]
    return [(h,a,c.tolist()) for a,c in out.items()]
if __name__=='__main__':
    with ProcessPoolExecutor(8) as ex: rows=[r for q in ex.map(one,R.IDS,chunksize=4) for r in q]
    json.dump(rows,open(sys.argv[1]+'/bounded.json','w')); hs=sorted({r[0] for r in rows}); rng=np.random.default_rng(3); b=rng.integers(len(hs),size=(2000,len(hs)))
    for a in ('marker','marker_clip','marker_post','one','matched','matched_clip','assigned'):
        c=np.array([r[2] for r in rows if r[1]==a]); t=c.sum(0); B=c[b].sum(1); s=B[:,0]/(B[:,0]+B[:,3]); f=B[:,1]/(B[:,1]+B[:,2])
        print(f'{a:13s} TP {t[0]:.0f}/{t[0]+t[3]:.0f} sens {t[0]/(t[0]+t[3]):.4f} [{np.quantile(s,.025):.3f} {np.quantile(s,.975):.3f}]  FP {t[1]:.0f}/{t[1]+t[2]:.0f} fpr {t[1]/(t[1]+t[2]):.4f} [{np.quantile(f,.025):.3f} {np.quantile(f,.975):.3f}]  early {100*t[4]/len(hs):.2f}%  n {len(hs)}')
