import sys, time, hashlib, json, platform
from pathlib import Path
import numpy as np
import scipy
import numba
sys.path.insert(1,str(Path(__file__).resolve().parents[1]))
from walls import run, energy, R0
from hydraulics import conduct,stores,sections,exchange,ref_stokes,MU
from geometry import measure,old
BASE=Path(__file__).resolve().parent
LEVELS=[('coarse',8,.004,.1),('middle',16,.002,.05),('fine',32,.001,.025),('clock',32,.0005,.0125)]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def put(p,data):
    def serial(x):
        if isinstance(x,np.ndarray):return x.tolist()
        if isinstance(x,np.generic):return x.item()
        raise TypeError(type(x))
    p.write_text(json.dumps(data,indent=1,default=serial,allow_nan=False)+'\n')
def main(S):
    assert sha(S/'protocol.md')==sha(BASE/'protocol.md')
    if (S/'registration.json').exists():raise FileExistsError('require new run directory')
    pins=[BASE/f for f in ['protocol.md','run.py','walls.py']]+[BASE.parent/'geometry.py',BASE.parent/'hydraulics.py',old/'fixture.py',old/'common.py',BASE.parents[3]/'embryo/vertex_doublet.py']
    put(S/'registration.json',dict(files={str(p):sha(p) for p in pins},levels=LEVELS,
        modes=['mobile','pinned','mirror','subthreshold','blocked'],traces=['positive','negative','reverse','zero'],
        conditions='24 Pa normal, 3 Pa subthreshold, ±1 Pa axial head, 1–7 s pulse, 4 s reversal, 14 s endpoint',python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,numba=numba.__version__))
    tstart=time.monotonic()
    for level,n,step,sample in LEVELS:
        rows={};s=np.linspace(-1,1,2*n+1);r=np.full((n+1,2),R0);fixed=np.tile(.25*(1-s*s),(n+1,1))
        analytic=.25**3*R0*(32/35)/(12*MU*2)
        straight,b=conduct(fixed,r);fixed[n//2-1:n//2+2]=0
        blocked,_=conduct(fixed,r)
        for mode in ['mobile','pinned','mirror','subthreshold','blocked']:
            start=time.monotonic()
            H,R,wd,close=run(n,step,sample,mode);t=np.arange(len(H))*sample
            E=np.array([energy(h,rr) for h,rr in zip(H,R)])
            residue=max(abs(E-E[0]-wd[:,0]+wd[:,1]))/max(1.,max(abs(wd[:,0])),max(abs(wd[:,1])))
            obs=np.array([conduct(h,rr) for h,rr in zip(H,R)])
            G=obs[:,0];Str=np.array([stores(h,rr) for h,rr in zip(H,R)])
            A=np.array([sections(h,rr)[n//2] for h,rr in zip(H,R)])
            stats=dict(close=close,peak=H.max(),area=A.max(),left=(R[:,:,0]-R0).max(),right=(R[:,:,1]-R0).max(),
                 mech_res=residue,max_flux_res=obs[:,1].max(),min_storage=Str.min(),peakG=G.max(),arms={})
            if mode in ['mobile','mirror','pinned'] and level=='fine':
                k=round(7/sample);h=H[k,n//2];r=R[k,n//2];z=np.where(s<0,s*r[0],s*r[1])
                lub=np.sum(np.diff(z)*(h[:-1]**3+h[:-1]**2*h[1:]+h[:-1]*h[1:]**2+h[1:]**3)/4)/(12*MU)
                stats['section_reference']=dict(lubrication=lub,stokes_12=ref_stokes(z,h,12),stokes_24=ref_stokes(z,h,24))
            traces={'t':t,'G':G,'storage':Str,'area':A,'peak_h':H.max(axis=(1,2)),'Rcenter':R[:,n//2],'energy':E,'work_dissipation':wd}
            for arm in (['positive','negative','reverse','zero'] if mode=='mobile' else ['positive']):
                X,q,V,W,D=exchange(t,G,Str,arm);local=V+Str+np.column_stack([X,-X])-6
                stats['arms'][arm]=dict(net=X[-1],gross=np.sum(abs(np.diff(X))),max_instant=q.max(),min_instant=q.min(),
                    max_abs=max(abs(X)),water=np.max(abs(V.sum(axis=1)+Str.sum(axis=1)-12))/12,local=np.max(abs(local))/6,
                    min_inventory=V.min(),diss=D,energy_res=abs(W-D-.12*X[-1]**2),min_bound=3-(H.max()+V.max()/(2.25*4*1.05/3))/2,
                    dry_margin=1.5-max(1.05,R.max()))
                traces['X_'+arm]=X;traces['V_'+arm]=V
                if level in ['coarse','middle','fine'] and (mode in ['mobile','pinned'] or level=='fine'):
                    meshes=[]
                    for ts in [0,1,4,7,7.5,8,14]:
                        k=round(ts/sample);m=measure(H[k],R[k],V[k],X[k],min(n,16),level=='fine' and arm=='positive' and mode=='mobile' and ts==0)
                        meshes.append(dict(time=t[k],**m))
                    stats['arms'][arm]['meshes']=meshes
            ids=[round(v/sample) for v in [0,1,2,4,7,7.5,8,14]]
            np.savez_compressed(S/f'{level}_{mode}.npz',**traces,shape_times=t[ids],walls=H[ids],rims=R[ids])
            rows[mode]=stats
            print(level,mode,'finished in',round(time.monotonic()-start,1),'s',flush=True)
        put(S/f'{level}.json',dict(rows=rows,level=level,n=n,dt=step,hydraulic_dt=sample,straight=straight,analytic=analytic,
            straight_res=b,internal_block=blocked,elapsed_s=time.monotonic()-tstart))
if __name__=='__main__':main(Path(sys.argv[1]))
