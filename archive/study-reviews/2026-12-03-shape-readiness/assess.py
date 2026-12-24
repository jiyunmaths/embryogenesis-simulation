"""Read saved trials and trajectories. The hydraulic reference uses midpoint integration
of the *exact* linear exchange propagator and does not import the fixture runner."""
import csv, json, sys
from pathlib import Path
import numpy as np
from common import put, sha
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

def read(p):
    return json.loads(p.read_text())

def score(rows, rmid):
    correct=lambda r: ((r['truth_r']>rmid)==(r['fit_r']>rmid))
    ok=lambda r: (r['score']>=5,correct(r),abs(r['fit_r']-r['truth_r'])<=.35,abs(r['fit_d']-r['truth_d'])<=.50)
    arr=np.array([ok(r) for r in rows])
    return dict(n=len(rows),detected=sum(arr[:,0]),size_class=sum(arr[:,1]),radius=sum(arr[:,2]),
                depth=sum(arr[:,3]),joint=sum(arr.all(axis=1)))

def audit_images(S):
    with (S/'image_trials.csv').open() as f:
        rows=[{k:v if k in ['kind','embryo'] else float(v) for k,v in r.items()} for r in csv.DictReader(f)]
    subset=lambda k:[r for r in rows if r['kind']==k]
    inj=subset('injected'); blank=subset('blank'); q=read(S/'image_qc.json')
    mid=np.mean(q['radii']); groups={}; gate=True
    embryos=sorted({r['embryo'] for r in inj})
    for blur in [.65,.95,1.30]:
        rr=[r for r in inj if r['blur']==blur]
        counts={}
        for e in ['all']+embryos:
            for o in ['all',0,45,90]:
                ss=[r for r in rr if (e=='all' or r['embryo']==e) and (o=='all' or r['orientation']==o)]
                counts[f'{e}/{o}']=score(ss,mid)
                if e!='all' and o!='all':
                    assert len(ss)==72
                    gate &= counts[f'{e}/{o}']['joint']/len(ss)>=.9
        groups[str(blur)]=counts
    assert len(blank)==36 and len(inj)==2592 and len(subset('noiseless'))==72
    blank_calls=sum(r['score']>=5 for r in blank)
    result=dict(by_blur_embryo_orientation=groups,blank_calls=blank_calls,blank_n=len(blank),
                noiseless=score(subset('noiseless'),mid),registered_joint_gate=gate and blank_calls/len(blank)<=.05)
    put(S/'image_score.json',result)
    return result,embryos

def audit_hydraulics(S):
    spec=read(S/'fixture_registration.json')['settings']; summary=read(S/'fixture.json')
    audit={}; dt=.0005; t=(np.arange(28000)+.5)*dt
    a=1.; length=2.; mu=.02; beta=.24
    for arm in spec['arms']:
        F=np.where((t>=1)&(t<7),1.,0.)
        if arm=='zero_head': F[:]=0.
        if arm=='minus': F=-F
        if arm=='reverse': F[t>=4]*=-1
        h=.45*(1-np.exp(-np.clip(t-1,0,6)/.6))
        h[t>=7]=np.maximum(0,(h[t>=7]+.15)*np.exp(-(t[t>=7]-7)/.6)-.15)
        if arm in ['closed','subthreshold']:h[:]=0.
        if arm=='fixed_release':h[:]=.45
        b=h/2
        g=np.pi*a**3*b**3/(4*mu*length*(a*a+b*b))
        oracle=[0.]
        for y,u in zip(-np.expm1(-dt*beta*g),F/beta):
            oracle.append(oracle[-1]+y*(u-oracle[-1]))
        oracle=np.asarray(oracle);f=np.load(S/f'fixture_{arm}.npz')
        t0,h0,x,water,neck=[f[k] for k in ('t','h','X','V','neck')]
        np.testing.assert_allclose(t0,np.arange(0,len(oracle),20)*dt)
        gross=np.sum(abs(np.diff(oracle)))
        maxerr=np.max(abs(x-oracle[::20]))/max(1e-14,gross)
        residual=np.max(abs(water.sum(axis=1)+neck-12))/12
        halves=np.max(abs(water+(neck/2)[:,None]+np.column_stack((x,-x))-6))/6
        # Every saved state. Wet support is contained in |x|<5.5, |z|<1.
        # The two wall displacements never exceed half the sum of the peak profiles.
        clearance=np.min(3-(h0+water.max(axis=1)/(2.25*np.pi/2))/2)
        r=summary['arms'][arm+'_16']; q0=f['q']
        assert np.all(np.isfinite(q0)) and np.isfinite(maxerr)
        assert maxerr<.02 and residual<1e-8 and halves<1e-8 and clearance>0
        np.testing.assert_allclose(np.sum(abs(np.diff(x))),r['absolute_transfer'],atol=1e-9)
        if arm in ['closed','subthreshold','zero_head']: assert np.max(abs(q0))<1e-10
        if arm=='reverse': assert np.max(x)>0 and x[-1]<0
        if arm=='fixed_release': assert x[-1]<x[np.argmin(abs(t0-7))]
        audit[arm]=dict(n_times=len(t0),net=float(x[-1]),gross_from_positions=sum(abs(np.diff(x))),
            ref_net=oracle[-1],ref_gross=gross,max_error_normalized_by_ref_gross=maxerr,
            max_water_residual=residual,max_chamber_residual=halves,minimum_wall_clearance_bound_um=clearance)
    assert all(summary['checks'].values())
    return audit

def figure(S,im,embs):
    fig,(a,b,c)=plt.subplots(1,3,figsize=(13,4.4),constrained_layout=True)
    mat=np.array([[im['by_blur_embryo_orientation']['0.95'][f'{e}/{o}']['joint'] for o in (0,45,90)] for e in embs])
    a.imshow(mat/72,cmap='Blues',vmin=0,vmax=1,aspect='auto')
    for i,j in np.ndindex(mat.shape):a.text(j,i,f'{mat[i,j]}/72',ha='center',va='center',color='white' if mat[i,j]>44 else 'black')
    a.set(xticks=range(3),xticklabels=['0°','45°','90°'],yticks=range(4),yticklabels=embs,
          xlabel='Lens normal to optical axis',title='A   Radius and depth both recovered')
    for arm,label,color,ls in [('pulse','Pressure pulse','#007567','-'),('closed','Blocked wall','#524568','--'),('fixed_release','Held open','#ba6704',':')]:
        r=np.load(S/f'fixture_{arm}.npz');b.plot(r['t'],r['h'],label=label,color=color,ls=ls)
    for arm,label,color,ls in [('pulse','Positive head','#007567','-'),('minus','Negative head','#3562a5','--'),('reverse','Head reverses at 4 s','#af4870','-.'),('zero_head','No pressure difference','#444444',':')]:
        r=np.load(S/f'fixture_{arm}.npz');c.plot(r['t'],r['X'],label=label,color=color,ls=ls)
    for ax in (b,c):
        ax.axvspan(1,7,color='0.8',alpha=.2);ax.set(xlabel='Synthetic time (s)',xlim=(0,14));ax.legend(fontsize=8,loc='best',frameon=False)
        ax.spines[['top','right']].set_visible(False)
    b.set(ylabel='Full neck aperture (μm)',title='B   Supported wall motion')
    c.set(ylabel='Net volume, left to right (μm³)',title='C   Finite-chamber exchange')
    fig.savefig(S/'readiness.png',dpi=160);plt.close(fig)

def main(S):
    pinned={}
    for name in ('imaging','fixture'):
        hashes=read(S/f'{name}_registration.json')['files']
        for path,digest in hashes.items(): assert sha(Path(path))==digest,path
        pinned[name]=len(hashes)
    im,embs=audit_images(S)
    audit=audit_hydraulics(S)
    put(S/'verification.json',dict(verified_pins=pinned,flow_audit=audit))
    figure(S,im,embs)
    for b,ss in im['by_blur_embryo_orientation'].items():
        print(b,ss['all/all'],[ss[f'{e}/all']['joint'] for e in embs], [ss[f'all/{o}']['joint'] for o in (0,45,90)])
    print('blank calls',im['blank_calls'],'noiseless',im['noiseless'])
    print('max normalized flow error',max(q['max_error_normalized_by_ref_gross'] for q in audit.values()))
if __name__=='__main__':main(Path(sys.argv[1]))
