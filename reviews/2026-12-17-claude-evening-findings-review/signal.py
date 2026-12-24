import json, gzip, os, sys
import numpy as np
W='output/coupled-lead-cavity-withdrawal-v1'; L='output/coupled-lead-cavity-ligand-only-v1'
out={}
for seed in (1501,1502):
    for dt in ('0.0625','0.03125'):
        d=f'{W}/{seed}-{dt}/'; cohort=json.load(open(d+'control.json'))['cohort']
        files={a:d+a+'-ligand.json.gz' for a in ('control','sham','deflation','retained')}
        p=f'{L}/{seed}-{dt}/ligand-only-ligand.json.gz'
        if os.path.exists(p) and os.path.exists(f'{L}/{seed}-{dt}/score.json'): files['ligand-only']=p
        print(f'\n{seed} dt {dt} cohort {len(cohort)}')
        for a,f in files.items():
            x=json.load(gzip.open(f)); keys=sorted(x, key=float)
            ts=[];sig=[];alls=[]
            for k in keys:
                e=x[k]; ad=e['addresses']; dl=np.array(e['delivered'])
                if dl.ndim==1: dl=dl[None]
                idx=[i for i,q in enumerate(ad) if any(q.startswith(r) for r in cohort)]
                ts.append(float(k)); sig.append(dl[:,idx].mean()); alls.append(dl.mean())
            ts=np.array(ts); sig=np.array(sig)
            w=lambda lo,hi: sig[(ts>=lo)&(ts<hi)].mean()
            print(f"  {a:12s} delivered signal to cohort: first interval {sig[0]:.3f}, t17-18 {w(17,18):.3f}, t18-19 {w(18,19):.3f}, t19-20 {w(19,20):.3f}, whole {sig.mean():.3f}, min {sig.min():.3f}; all cells whole {np.mean(alls):.3f}")
            out[f'{seed}-{dt}-{a}']=dict(first=float(sig[0]),w1=float(w(17,18)),w2=float(w(18,19)),w3=float(w(19,20)),mean=float(sig.mean()))
json.dump(out,open(sys.argv[1],'w'),indent=1)
