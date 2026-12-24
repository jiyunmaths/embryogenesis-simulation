import json, gzip, sys, os
import numpy as np
W='output/coupled-lead-cavity-withdrawal-v1'; L='output/coupled-lead-cavity-ligand-only-v1'
out={}
def load(p): return json.load(open(p))
def readout(run, cohort, k=-1):
    row=run['rows'][k]; ad=row['addresses']; ng=np.array(row['ng']); lab=row['labels']
    g=[];n=[];labs={}
    for root in cohort:
        idx=[i for i,a in enumerate(ad) if a.startswith(root)]
        g.append(ng[idx,1].mean()); n.append(ng[idx,0].mean())
        for i in idx: labs[ad[i]]=lab[i]
    return float(np.mean(g)), float(np.mean(n)), labs, row
for seed in (1501,1502):
    for dt in ('0.0625','0.03125'):
        d=f'{W}/{seed}-{dt}/'; arms={a:load(d+a+'.json') for a in ('control','sham','sham-repeat','deflation','retained')}
        p=f'{L}/{seed}-{dt}/ligand-only.json'
        if os.path.exists(p):
            x=load(p)
            if x.get('reached')==20.0 or (x.get('rows') and x['rows'][-1]['t']>=20): arms['ligand-only']=x
            else: print('ligand-only incomplete',seed,dt,x.get('reached'),x.get('error'))
        cohort=arms['control']['cohort']
        # recheck the cohort at t=17 from the control's first row
        r0=arms['control']['rows'][0]; ad=r0['addresses']
        mine=[a for i,a in enumerate(ad) if r0['cls'][i]=='I' and r0['inner'][i]=='1' and r0['labels'][i]==0 and r0['cav_face'][i]>10]
        res={a:readout(arms[a],cohort) for a in arms}
        un=np.mean([res[a][0] for a in ('control','sham','sham-repeat')]); unn=np.mean([res[a][1] for a in ('control','sham','sham-repeat')])
        sp=max(res[a][0] for a in ('control','sham','sham-repeat'))-min(res[a][0] for a in ('control','sham','sham-repeat'))
        print(f"\n{seed} dt {dt}: cohort {len(cohort)} (my recount {len(mine)}, same {sorted(mine)==sorted(cohort)}), t0 {r0['t']}, cells {r0['n']}, ICM {r0['cls'].count('I')}, untreated mean G {un:.3f} N {unn:.3f}, untreated span {sp:.4f}")
        s=load(d+'score.json')
        for a in arms:
            g,n,labs,row=res[a]
            ch=[(k,res['control'][2][k],v) for k,v in labs.items() if k in res['control'][2] and res['control'][2][k]!=v]
            icm=[i for i,c in enumerate(row['cls']) if c=='I']
            lab=np.array(row['labels'])[icm]
            sc=s['readouts'][a][-1]['root_average']['mean_gata6'] if a in s['readouts'] else float('nan')
            print(f"  {a:12s} G {g:7.3f} (score {sc:7.3f}) dG {g-un:+.3f} ({100*(g-un)/un:+.1f}%) N {n:.3f} dN {n-unn:+.3f} | label changes vs control {ch} | all ICM {len(icm)} N/G/U {int((lab==1).sum())}/{int((lab==-1).sum())}/{int((lab==0).sum())} inside {row['inner'].count('1')} water {row['water_pl']:.1f}")
            out[f'{seed}-{dt}-{a}']=dict(gata6=g,nanog=n,d_gata6=g-un,changes=ch,icm=len(icm),nanog_high=int((lab==1).sum()),gata6_high=int((lab==-1).sum()),unresolved=int((lab==0).sum()),inside=row['inner'].count('1'),water=row['water_pl'])
json.dump(out,open(sys.argv[1],'w'),indent=1)
