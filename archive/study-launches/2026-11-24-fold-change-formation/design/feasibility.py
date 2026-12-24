"""Design stage. NG-2 (calibration movie) in full; for NG-4/5/7 only floors, entry eligibility and jitter: no change over time, no joint terminal table.
Level-free idea: x = F - floor (per embryo and channel). A cell's fold change x_end/x_entry needs no gain and no reference class."""
import numpy as np
from benchmarks.stage_response import calibrated_formation_check as C
S=C.MIN_FRAMES_PER_HOUR
for u in ('NG-2','NG-5','NG-7'):
    m=C.load_movie(u); fr=m['frames']; ok=np.isfinite(m['markers']).all(1); x=m['markers']
    f=np.flatnonzero(m['usable']&m['icm']); t=C.branches(m,f); j=C.jitter(m)
    last=(fr>=fr.max()-7)&ok; inn=m['icm']
    print(u,'entry',m['entry'],'last',fr.max(),'founders',len(f),'jitter N,G %.1f %.1f'%tuple(j))
    for nm,sel in (('all nuclei q5 over movie',ok),('q5 of entry +-4 frames',ok&(abs(fr-m['entry'])<=4)),('q5 at last 2 h',last)):
        print('   ',nm,np.quantile(x[sel],.05,axis=0).round(1))
    print('    non-ICM last 2 h median',np.median(x[last&~inn],axis=0).round(1),'q10',np.quantile(x[last&~inn],.1,axis=0).round(1))
    fl=np.quantile(x[ok],.05,axis=0); a=np.nanmean(t['X'][:3],axis=0)-fl
    print('    entry level above floor, founders: N sorted',np.sort(a[:,0]).round(0)[:30],'G',np.sort(a[:,1]).round(0)[:30])
    for k in (2,3,5):
        e=(a>=k*j/np.sqrt(3)).all(1); print('    eligible weight (both >= %d jitter-SE above floor)'%k,round(float(t['w'][e].sum()),2),end=';')
    print()
    if u=='NG-2':
        e=t['X'][14:17]; b=np.nanmean(e,axis=0)-fl; r=b/a
        for k in np.argsort(a[:,0]): print('     w %.2f entry N,G %s end %s fold N,G %s'%(t['w'][k],a[k].round(0),b[k].round(0),r[k].round(2)))
        # reference-existence rule on labels: low/high above floor at the last frame
        x2=x[m['terminal']]-fl; l=np.array(['E' if v.startswith('EPI') else v for v in m['labels']])
        print('     label class medians above floor: EPI',np.median(x2[l=='E'],axis=0).round(1),'PE',np.median(x2[l=='PE'],axis=0).round(1))
