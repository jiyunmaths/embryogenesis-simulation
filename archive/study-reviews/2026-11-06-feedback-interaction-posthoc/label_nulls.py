"""Cross-check the weight/chemistry split and compare each arm and J with label shuffling.

Exploratory and post hoc; not a registered analysis. Reads saved data only.
"""
from common import *
res={}
for h in (1202,1203):
  for clock in ('fine','refined'):
    e=entry_row(h,clock); print('\n==',h,clock,'entry t',e['time'],len(e['ids']))
    F={a:fam(hist(h,a,clock)[-1],e) for a in ARMS}
    I={a:moran(F[a]['g']*F[a]['mask'],F[a]['N']) for a in ARMS}
    print('I',{k:round(float(v),6) for k,v in I.items()},'J',round(float(J(I)),6))
    # counterfactual swaps across feedback within division status
    def Ic(w_arm,n_arm): return moran(F[w_arm]['g']*F[w_arm]['mask'],F[n_arm]['N'])
    # weights-only: all N from ON (or OFF) of the same division status
    jw_on=(Ic('on_division','on_division')-Ic('on_no_division','on_no_division'))-(Ic('off_division','on_division')-Ic('off_no_division','on_no_division'))
    jw_off=(Ic('on_division','off_division')-Ic('on_no_division','off_no_division'))-(Ic('off_division','off_division')-Ic('off_no_division','off_no_division'))
    jn_on=(Ic('on_division','on_division')-Ic('on_no_division','on_no_division'))-(Ic('on_division','off_division')-Ic('on_no_division','off_no_division'))
    jn_off=(Ic('off_division','on_division')-Ic('off_no_division','on_no_division'))-(Ic('off_division','off_division')-Ic('off_no_division','off_no_division'))
    print('J weights-only (N=ON,N=OFF)',round(jw_on,5),round(jw_off,5),'Shapley',round((jw_on+jw_off)/2,5))
    print('J chem-only (w=ON,w=OFF)',round(jn_on,5),round(jn_off,5),'Shapley',round((jn_on+jn_off)/2,5))
    # main effects
    print('wave effect ON',round(I['on_division']-I['on_no_division'],4),'OFF',round(I['off_division']-I['off_no_division'],4))
    print('feedback effect no-div',round(I['on_no_division']-I['off_no_division'],4),'wave',round(I['on_division']-I['off_division'],4))
    # permutation: shared relabel over the 32 families, weights fixed
    rng=np.random.default_rng(h)
    B=20000
    Z={a:np.log(F[a]['N'])-np.log(F[a]['N']).mean() for a in ARMS}
    G={a:F[a]['g']*F[a]['mask'] for a in ARMS}
    stats={a:[] for a in ARMS}; js=[]
    sI={a:[] for a in ARMS}
    for b in range(B):
        p=rng.permutation(32)
        v={}
        for a in ARMS:
            z=Z[a][p]; v[a]=32*(z@G[a]@z)/(G[a].sum()*(z@z)); sI[a].append(v[a])
        js.append(J(v))
    js=np.array(js)
    print('null J mean %.4f sd %.4f; one-sided p(J>=obs)=%.4f  z=%.2f'%(js.mean(),js.std(),(js>=J(I)).mean(),(J(I)-js.mean())/js.std()))
    for a in ARMS:
        x=np.array(sI[a]); print(' ',a,'I %.4f null mean %.4f sd %.4f p>=%.4f'%(I[a],x.mean(),x.std(),(x>=I[a]).mean()))
