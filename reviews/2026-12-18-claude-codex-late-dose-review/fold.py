# one-cell steady states of the frozen circuit at fixed effective signal S (no commitment):
# N = a/(1+(S G/K^2)^2), G = S/(1+N^2); GATA6-high branch = low N.
import numpy as np, json, sys
a,K=10.,.9
def branches(S):
    N=np.logspace(-4,np.log10(a),200001); G=S/(1+N**2); f=a/(1+(S*G/K**2)**2)-N
    idx=np.flatnonzero(np.sign(f[:-1])!=np.sign(f[1:])); return N[idx]
lo,hi=1.0,4.0
for _ in range(60):
    m=(lo+hi)/2; r=branches(m)
    if len(r)>=3: hi=m
    else: lo=m
print('fold where the GATA6-high (low-N) state appears/disappears: S =',round(hi,4))
for S in [1.9,2.0,2.1,2.3,2.5,3,5.17,5.3]: print(S, np.round(branches(S),3))
# predicted factor per history: S_fold / (1.15 * raw signal of GATA6-high cells, late window)
d=json.load(open(sys.argv[1]))
obs={'1501':.7815,'1502':None,'1503':None,'1504':.8348,'1505':.7087}
for h in ['1501','1502','1503','1504','1505']:
    res=[r for r in d[f'{h}-late_half'] if r[0]>=24]
    mn=min(r[2] for r in res); mean=np.mean([r[1] for r in res])
    print(h,'late-window raw min',round(mn,3),'mean',round(mean,3),'-> predicted factor (min cell)',round(hi/(1.15*mn),3),'(mean)',round(hi/(1.15*mean),3),'Codex',obs[h])
