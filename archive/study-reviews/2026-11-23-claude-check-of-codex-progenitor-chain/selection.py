"""Is the shuffle / class-protection advantage explained by tags leaving C in the matched sham? Per-preparation comparison. Post hoc."""
import numpy as np, sys, collections, json
sys.argv=['x']; src=open('archive/study-reviews/2026-11-23-claude-check-of-codex-progenitor-chain/erk_recount.py').read().split('# shuffle')[0]; exec(src)
rng=np.random.default_rng(20261123)
P=[]
for s in range(3):
  for h in range(24):
    d=f'{B}progenitor-erk-shuffle-v1/s{s}-h{h}/'; z=np.load(d+'inputs.npz'); lab=cls(z['original'][:-1].reshape(16,4)); C=np.flatnonzero(lab=='C')
    if not len(C): continue
    f=np.load(last(glob.glob(d+'t*.npz'))); r=dict(s=s,h=h,k=len(C),native=None,all=[],survivors=[],within=[]); i=-1
    for fm,n in (('native',1),('all',16),('survivors',16),('within',16)):
      for _ in range(n):
        i+=1; e={op:endcls(f[f'a{i}_{op}'],z[op]) for op in ('sham','G','N')}; v=(bool((e['sham'][C]=='C').all()),float((e['sham'][C]=='C').sum()),all(direction(e['sham'][C],e[t][C],t) for t in 'GN'))
        if fm=='native': r['native']=v[2]
        else: r[fm].append(v)
    P.append(r)
print('tags per prep: native success by k',{k:(sum(r['native'] for r in P if r['k']==k),sum(r['k']==k for r in P)) for k in range(1,8)})
for fm in ('all','survivors'):
    q=[(r['native'],np.mean([v[2] for v in r[fm] if v[0]]),np.mean([v[2] for v in r[fm]]),r['h']) for r in P if any(v[0] for v in r[fm])]
    print(fm,'preps with >=1 all-stay draw',len(q),'native %.3f  shuffled, stay draws only %.3f  shuffled, all draws %.3f'%tuple(np.mean([x[:3] for x in q],0)))
    hs=sorted({x[3] for x in q}); bs=[]
    for _ in range(4000):
        t=[x for h in rng.choice(hs,len(hs)) for x in q if x[3]==h]; bs.append(np.mean([x[0]-x[1] for x in t]))
    print('   native - stay-only, history bootstrap',np.percentile(bs,[2.5,97.5]).round(3))
    tot=np.mean([r['native']-np.mean([v[2] for v in r[fm]]) for r in P]); print('   total gap all 68 preps',round(tot,3))
