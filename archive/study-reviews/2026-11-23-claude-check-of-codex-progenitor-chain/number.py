"""Number study: random tissues re-integrated with my own system; arm tables recounted from all saved endpoints. Post hoc."""
import sys; sys.path.insert(0,'archive/study-reviews/2026-11-23-claude-check-of-codex-progenitor-chain')
from coupled import *
from pathlib import Path
import collections, gzip
D=Path(B+'progenitor-number-v1')
def jobn(a):
    d,k=a; m=json.load(open(d/'done.json')); t=m['tissues'][k]; z=np.load(d/f"p{k}-t{t['blocks'][0]['end']}.npz")
    gains=np.load(f"{B}progenitor-matched-erk-v1/adapted-{m['spread']}-{m['history']}-BDF.npz")['gains']; n=0; ok=0; bad=[]
    for op in ('sham','G','N'):
        ids=[i for i in t['ids'] if i not in m['targets'].get(op,[])]; y=z[op][0]; nd=len(ids)
        if y.size!=4*nd+3: return 0,0,[('size',d.name,k,y.size,nd)]
        gg=np.array([np.load(f"{B}progenitor-matched-erk-v1/adapted-{m['spread']}-{(i//16)%24 if False else (i//16)%24}-BDF.npz")['gains'][i%16] for i in ids])
        r=solve_ivp(rhs,(0,z['times'][-1]),y[:-2],method='LSODA',rtol=1e-11,atol=1e-13,args=(gg,nd),max_step=10)
        a=[lab(v) for v in r.y[:-1,-1].reshape(-1,4)]; b=[lab(v) for v in z[op][-1,:-3].reshape(-1,4)]; n+=nd; ok+=sum(x==w for x,w in zip(a,b)); bad+=[(d.name,k,op,x,w) for x,w in zip(a,b) if x!=w]
    return n,ok,bad
if __name__=='__main__':
    allt=[(d,k) for d in sorted(D.glob('s*-h*')) for k in range(len(json.load(open(d/'done.json'))['tissues']))]; rng=np.random.default_rng(7)
    pick=[allt[i] for i in rng.choice(len(allt),200,replace=False)]
    with ProcessPoolExecutor(6) as ex: R=list(ex.map(jobn,pick))
    print('tissues',len(allt),'sampled 200: cell-arm labels',sum(r[1] for r in R),'/',sum(r[0] for r in R),[x for r in R for x in r[2]][:6])
    rows=[json.loads(x) for x in gzip.open('archive/study-reviews/2026-11-22-progenitor-number/focals.jsonl.gz','rt')]
    print({k:v for k,v in collections.Counter((r['arm'],'single' if r['original_DP']==1 else 'multi',r['both']) for r in rows).items()})
