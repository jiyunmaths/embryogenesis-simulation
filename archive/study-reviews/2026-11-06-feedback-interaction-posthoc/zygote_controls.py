"""Compare control and feedback branches run from the zygote at their shared endpoint.

Exploratory and post hoc; not a registered analysis. Reads saved data only.
"""
from common import *
NS=4.2252
def locate(h,br):
    cands=[S/f'fresh-regulatory-h{h}'/br/f'h{h}_{br}_fine',S/'fresh-regulatory-pilot'/f'h{h}_{br}_fine',S/'fresh-regulatory-mechanics-continuation'/br/f'h{h}_{br}_fine',S/'fresh-regulatory-mechanics-controls-restart'/br/f'h{h}_{br}_fine']
    for c in cands:
        if (c/'history.json').exists():return c
    return None
def met(r):
    n=np.array(r['paths']['2']['concentrations'])[0,0];cl=n>NS;N=len(n)
    c=np.array(r['centers']);v=np.array(r['volumes']);D=2*(3*v/(4*np.pi))**(1/3)
    d=np.linalg.norm(c[:,None]-c[None],axis=2);dn=d/(.5*(D[:,None]+D[None]));np.fill_diagonal(dn,np.inf)
    nn=np.argsort(dn,axis=1)[:,:6];hom=np.mean([cl[nn[i]]==cl[i] for i in range(N)])
    rng=np.random.default_rng(5);nul=[]
    for b in range(3000):
        c2=rng.permutation(cl);nul.append(np.mean([c2[nn[i]]==c2[i] for i in range(N)]))
    nul=np.array(nul)
    g=np.array(r['conductance']);z=np.log(n)-np.log(n).mean();I=N*(z@g@z)/(g.sum()*(z@z))
    addr=r['addresses'];par=np.array([a[:-1] for a in addr]);sis=par[:,None]==par[None];np.fill_diagonal(sis,False)
    same=(cl[:,None]==cl[None])[sis].mean() if sis.any() else float('nan')
    return dict(n=N,high=int(cl.sum()),hom=hom,p=(nul>=hom).mean(),I=I,sis=same,ax=r['axis_ratio'],nns=np.sort(dn,axis=1)[:,0].mean())
for h in (1201,1202,1203):
    print('---',h)
    ref={}
    for br in ('control','material','polarity','combined'):
        p=locate(h,br)
        if p is None:print(br,'not found');continue
        H=json.load(open(p/'history.json'));print('  source',p)
        ts=[r['time'] for r in H]
        last=H[-1];m=met(last)
        print(f"{br:9s} t_end={last['time']:.2f} cells {m['n']} N-high {m['high']} | 6NN like {m['hom']:.3f} p={m['p']:.3f} | cell Moran {m['I']:+.3f} | sisters same {m['sis']:.2f} | axis {m['ax']:.3f} | NN spacing {m['nns']:.2f}")
        ref[br]=last
    if 'control' in ref and 'material' in ref:
        a=ref['control'];b=ref['material']
        if a['addresses'] and len(a['addresses'])==len(b['addresses']):
            ii=[b['addresses'].index(x) for x in a['addresses']]
            na=np.array(a['paths']['2']['concentrations'])[0,0];nb=np.array(b['paths']['2']['concentrations'])[0,0][ii]
            print('   control vs material class agreement %d/%d; rank corr log N %.3f; centre displacement median %.3f (D≈%.3f)'%(((na>NS)==(nb>NS)).sum(),len(na),np.corrcoef(np.argsort(np.argsort(na)),np.argsort(np.argsort(nb)))[0,1],np.median(np.linalg.norm(np.array(a['centers'])-np.array(b['centers'])[ii],axis=1)),np.mean(2*(3*np.array(a['volumes'])/(4*np.pi))**(1/3))))
