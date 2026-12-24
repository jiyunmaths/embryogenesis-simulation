"""Why the circuit orders every pair: ERK by endpoint class, and how much independent reporter noise would give 65.8%. Post hoc."""
import numpy as np
z=np.load('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/progenitor-circuit-erk-order-v1/snapshots.npz'); s=z['state']; b=z['bounds']
def bands(x,nl=.8,lo=.1):
    g,n=x[...,0]/b[0],x[...,1]/b[1]; return np.where((n>=.8)&(g<=.1),'N',np.where((g>=.8)&(n<=.1),'G',np.where((g>=.25)&(n>=.25),'C','O')))
for ai,age in enumerate((10,50,150)):
    i,f=s[0,ai,0,0],s[0,ai,1,0]; e=bands(f); e0=bands(i); E=i[...,3]
    print(age,'end',dict(zip(*np.unique(e,return_counts=True))),'ERK N max/med %.4f %.4f  C med %.4f  G min/med %s'%(E[e=='N'].max() if (e=='N').any() else np.nan,np.median(E[e=='N']) if (e=='N').any() else np.nan,np.median(E[e=='C']),(E[e=='G'].min().round(4),np.median(E[e=='G']).round(4)) if (e=='G').any() else None))
    P=[(E[u][e[u]=='G'][:,None]-E[u][e[u]=='N']).ravel() for u in range(24) if (e[u]=='G').any() and (e[u]=='N').any()]
    if P:
        print('  pairs',sum(map(len,P)),'ordered',np.mean([(p>0).mean() for p in P]),'already',sum(((e0[u]=='G')&(e[u]=='G')).sum()*((e0[u]=='N')&(e[u]=='N')).sum() for u in range(24)))
        L=[(np.log(E[u][e[u]=='G'])[:,None]-np.log(E[u][e[u]=='N'])).ravel() for u in range(24) if (e[u]=='G').any() and (e[u]=='N').any()]
        rng=np.random.default_rng(0)
        for sd in (.05,.08,.2,.5,1,2): print('   noise sd log',sd,round(np.mean([np.mean([((l+sd*2**.5*rng.normal(size=len(l)))>0).mean() for _ in range(50)]) for l in L]),3),end='')
        print('\n  median log ERK gap',np.median(np.concatenate(L)))
