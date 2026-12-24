"""Contact graphs rebuilt from saved final fields with a sharp voxel partition.

Exploratory and post hoc; not a registered analysis. Reads saved data only.
"""
from common import *
import gc
NS=4.2252;dx=2*2.24/120
def analyze(h,a):
    br='division' if 'no_' not in a else 'no_division'
    p=roots(h)[a]/f'h{h}_{br}_fine'/'final.npz'
    with np.load(p,allow_pickle=False) as z:
        phi=z['phi'];keys=z.files
        meta={k:str(z[k]) for k in keys if k in('numerical_backend','speed_variant','time')}
    r=hist(h,a)[-1];n=np.array(r['paths']['2']['concentrations'])[0,0];cl=n>NS;N=phi.shape[0]
    assert N==len(r['ids'])
    peak=phi.reshape(N,-1).max(1)
    S=phi.sum(0);M=phi.max(0);L=phi.argmax(0)
    out=dict(meta=meta,peak=peak)
    # sharp graphs at thresholds
    graphs={}
    for th in (.2,.35):
        lab=np.where(M>=th,L,-1)
        G=np.zeros((N,N))
        for ax in range(3):
            A=np.moveaxis(lab,ax,0);u=A[:-1].ravel();v=A[1:].ravel();m=(u!=v)&(u>=0)&(v>=0)
            np.add.at(G,(u[m],v[m]),dx*dx)
        G=G+G.T;graphs[th]=G
    out['graphs']=graphs
    # crest per edge: max over voxels of min(phi_i,phi_j), using cropped boxes
    g=np.array(r['conductance']);iu=np.argwhere(np.triu(g>0,1))
    boxes=[]
    for i in range(N):
        idx=np.argwhere(phi[i]>1e-3);boxes.append((idx.min(0),idx.max(0)+1))
    crest=[]
    for i,j in iu:
        lo=np.maximum(boxes[i][0],boxes[j][0]);hi=np.minimum(boxes[i][1],boxes[j][1])
        if np.any(hi<=lo):crest.append(0.);continue
        sl=tuple(slice(x,y) for x,y in zip(lo,hi))
        crest.append(float(np.minimum(phi[i][sl],phi[j][sl]).max()))
    out['crest']=np.array(crest);out['edges']=iu;out['like']=cl[iu[:,0]]==cl[iu[:,1]]
    out['g']=g[iu[:,0],iu[:,1]]
    del phi,S,M,L;gc.collect()
    return out
for h in (1203,1202):
    e=entry_row(h);print('\n=====',h)
    res={a:analyze(h,a) for a in ARMS}
    for a in ARMS:
        o=res[a];c=o['crest'];l=o['like'];w=o['g']
        G=o['graphs'][.2];s=np.triu(G,1)
        print(f"{a:16s} {o['meta']} peak phi median {np.median(o['peak']):.3f} [{o['peak'].min():.3f},{o['peak'].max():.3f}] | sharp edges th.2 {(s>0).sum()} th.35 {(np.triu(o['graphs'][.35],1)>0).sum()} mean sharp degree {2*(s>0).sum()/len(G):.2f} | crest g-weighted like {np.average(c[l],weights=w[l]):.3f} unlike {np.average(c[~l],weights=w[~l]):.3f} | edges crest>=.3 {(c>=.3).sum()}/{len(c)} >=.4 {(c>=.4).sum()}")
    # Sharp-graph J
    for th in (.2,.35):
        vals={};unw={}
        for a in ARMS:
            r=hist(h,a)[-1];f=fam(r,e);T=f['T'];G=res[a]['graphs'][th];c=np.array(r['centers']);d=np.linalg.norm(c[:,None]-c[None],axis=2);np.fill_diagonal(d,1)
            W=T.T@(G/d)@T;np.fill_diagonal(W,0);vals[a]=moran(W*f['mask'],f['N'])
            W2=T.T@G@T;np.fill_diagonal(W2,0);unw[a]=moran((W2>0)*1.*f['mask'],f['N'])
        print(f'sharp area/d th={th}: '+' '.join(f'{vals[a]:+.4f}' for a in ARMS)+f' J={J(vals):+.4f} | family contact binary: '+' '.join(f'{unw[a]:+.4f}' for a in ARMS)+f' J={J(unw):+.4f}')
    # ON/OFF like/unlike sharp area ratio
    for pair,(A,B) in {'wave':('on_division','off_division'),'nodiv':('on_no_division','off_no_division')}.items():
        ra=hist(h,A)[-1];rb=hist(h,B)[-1];idx=[rb['addresses'].index(x) for x in ra['addresses']]
        na=np.array(ra['paths']['2']['concentrations'])[0,0];cl=na>NS;like=cl[:,None]==cl[None]
        Ga=res[A]['graphs'][.2];Gb=res[B]['graphs'][.2][np.ix_(idx,idx)]
        print(f'  {pair}: total sharp area like ON/OFF {Ga[like].sum()/Gb[like].sum():.3f}, unlike {Ga[~like].sum()/Gb[~like].sum():.3f}; like-share of sharp area ON {Ga[like].sum()/Ga.sum():.3f} OFF {Gb[like].sum()/Gb.sum():.3f}')
