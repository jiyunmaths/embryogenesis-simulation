"""ON/OFF edge response, alternative contact weights, jackknife, wave split and entry prediction.

Exploratory and post hoc; not a registered analysis. Reads saved data only.
"""
from common import *
NS=4.2252
def cellgeom(r):
    c=np.array(r['centers']);v=np.array(r['volumes']);D=2*(3*v/(4*np.pi))**(1/3)
    d=np.linalg.norm(c[:,None]-c[None],axis=2);dn=d/(0.5*(D[:,None]+D[None]));np.fill_diagonal(dn,np.inf)
    return c,v,D,d,dn
def assess(h,clock='fine'):
    e=entry_row(h,clock)
    print('\n=====',h,clock)
    # Align cells by address
    R={a:hist(h,a,clock)[-1] for a in ARMS}
    F={a:fam(R[a],e) for a in ARMS}
    # ---- A. edge-level response at wave endpoints
    for pair,(A,B) in {'wave':('on_division','off_division'),'nodiv':('on_no_division','off_no_division')}.items():
        ra,rb=R[A],R[B]
        idx=[rb['addresses'].index(x) for x in ra['addresses']]
        ga=np.array(ra['conductance']);gb=np.array(rb['conductance'])[np.ix_(idx,idx)]
        _,_,_,da,dna=cellgeom(ra); ca=np.array(ra['centers'])
        cb=np.array(rb['centers'])[idx]; db=np.linalg.norm(cb[:,None]-cb[None],axis=2)
        nb=np.array(rb['paths']['2']['concentrations'])[0,0][idx]; na=np.array(ra['paths']['2']['concentrations'])[0,0]
        ra_=np.tanh(np.log(na/NS)); rb_=np.tanh(np.log(nb/NS))
        iu=np.triu_indices(len(na),1)
        ea=ga[iu]>0;eb=gb[iu]>0
        both=ea&eb
        prod=(ra_[:,None]*ra_[None])[iu]
        lr=np.log(ga[iu][both]/gb[iu][both]);ld=np.log(da[iu][both]/db[iu][both])
        la=lr+ld   # log(area_on/area_off) since g=A/d
        like=prod[both]>0
        print(f'[{pair}] edges ON {ea.sum()} OFF {eb.sum()} shared {both.sum()} gained {(ea&~eb).sum()} lost {(eb&~ea).sum()}')
        print(f'   median g ratio like {np.exp(np.median(lr[like])):.3f} unlike {np.exp(np.median(lr[~like])):.3f}; total g like ON/OFF {ga[iu][prod>0].sum()/gb[iu][prod>0].sum():.3f} unlike {ga[iu][prod<=0].sum()/gb[iu][prod<=0].sum():.3f}')
        print(f'   area part: median like {np.exp(np.median(la[like])):.3f} unlike {np.exp(np.median(la[~like])):.3f}; distance part: like {np.exp(np.median(ld[like])):.4f} unlike {np.exp(np.median(ld[~like])):.4f}')
        print(f'   corr(log g ratio, r_i r_j) = {np.corrcoef(lr,prod[both])[0,1]:.3f}  R2={np.corrcoef(lr,prod[both])[0,1]**2:.3f}')
        disp=np.linalg.norm(ca-cb,axis=1); Dm=cellgeom(ra)[2].mean()
        print(f'   centre displacement ON-OFF: median {np.median(disp):.4f} max {disp.max():.4f}, relative to mean diameter {Dm:.3f}: {np.median(disp)/Dm:.3f}/{disp.max()/Dm:.3f}')
        print(f'   class disagreement {int(np.sum((na>NS)!=(nb>NS)))}; log N rms ON-OFF {np.sqrt(np.mean((np.log(na)-np.log(nb))**2)):.4f}')
    # ---- B. geometry-only J: weights from centres alone
    def famw(a,kind):
        r=R[a];f=F[a];T=f['T'];c,v,D,d,dn=cellgeom(r);g=np.array(r['conductance'])
        if kind=='cond': w=g
        elif kind=='unw_edges': w=(g>0)*1.
        elif kind=='near_cond': w=g*(dn<1.3)
        elif kind=='far_cond': w=g*(dn>=1.3)
        elif kind=='near_unw': w=((g>0)&(dn<1.3))*1.
        elif kind=='geo_bin13': w=(dn<1.3)*1.
        elif kind=='geo_bin15': w=(dn<1.5)*1.
        elif kind=='geo_inv2': w=1/dn**2; np.fill_diagonal(w,0)
        elif kind=='geo_gauss':
            w=np.exp(-(dn/1.2)**2); np.fill_diagonal(w,0)
        W=T.T@w@T; np.fill_diagonal(W,0); return W
    print('J by weighting (sister-excluded family Moran):')
    for kind in ['cond','near_cond','far_cond','unw_edges','near_unw','geo_bin13','geo_bin15','geo_inv2','geo_gauss']:
        v={a:moran(famw(a,kind)*F[a]['mask'],F[a]['N']) for a in ARMS}
        print(f'   {kind:10s} '+' '.join(f'{v[a]:+.4f}' for a in ARMS)+f'  J={J(v):+.4f}')
    # ---- C. leave-one-family-out for primary J
    v0={a:moran(F[a]['g']*F[a]['mask'],F[a]['N']) for a in ARMS}
    jk=[]
    for k in range(32):
        keep=np.arange(32)!=k
        v={a:moran((F[a]['g']*F[a]['mask'])[np.ix_(keep,keep)],F[a]['N'][keep]) for a in ARMS}
        jk.append(J(v))
    jk=np.array(jk);print(f'leave-one-family-out J min {jk.min():.4f} max {jk.max():.4f} jackknife SE {np.sqrt(31/32*((jk-jk.mean())**2).sum()):.4f}')
    # ---- D. decomposition of the WAVE effect (division): graph vs concentration
    def Ic(w,n): return moran(F[w]['g']*F[w]['mask'],F[n]['N'])
    for fb in ('on','off'):
        d,nd=fb+'_division',fb+'_no_division'
        wg=((Ic(d,d)-Ic(nd,d))+(Ic(d,nd)-Ic(nd,nd)))/2; cg=((Ic(d,d)-Ic(d,nd))+(Ic(nd,d)-Ic(nd,nd)))/2
        print(f'wave effect {fb}: total {Ic(d,d)-Ic(nd,nd):+.4f} graph {wg:+.4f} family-chem {cg:+.4f}')
    # families: homogeneous vs mixed
    for a in ('on_division','off_division'):
        n=F[a]['n'];T=F[a]['T'];cl=(n>NS)*1
        k=(T.T@cl).astype(int);print(a,'family N-high daughters 0/1/2:',[(k==i).sum() for i in range(3)])
    # ---- E. cell-level like/unlike contact share and positional homophily
    rng=np.random.default_rng(1)
    for a in ARMS:
        r=R[a];n=np.array(r['paths']['2']['concentrations'])[0,0];cl=n>NS
        g=np.array(r['conductance']);c,v,D,d,dn=cellgeom(r);N=len(n)
        par=np.array([x[:5] for x in r['addresses']]) if N==64 else None
        sis=(par[:,None]==par[None]) if N==64 else np.zeros((N,N),bool)
        # like-share of conductance, excluding own-family pairs
        G=g*(~sis);G=G.copy();np.fill_diagonal(G,0)
        like=(cl[:,None]==cl[None])
        s=(G*like).sum()/G.sum()
        # geometric homophily
        k=6;nn=np.argsort(dn,axis=1)[:,:k];hom=np.mean([cl[nn[i]]==cl[i] for i in range(N)])
        nul=[];nulh=[]
        for b in range(2000):
            p=rng.permutation(N);c2=cl[p];L=(c2[:,None]==c2[None]);nul.append((G*L).sum()/G.sum());nulh.append(np.mean([c2[nn[i]]==c2[i] for i in range(N)]))
        nul=np.array(nul);nulh=np.array(nulh)
        # class-centre separation
        sep=np.linalg.norm(c[cl].mean(0)-c[~cl].mean(0))/D.mean()
        # radial position of classes
        R0=np.linalg.norm(c-(c*v[:,None]).sum(0)/v.sum(),axis=1)
        print(f'{a:16s} like-share g {s:.3f} (null {nul.mean():.3f}±{nul.std():.3f}, p={(nul>=s).mean():.3f}) | 6-NN like incl. family {hom:.3f} (null {nulh.mean():.3f}±{nulh.std():.3f}, p={(nulh>=hom).mean():.3f}) | class centroid sep {sep:.3f} diam | radial N {R0[cl].mean():.3f} G {R0[~cl].mean():.3f}')
    # ---- F. entry determines allocation
    ee=e;en=np.array(ee['paths']['2']['concentrations'])[0,0]
    for a in ARMS:
        r=R[a];n=np.array(r['paths']['2']['concentrations'])[0,0];cl=n>NS
        x=np.array([np.log(en[ee['addresses'].index(ad[:5])]) for ad in r['addresses']])
        pos,neg=x[cl],x[~cl];auc=np.mean([[(p>q)+.5*(p==q) for q in neg] for p in pos])
        print(f'{a:16s} AUC(log N at t=16.2 -> class at t=24)={auc:.4f}  N-high {cl.sum()}/{len(cl)}')
    print('entry log N sd',np.std(np.log(en)),'range N',en.min(),en.max())
for h in (1202,1203): assess(h)
