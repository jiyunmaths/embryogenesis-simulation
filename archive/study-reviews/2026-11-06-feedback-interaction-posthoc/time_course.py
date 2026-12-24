"""J over time, neighbour classes excluding family, and constitutive coefficient values.

Exploratory and post hoc; not a registered analysis. Reads saved data only.
"""
from common import *
NS=4.2252
def Dn(r):
    c=np.array(r['centers']);v=np.array(r['volumes']);D=2*(3*v/(4*np.pi))**(1/3)
    d=np.linalg.norm(c[:,None]-c[None],axis=2);dn=d/(0.5*(D[:,None]+D[None]));np.fill_diagonal(dn,np.inf);return c,v,D,d,dn
print('--- A. J(t) time course, fine clock')
for h in (1202,1203):
    e=entry_row(h)
    H={a:{round(r['time'],6):r for r in hist(h,a)} for a in ARMS}
    ts=sorted(set.intersection(*[set(H[a]) for a in ARMS]))
    ts=[t for t in ts if t>=16.2-1e-9]
    out=[]
    for t in ts:
        v={};L={}
        for a in ARMS:
            f=fam(H[a][t],e);v[a]=moran(f['g']*f['mask'],f['N'])
        out.append((t,v['on_no_division'],v['on_division'],v['off_no_division'],v['off_division'],J(v)))
    print('h',h,'    t   ONnd   ONw   OFFnd  OFFw   J')
    for row in out[::4]+[out[-1]]:
        print('   %.2f %+.3f %+.3f %+.3f %+.3f %+.4f'%row)
    arr=np.array(out)
    print('   J sign positive fraction of records after t=20.7:',np.mean(arr[arr[:,0]>20.7,5]>0),' min/max after 20.7',arr[arr[:,0]>20.7,5].min(),arr[arr[:,0]>20.7,5].max())
print('\n--- B. homophily excluding own-family cells (6-NN), and copy check')
for h in (1202,1203):
    e=entry_row(h)
    Rr={a:hist(h,a)[-1] for a in ARMS}
    for a in ARMS:
        r=Rr[a];n=np.array(r['paths']['2']['concentrations'])[0,0];cl=n>NS;c,v,D,d,dn=Dn(r);N=len(n)
        ad=[x[:5] for x in r['addresses']];par=np.array(ad);sis=(par[:,None]==par[None])
        dd=dn.copy();dd[sis]=np.inf
        nn=np.argsort(dd,axis=1)[:,:6];hom=np.mean([cl[nn[i]]==cl[i] for i in range(N)])
        rng=np.random.default_rng(3)
        # permute family classes to respect family structure
        fams=sorted(set(ad));fc={f:cl[ad.index(f)] for f in fams}
        nul=[]
        for b in range(4000):
            p=rng.permutation(len(fams));m={f:fc[fams[p[i]]] for i,f in enumerate(fams)};c2=np.array([m[x] for x in ad]);nul.append(np.mean([c2[nn[i]]==c2[i] for i in range(N)]))
        nul=np.array(nul);print(h,a,'6NN like non-family %.3f null %.3f±%.3f p=%.3f'%(hom,nul.mean(),nul.std(),(nul>=hom).mean()))
    # are wave family classes equal to no-division classes?
    for fb in('on','off'):
        a=Rr[fb+'_division'];b=Rr[fb+'_no_division']
        na=np.array(a['paths']['2']['concentrations'])[0,0];nb=np.array(b['paths']['2']['concentrations'])[0,0]
        mism=sum((na[i]>NS)!=(nb[b['addresses'].index(x[:5])]>NS) for i,x in enumerate(a['addresses']))
        print(h,fb,'wave daughters differing in class from the no-division cell of the same address:',mism,'/64')
    en=np.array(e['paths']['2']['concentrations'])[0,0];nb=np.array(Rr['off_no_division']['paths']['2']['concentrations'])[0,0]
    x=np.array([np.log(en[e['addresses'].index(a)]) for a in Rr['off_no_division']['addresses']]);cl=nb>NS
    print(h,'entry: log N gap between classes min(N-high) %.4f max(G-high) %.4f; N-high range of N %.3f..%.3f'%(x[cl].min(),x[~cl].max(),np.exp(x[cl].min()),np.exp(x[cl].max())))
print('\n--- C. r values and constitutive ratios')
for h in (1202,1203):
    r=hist(h,'on_division')[-1];n=np.array(r['paths']['2']['concentrations'])[0,0];R=np.tanh(np.log(n/NS));cl=n>NS
    print(h,'r N-high mean %.3f, G-high mean %.3f; N N-high %.2f G-high %.3f; A_NN %.3f A_GG %.3f A_NG %.3f ; gamma_N %.3f gamma_G %.3f'%(R[cl].mean(),R[~cl].mean(),n[cl].mean(),n[~cl].mean(),4*(1+.35*R[cl].mean()**2),4*(1+.35*R[~cl].mean()**2),4*(1+.35*R[cl].mean()*R[~cl].mean()),1+.25*R[cl].mean(),1+.25*R[~cl].mean()))
