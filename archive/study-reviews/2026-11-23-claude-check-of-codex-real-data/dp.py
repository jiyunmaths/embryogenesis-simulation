"""Recount double-positive formation (movies and circuit) with my own code; then noise and label-free controls. Post hoc."""
import sys; sys.path.insert(0,'archive/study-reviews/2026-11-23-claude-check-of-codex-real-data')
import io, contextlib, numpy as np
with contextlib.redirect_stdout(io.StringIO()): import movies as M
z=np.load('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/double-positive-formation-v1/hourly.npz')['markers'][0,0,0]  # fine, age 10, 2.3 h: time,prep,cell,(G?,N?)
def st(N,G,tn,tg): # tn=(q25,med)
    return 'D' if N>=tn[1] and G>=tg[1] else 'N' if N>=tn[1] and G<=tg[0] else 'G' if G>=tg[1] and N<=tn[0] else 'O'
def settle(p): 
    e=''.join(p); return 'N' if e.endswith('NNN') else 'G' if e.endswith('GGG') else 'U'
def qt(x): return np.quantile(x,[.25,.5])
tot=[]
for u,s in M.STR.items():
    m=M.load(u); ent,F=M.founders(m,s); tn,tg=qt(m['N'][F]),qt(m['G'][F]); D=[i for i in F if st(m['N'][i],m['G'][i],tn,tg)=='D']; res=[]
    for i in D:
        p=[]
        for j in M.seg(m,i):
            h=m['f'][j]-ent
            if h%4==0 and h<=48:
                if m['q'][j] or not (np.isfinite(m['N'][j]) and np.isfinite(m['G'][j])): break
                p.append(st(m['N'][j],m['G'][j],tn,tg))
        res.append((settle(p),len(p)))
    tot+=res; r=[x[0] for x in res]
    # noise: second difference of consecutive scheduled readings within tracks, per channel, relative to entry IQR
    dn={'N':[],'G':[]}
    for i in F:
        sg=[j for j in M.seg(m,i) if (m['f'][j]-ent)%s==0]
        for c in 'NG':
            x=m[c][sg]; dn[c]+=list((x[2:]-2*x[1:-1]+x[:-2])/np.sqrt(6))
    iq={c:np.diff(np.quantile(m[c][F],[.25,.75]))[0] for c in 'NG'}
    print(u,'DP entry',len(D),'N',r.count('N'),'G',r.count('G'),'mean readings',np.mean([x[1] for x in res]).round(1),'| entry IQR N %.1f G %.1f, G median %.1f'%(iq['N'],iq['G'],tg[1]),'| jitter SD/IQR N %.2f G %.2f'%tuple(1.4826*np.nanmedian(abs(np.array(dn[c])))/iq[c] for c in 'NG'), '| med-q25 gap/jitter G %.1f'%((tg[1]-tg[0])/(1.4826*np.nanmedian(abs(np.array(dn['G']))))))
print('movies total',len(tot),[x[0] for x in tot].count('N'),[x[0] for x in tot].count('G'))
def circ(noise,seed=0,rep=1,short=None):
    rng=np.random.default_rng(seed); o=[]
    for _ in range(rep):
        for k in range(24):
            N,G=z[:13,k,:,0],z[:13,k,:,1]
            if noise:
                iqg,iqn=np.subtract(*np.quantile(G[0],[.75,.25])),np.subtract(*np.quantile(N[0],[.75,.25])); G=G+noise[1]*iqg*rng.normal(size=G.shape); N=N+noise[0]*iqn*rng.normal(size=N.shape)
            tn,tg=qt(N[0]),qt(G[0])
            for c in range(16):
                if st(N[0,c],G[0,c],tn,tg)=='D': o.append(settle([st(N[t,c],G[t,c],tn,tg) for t in range(13)]))
    return len(o)/rep,o.count('N')/rep,o.count('G')/rep,round(o.count('N')/len(o),3),round(o.count('G')/len(o),3)
print('circuit',circ(None)); z0=z
for nz in ((.1,.1),(.2,.2),(.3,.3),(.5,.5)): print('  + reading noise (IQR units)',nz,circ(nz,1,50))
# are the circuit's 'single-positive' calls real bands?
b=(2.202,1.856)
for k in ('N','G'):
    f=[]
    for j in range(24):
        N,G=z[:13,j,:,0],z[:13,j,:,1]; tn,tg=qt(N[0]),qt(G[0])
        for c in range(16):
            if st(N[0,c],G[0,c],tn,tg)=='D' and settle([st(N[t,c],G[t,c],tn,tg) for t in range(13)])==k: f.append((round(G[0,c]/b[0],2),round(N[0,c]/b[1],2),round(G[12,c]/b[0],2),round(N[12,c]/b[1],2)))
    print('circuit',k,'start->end (G,N fraction of max)',f)
from scipy.stats import fisher_exact, beta
print('G-only 0/31 v 8/42 p=%.4f (cells as independent); upper 95%% for 0/31 = %.3f; N 2/31 v 6/42 p=%.3f'%(fisher_exact([[0,31],[8,34]])[1],1-.05**(1/31),fisher_exact([[2,29],[6,36]])[1]))
band=lambda g,n:'N' if n>=.8 and g<=.1 else 'G' if g>=.8 and n<=.1 else 'C' if g>=.25 and n>=.25 else 'O'
out=[]
for j in range(24):
    N,G=z[:13,j,:,0],z[:13,j,:,1]; tn,tg=qt(N[0]),qt(G[0])
    for c in range(16):
        if st(N[0,c],G[0,c],tn,tg)=='D': out.append((settle([st(N[t,c],G[t,c],tn,tg) for t in range(13)]),band(G[0,c]/b[0],N[0,c]/b[1]),band(G[12,c]/b[0],N[12,c]/b[1])))
from collections import Counter
print('circuit (call, start band, end band)',Counter(out))
print('all 384 cells: band at start',Counter(band(g/b[0],n/b[1]) for n,g in z[0].reshape(-1,2)),'end',Counter(band(g/b[0],n/b[1]) for n,g in z[12].reshape(-1,2)))
