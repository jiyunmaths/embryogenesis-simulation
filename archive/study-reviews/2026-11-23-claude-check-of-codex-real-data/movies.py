"""Independent recount of the sister and double-positive movie results, plus drift, channel-correlation and noise controls. Only NG-2/5/7 (development). Post hoc."""
import numpy as np, json
from collections import defaultdict
B='/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/saiz2016-stage-response/raw-division-v1/'
STR={'NG-2':2,'NG-5':4,'NG-7':4}
def load(u):
    z=np.load(B+u+'-observations.npz'); nm=z['Name']; ix={n:i for i,n in enumerate(nm)}; ch=defaultdict(list); par={}
    E=z['edge_index']
    for a,b in E:
        a,b=int(a),int(b)
        if z['frame'][a]>z['frame'][b]: a,b=b,a
        ch[a].append(b); par[b]=a
    return dict(nm=nm,f=z['frame'],q=z['quality'],N=z['Nanog'],G=z['Gata6'],H=z['Histone'],ch=ch,par=par)
def founders(m,s):
    c=np.bincount(m['f']); first=int(np.flatnonzero(c>=32)[0]); ent=first+(-first)%s; ok=(m['f']==ent)&~m['q']&np.isfinite(m['N'])&np.isfinite(m['G']); return ent,np.flatnonzero(ok)
def seg(m,i):
    p=[i]
    while len(m['ch'][p[-1]])==1: p.append(m['ch'][p[-1]][0])
    return p
def fam(m,s):
    ent,F=founders(m,s); out=[]
    for i in F:
        e=seg(m,i)[-1]; k=m['ch'][e]
        if len(k)!=2: continue
        ps=[]
        for c in k:
            p=seg(m,c); fr=m['f'][p]; st=[j for j,x in zip(p,fr) if (x-ent)%4==0 and np.isfinite(m['N'][j]) and np.isfinite(m['G'][j])]; 
            on=[j for j,x in zip(p,fr) if (x-ent)%4==0]; on=on[:9]
            ps.append(on if len(on)==9 and all(np.isfinite(m['N'][j]) and np.isfinite(m['G'][j]) and not m['q'][j] for j in on) else None)
        if None in ps: continue
        r=i
        while r in m['par']: r=m['par'][r]
        out.append(dict(i=i,root=r,birth=int(m['f'][k[0]]),p=np.array(ps)))
    return ent,out
def run(a,b,k=5,corr=True):
    o=np.where((a[:,0]>b[:,0])&(a[:,1]<b[:,1]),1,np.where((a[:,0]<b[:,0])&(a[:,1]>b[:,1]),-1,0))
    for v in (1,-1):
        c=0
        for x in o:
            c=c+1 if x==v else 0
            if c>=k: return True
    return False
def concord(a,b,k=5):  # same daughter higher in BOTH channels, five readings running
    o=np.where((a[:,0]>b[:,0])&(a[:,1]>b[:,1]),1,np.where((a[:,0]<b[:,0])&(a[:,1]<b[:,1]),-1,0))
    for v in (1,-1):
        c=0
        for x in o:
            c=c+1 if x==v else 0
            if c>=k: return True
    return False
def spear(x,y):
    r=lambda v:np.argsort(np.argsort(v)); return np.corrcoef(r(x),r(y))[0,1]
S,C,SC,CC=[],[],[],[]
for u,s in STR.items():
    m=load(u); ent,F=fam(m,s); X=[np.stack((m['N'][f['p']],m['G'][f['p']]),-1) for f in F]; hs=[run(*x) for x in X]; ch=[concord(*x) for x in X]; con,con2,ncp=[],[],set(); n=0; k=0
    for a,fa in enumerate(F):
        r,r2=[],[]
        for b,fb in enumerate(F):
            if a==b or fa['root']==fb['root'] or abs(fa['birth']-fb['birth'])>4: continue
            v=[run(X[a][i],X[b][j]) for i in (0,1) for j in (0,1)]; v2=[concord(X[a][i],X[b][j]) for i in (0,1) for j in (0,1)]; r.append(np.mean(v)); r2.append(np.mean(v2))
            if a<b: n+=4; k+=sum(v)
        con.append(np.mean(r)); con2.append(np.mean(r2))
    print(u,'families',len(F),'sisters',sum(hs),'control %d/%d'%(k,n),'rate %.3f'%np.mean(con),'| same daughter higher in BOTH: sisters %d (%.3f) controls %.3f'%(sum(ch),np.mean(ch),np.mean(con2)))
    S.append(np.mean(hs)); C.append(np.mean(con)); SC.append(np.mean(ch)); CC.append(np.mean(con2))
    e=(m['f']==ent)&np.isfinite(m['N'])&np.isfinite(m['G']); print('   entry: spearman N,G %.2f  N,Hist %.2f  G,Hist %.2f'%(spear(m['N'][e],m['G'][e]),spear(m['N'][e],m['H'][e]),spear(m['G'][e],m['H'][e])),
      'sister dG vs dN at h0 %.2f, h8 %.2f'%tuple(spear([x[0,t,0]-x[1,t,0] for x in X],[x[0,t,1]-x[1,t,1] for x in X]) for t in (0,8)))
    base=None; row=[]
    for h in range(0,17,2):
        w=(m['f']==ent+4*h)&np.isfinite(m['N'])&np.isfinite(m['G']); row.append((h,int(w.sum()),round(float(np.median(m['N'][w])),1),round(float(np.median(m['G'][w])),1)))
    q=[np.quantile(m[c][e],[.25,.5]).round(1) for c in 'NG']; print('   entry quartile/median N,G',q,'hour: n medN medG',row)
    w=[((m['f']==ent+4*h)&np.isfinite(m['G'])) for h in (0,4,8,12)]; print('   fraction of all cells below entry q25: G',[round(float((m['G'][x]<=q[1][0]).mean()),2) for x in w],'N',[round(float((m['N'][x]<=q[0][0]).mean()),2) for x in w])
print('equal-embryo: sisters %.4f controls %.4f diff %.4f | concordant sisters %.3f controls %.3f'%(np.mean(S),np.mean(C),np.mean(S)-np.mean(C),np.mean(SC),np.mean(CC)))
