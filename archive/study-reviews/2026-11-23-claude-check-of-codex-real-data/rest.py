"""Remaining recounts: depth, reporter precision, neighbor and sustained-neighbor studies, ICM entry counts. Post hoc."""
import sys; sys.path.insert(0,'archive/study-reviews/2026-11-23-claude-check-of-codex-real-data')
import io, contextlib, csv, json, numpy as np
from collections import defaultdict
with contextlib.redirect_stdout(io.StringIO()):
    import movies as M
    import simon as S
# depth
dz=defaultdict(lambda:([],[]))
for u in S.us:
    for a,b in S.product(np.flatnonzero((S.emb==u)&(S.lab=='PrE')),np.flatnonzero((S.emb==u)&(S.lab=='EPI'))):
        s=S.V[a,:5]-S.V[b,:5]
        if s[0]<0: dz[u][0 if (s<0).all() else 1].append(S.Z[a,0]-S.Z[b,0])
g=[(np.mean(a),np.mean(b)) for a,b in dz.values() if a and b]; g=np.array(g); print('depth: embryos',len(g),'persistent %.2f transient %.2f diff %.2f'%(*g.mean(0),np.subtract(*g.T).mean()))
# reporter precision in DP cells, 60-115 min, all stages? (Codex: 12 embryos, 97 tracks)
def prec(name,sel):
    out,rk=[],[]
    for u in sorted({k[0] for k in sel}):
        q=[];tt=[];ks=[k for k in sel if k[0]==u]
        for k in ks:
            v=[vals.get((k,t),np.nan) for t in range(60,116,5)]; d=np.diff(np.log(v)); d=d[np.isfinite(d)]
            if len(d): q.append((d**2).mean()/2)
        if q: out.append(np.sqrt(np.mean(q)))
        c=n=0
        for t in range(60,111,5):
            for i in range(len(ks)):
                for j in range(i):
                    x=[vals.get((ks[w],tt),np.nan) for w in (i,j) for tt in (t,t+5)]
                    if np.isfinite(x).all(): n+=1; c+=((x[0]>x[2])==(x[1]>x[3]))
        if n: rk.append(c/n)
    print('precision',name,'embryos',len(out),'tracks',len(sel),'mean sd %.4f'%np.mean(out),'order kept %.4f'%np.mean(rk))
vals={}
for r in csv.DictReader(open(S.D+'Lineage_2hr.csv')):
    lab=set(r['Label'].split(';'))
    if r['TE.ICM']=='ICM' and not lab&S.BAD and float(r['Value'])>0: vals[(r['Embryo.Id'],r['MtUniqueID']),int(r['TimeM'])]=float(r['Value'])
prec('DP endpoint (32-128)',[k for k,c in zip(S.ix,S.lab) if c=='DP'])
# neighbors
P='/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/saiz2016-stage-response/'
src=P+'live-reporter-python-reader-v1/extraction-v2/plain/'; cfg=json.load(open('benchmarks/stage_response/raw_division_config.json'))['recordings']
rows=[]
for u,st in M.STR.items():
    m=M.load(u); ent,F=M.fam(m,st); z=np.load(src+cfg[u]['file']); ix={n:i for i,n in enumerate(z['Name'])}; N,G=z['Nanog_raw'],z['Gata6_raw']; X=np.stack([z['Centroid_'+c] for c in 'XYZ'],-1)
    fr=np.empty(len(N),int); 
    for n,i in ix.items(): fr[i]=m['f'][np.flatnonzero(m['nm']==n)[0]]
    e=(fr==ent)&np.isfinite(N)&np.isfinite(G); iq=[np.subtract(*np.quantile(v[e],[.75,.25])) for v in (N,G)]
    for f in F:
        nodes=np.array([[ix[m['nm'][j]] for j in d] for d in f['p']]); a,b=nodes
        def scene(h):
            w=np.flatnonzero((fr==fr[a[h]])&np.isfinite(N)&np.isfinite(X).all(1)); w=w[~np.isin(w,[a[h],b[h]])]; hi=N[w]>=np.quantile(N[w],.75); d=[np.linalg.norm(X[w]-X[x[h]],axis=1) for x in (a,b)]; return hi,d
        hi,d=scene(0); sg=np.sign(d[1][hi].min()-d[0][hi].min()); sn=[(N[a[0]]-N[b[0]])/iq[0],(G[a[0]]-G[b[0]])/iq[1]]; dc=((G[a[8]]-G[a[0]])-(G[b[8]]-G[b[0]]))/iq[1]
        ex=[]
        for h in range(5):
            hi,d=scene(h); ex.append([hi[np.argsort(x)[:3]].any() for x in d])
        ex=np.array([.5,1,1,1,.5])@np.array(ex,float); late=((G[a[8]]-G[a[4]])-(G[b[8]]-G[b[4]]))/iq[1]; s4=[(N[a[4]]-N[b[4]])/iq[0],(G[a[4]]-G[b[4]])/iq[1]]
        rows.append((u,sg,dc,*sn,ex[0]-ex[1],late,*s4,(G[a[8]]-G[a[0]])/iq[1],(G[b[8]]-G[b[0]])/iq[1]))
U=np.array([r[0] for r in rows]); A=np.array([r[1:] for r in rows],float); w=np.array([1/(3*(U==u).sum()) for u in U])
fit=lambda D,y,w:np.linalg.lstsq(D*np.sqrt(w)[:,None],y*np.sqrt(w),rcond=None)[0]
print('nearer larger',int((A[:,0]*A[:,1]>0).sum()),'/',len(A),'adjusted %.4f'%fit(np.column_stack((A[:,0],A[:,2:4])),A[:,1],w)[0])
k=A[:,4]!=0; print('sustained: unequal',k.sum(),'more exposed larger',int((np.sign(A[k,4])*A[k,5]>0).sum()),'slope %.4f'%fit(np.column_stack((A[:,4],A[:,6:8])),A[:,5],w)[0])
rng=np.random.default_rng(0); b=[]
for _ in range(2000):
    i=np.concatenate([rng.choice(np.flatnonzero(U==u),(U==u).sum()) for u in M.STR]); b.append((fit(np.column_stack((A[i,0],A[i,2:4])),A[i,1],w[i])[0],fit(np.column_stack((A[i,4],A[i,6:8])),A[i,5],w[i])[0]))
print('family-bootstrap 95%% within embryos: nearer effect [%.3f %.3f] IQR; per extra hour [%.3f %.3f] IQR'%(*np.quantile([x[0] for x in b],[.025,.975]),*np.quantile([x[1] for x in b],[.025,.975])))
print('sisters: SD of 8 h GATA6 change %.2f IQR; SD of sister difference in change %.2f IQR'%(A[:,8:].std(),A[:,1].std()))
# ICM entry
c=0
for u in ('NG-5','NG-7'):
    m=M.load(u); ent,F=M.founders(m,M.STR[u]); c+=int(((m['N'][F]>=162.18054438)&(m['G'][F]>=141.88978229)).sum())
m=M.load('NG-2'); ent,F=M.founders(m,2); q=np.median(m['G'][F]); dp=[i for i in F if m['N'][i]>=np.median(m['N'][F]) and m['G'][i]>=q]
print('ICM raw entry DP in NG-5/7',c,'of 65; NG-2 entry DP cells above its own terminal GATA6 cutoff',int((m['G'][dp]>=141.88978).sum()),'of',len(dp),'| GATA6 of those cells',np.sort(m['G'][dp]).round(0),'terminal PE median 153.7, EPI median 130.1')
fx=defaultdict(lambda:defaultdict(int))
for r in csv.DictReader(open(P+'source/FGF_all_pooled_trans.csv')):
    if r['Markers']=='C2G6NG' and r.get('Treatment') in ('Littermate',) and r['Cellcount'] in ('32','33') and not r['Embryo_ID'].startswith('082015') and r['TE_ICM']=='ICM': fx[r['Embryo_ID']][r.get('Identity.km','?')]+=1
print('fixed',{k:dict(v) for k,v in fx.items()})
