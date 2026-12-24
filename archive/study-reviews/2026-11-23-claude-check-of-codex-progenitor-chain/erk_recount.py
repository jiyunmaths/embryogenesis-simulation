"""Recount of the ERK studies from saved end states with my own classifier and scoring. Post hoc, Claude."""
import numpy as np, json, glob, re, collections, os
B='/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/'; g0,n0=2.202,1.856
def cls(x):
    g,n=x[:,0]/g0,x[:,1]/n0
    return np.where((n>=.8)&(g<=.1),'N',np.where((g>=.8)&(n<=.1),'G',np.where((g>=.25)&(n>=.25),'C','O')))
def last(files): return max(files,key=lambda f:int(re.search(r't(\d+)\.npz',f).group(1)))
def direction(sh,tr,t): 
    o='N' if t=='G' else 'G'; return (tr==t).sum()>(sh==t).sum() and not ((tr==o)&(sh!=o)).any()
def endcls(tr,ids): 
    out=np.full(16,'-'); out[ids]=cls(tr[-1,:-3].reshape(-1,4)); return out
# shuffle
fam=collections.Counter(); shamC=collections.Counter(); elig=0; shch=collections.Counter(); hist=collections.defaultdict(list)
for s in range(3):
  for h in range(24):
    d=f'{B}progenitor-erk-shuffle-v1/s{s}-h{h}/'; z=np.load(d+'inputs.npz'); lab=cls(z['original'][:-1].reshape(16,4)); C=np.flatnonzero(lab=='C')
    f=np.load(last(glob.glob(d+'t*.npz'))); ok=len(C)>0; elig+=ok; i=-1
    for fm,n in (('native',1),('all',16),('survivors',16),('within',16)):
      for _ in range(n):
        i+=1; e={op:endcls(f[f'a{i}_{op}'],z[op]) for op in ('sham','G','N')}; shch[fm]+=bool((e['sham']!=lab).any())
        if not ok: continue
        sc=[direction(e['sham'][C],e[t][C],t) for t in 'GN']; stay=bool((e['sham'][C]=='C').all())
        for k,v in (('n',1),('G',sc[0]),('N',sc[1]),('both',all(sc))): fam[fm,k]+=int(v)
        shamC[fm,stay,'n']+=1; shamC[fm,stay,'both']+=int(all(sc)); hist[fm].append(((e['sham'][C]=='C').mean(),all(sc),len(C)))
print('shuffle eligible',elig,dict(fam)); print('sham class changed',dict(shch)); 
for k in ('native','all','survivors','within'): print('  ',k,'all tags stay C in sham: n=%d both=%d | some tag leaves: n=%d both=%d'%(shamC[k,True,'n'],shamC[k,True,'both'],shamC[k,False,'n'],shamC[k,False,'both']))
# class protection
ct=collections.Counter(); ch=collections.Counter(); st=collections.Counter()
ARMS=['C','G','N','rC','rG','rN']
for s in range(3):
  for h in range(24):
    d=f'{B}progenitor-erk-class-protection-v1/s{s}-h{h}/'; z=np.load(d+'inputs.npz'); lab=cls(z['original'][:-1].reshape(16,4)); C=np.flatnonzero(lab=='C'); memo={}
    for i in range(len(z['permutations'])):
        f=np.load(last(glob.glob(d+f'a{i}-t*.npz'))); e={op:endcls(f[op],z[op]) for op in ('sham','G','N')}
        memo[i]=((e['sham']!=lab).any(),[direction(e['sham'][C],e[t][C],t) for t in 'GN'] if len(C) else None,bool((e['sham'][C]=='C').all()))
    for dr in z['draw_indices']:
      for a,i in zip(ARMS,dr):
        ch[a]+=bool(memo[i][0])
        if len(C): ct[a,'n']+=1; ct[a,'G']+=memo[i][1][0]; ct[a,'N']+=memo[i][1][1]; ct[a,'both']+=all(memo[i][1]); st[a,memo[i][2],'n']+=1; st[a,memo[i][2],'both']+=all(memo[i][1])
print('class protection',{k:int(v) for k,v in ct.items()}); print('sham changed',dict(ch))
for a in ARMS: print('  ',a,'stay n=%d both=%d | leave n=%d both=%d'%(st[a,True,'n'],st[a,True,'both'],st[a,False,'n'],st[a,False,'both']))
# ligand replay
from benchmarks.stage_response import progenitor_erk_ligand_replay as L
ct=collections.Counter(); chk=B+'progenitor-erk-ligand-replay-v1-checked/'; used=0
for s in range(3):
  for h in range(24):
    d=f'{B}progenitor-erk-ligand-replay-v1/s{s}-h{h}/'
    if not os.path.isdir(d): continue
    for dr in range(16):
        fs=glob.glob(d+f'd{dr}-t*.npz'); c=chk+f's{s}-h{h}/'; cf=glob.glob(c+f'd{dr}-t*.npz')
        if cf: fs=cf; used+=1
        f=np.load(last(fs)); rm=f['receiver_map']
        for src in L.SOURCES:
            lb={op:cls(f[f'{src}_{op}_receiver'][-1])[rm] for op in ('sham','G','N')}
            for j,r in enumerate(L.RECEIVERS):
                sc=[direction(lb['sham'][j],lb[t][j],t) for t in 'GN']; ct[src,r,'n']+=1; ct[src,r,'G']+=int(sc[0]); ct[src,r,'N']+=int(sc[1]); ct[src,r,'both']+=int(all(sc))
print('ligand replay (repaired draws used %d)'%used); 
for k in sorted({k[:2] for k in ct}): print('  ',k,[ct[k+(q,)] for q in ('n','G','N','both')])
# matched ERK at 600
for state in ('original','adapted'):
    ct=collections.Counter()
    for s in range(3):
      for h in range(24):
        f=np.load(f'{B}progenitor-matched-erk-v1/{state}-{s}-{h}-BDF.npz'); lab=cls(f['original'][:-1].reshape(16,4)); C=np.flatnonzero(lab=='C')
        if not len(C) or (lab=='G').sum()<2 or (lab=='N').sum()<2: continue
        ct['n']+=1; E=lambda k:endcls(f[k],f[k+'_indices'])
        for arm in ('variable','mean','unit'):
            sc=[direction(E(f'{arm}_sham' if arm!='mean' else f'mean_sham_{t}')[C],E(f'{arm}_{t}')[C],t) for t in 'GN']; ct[arm]+=all(sc)
    print('matched',state,dict(ct))
