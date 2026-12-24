import json,gzip,glob,collections,numpy as np
from scipy.integrate import solve_ivp
from benchmarks.stage_response import high_both_progenitor as H
from embryo.noise_formation import cell_terms
C_lo,C_hi,G_lo,G_cut,N_hi=0.027952,0.032078,0.025969,0.026979,0.049048
p=H.params(); S=lambda g,F:g*F/(F+2.)
r=json.load(open('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/progenitor-repair-v1/rows.json'))
ops={(q['task'][2],q['task'][3],q['task'][4],q['task'][5]):q for q in r if q['task'][1]=='hetero' and q['task'][6]=='BDF' and not q.get('skipped')}
nat=[x for x in map(json.loads,gzip.open('archive/study-reviews/2026-11-22-progenitor-same-cell/cells.jsonl.gz','rt')) if x['ligand_source']=='native']
def ex(g,lo,hi,end):
    if S(g,lo)<C_lo and S(g,hi)>C_hi: return '?'
    return 'N' if S(g,lo)<C_lo else 'G' if S(g,hi)>C_hi else 'C'
acc=collections.defaultdict(lambda:[0,0]); cgn=collections.Counter(); conf=collections.Counter()
for x in nat:
    k=(x['spread'],x['history']); res=''
    for op,o in (('sham',('sham',0)),('after_G_loss',('remove_G',2)),('after_N_loss',('remove_N',2))):
        q=ops[k+o]; pr=ex(x['erk_gain'],q['F_min'],q['F_max'],q['F_end']); acc[op][0]+=1; acc[op][1]+=pr==x[op]; conf[op,x[op],pr]+=1; res+=pr
    cgn[res=='CGN',x['sham']+x['after_G_loss']+x['after_N_loss']=='CGN']+=1
print('extreme-ligand rule',{k:f'{v[1]}/{v[0]}' for k,v in acc.items()},'\n',dict(conf),'\nCGN (pred,actual)',dict(cgn))
# peer replay: 23 tags x 2 edits x 3 ops
cells=json.load(open('archive/study-reviews/2026-11-23-progenitor-peer-ligand-replay/cells.json'))
d='/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/progenitor-peer-ligand-replay-v1/'
ok=tot=0; bad=[]
for c in cells:
    with np.load(d+f"s{c['spread']}-h{c['history']}-cell{c['cell_id']}.npz") as a:
        for arm in ('native','remove_all'):
            for op,o in zip(('sham','G','N'),range(3)):
                L=a[f'{arm}_{op}_ligand']; pr=ex(c['gain'],L.min(),L.max(),L[-1]); obs=c['calls'][arm]['triple'][o]; tot+=1; ok+=pr==obs
                if pr!=obs: bad.append((arm,op,pr,obs))
print('peer replay tags: extreme rule',ok,'/',tot,collections.Counter(bad).most_common(6))
# independent integration of every NANOG-challenge path with interpolated ligand
d='/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/progenitor-nanog-challenge-v1/'
def rhs(t,y,g,Lt,L,T,end):
    x=y[None,:]; gg=0. if t<end else g
    G,N,R,E=y; a=cell_terms(p,G,N,R,E,0.)
    F=np.interp(t,Lt,L); dE=gg*p['va']*R*F/(F+p['Kd'])*(1-E)/(p['Ka']+1-E)-p['vin']*E/(p['Ki']+E)
    return [a[0]-a[1],a[2]-a[3],a[4]-a[5],dE]
def lab(y):
    g,n=y[0]/2.202,y[1]/1.856
    return 'N' if n>=.8 and g<=.1 else 'G' if g>=.8 and n<=.1 else 'C' if g>=.25 and n>=.25 else 'O'
tot=agree=0; diff=0; mism=[]; tags=json.load(open('archive/study-reviews/2026-11-23-progenitor-nanog-challenge/cells.json'))
for c in tags:
    with np.load(d+f"s{c['spread']}-h{c['history']}-cell{c['cell_id']}.npz") as a:
        for j,dur in enumerate(a['durations']):
            t,L,x=a[f't{j}'],a[f'ligand{j}'],a[f'x{j}']; T=t[0]; y=x[0]; 
            for lo,hi in ((T,T+dur),(T+dur,t[-1])):
                if hi<=lo: continue
                s=solve_ivp(rhs,(lo,hi),y,method='LSODA',rtol=1e-9,atol=1e-11,args=(c['gain'],t,L,T,T+dur),max_step=5.); y=s.y[:,-1]
            tot+=1; agree+=lab(y)==c['cases'][j]['settled']; diff=max(diff,np.abs(y-x[-1]).max())
            if lab(y)!=c['cases'][j]['settled']: mism.append((c['history'],c['cell_id'],float(dur),lab(y),c['cases'][j]['settled']))
print('NANOG challenge: my LSODA integration agrees on',agree,'/',tot,'settled classes; max end difference',round(diff,6),mism[:8])
