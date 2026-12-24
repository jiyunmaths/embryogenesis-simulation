import json,numpy as np
from scipy.integrate import solve_ivp
import branches as b
p=b.p
def rhs(t,y,S): return b.f(y,S)
def run(y,S,T): return solve_ivp(rhs,(0,T),y,method='Radau',rtol=1e-9,atol=1e-11,args=(S,)).y[:,-1]
res=[]; same=n=0; worst=0
for c in json.load(open('archive/study-reviews/2026-11-23-progenitor-timed-ligand-restoration/cells.json')):
    g,L=c['gain'],c['intact']; S1=g*L/(L+2); S2=g*.75*L/(.75*L+2)
    y0=[y for y in b.stable(S1,5) if b.cls(y)=='G'][0]
    br=[]
    for name,lo,hi in (('loseG',*[x/16 for x in c['brackets'][0]]),('toN',*[x/16 for x in c['brackets'][1]])):
        ends=[b.cls(run(run(y0,S2,T) if T>0 else y0,S1,600.)) for T in (lo,hi)]
        br.append(ends)
    want=[['G','C'],['C','N']]; res.append(br==want); n+=1
    res[-1] or print(c['history'],c['cell_id'],br)
print('both timed brackets reproduced from gain and ligand alone:',sum(res),'/',n)
