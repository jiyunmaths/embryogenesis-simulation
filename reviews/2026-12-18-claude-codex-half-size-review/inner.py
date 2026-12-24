import json, numpy as np
from math import comb
B='/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/frozen-lead-size-v1/runs'
for h in ['1501','1502','1503','1504','1505']:
    r=json.load(open(f'{B}/{h}/half.json')); rows=r['rows']
    tr=[(x['t'],x['n'],sum(c=='1' for c in x['inner']),sum(c=='I' for c in x['cls']),round(x['water_pl'])) for x in rows]
    # sample every ~2 units
    pick=[q for q in tr if abs(q[0]*2-round(q[0]*2))<1e-9 and q[0]%2==0 or q[0]==27.0]
    print(h,'(t,n,inside,ICM,water):',pick)
    x=rows[-1]; icm=np.array([c=='I' for c in x['cls']]); ins=np.array([c=='1' for c in x['inner']]); out=np.array(x['out_um2']); face=np.array(x['cav_face'])
    sel=icm&~ins
    print('   ICM-class not inside:',int(sel.sum()),'outer-surface area um2:',np.round(out[sel]).tolist(),'cavity face:',np.round(face[sel]).tolist())
# pooled NANOG share and binomial check
cN=104;cT=200;hN=29;hT=50
p=cN/cT; obs=hN
pv=sum(comb(hT,k)*p**k*(1-p)**(hT-k) for k in range(hT+1) if comb(hT,k)*p**k*(1-p)**(hT-k)<=comb(hT,obs)*p**obs*(1-p)**(hT-obs)+1e-15)
print('pooled NANOG share control',p,'half',hN/hT,'two-sided binomial p',round(pv,3))
for n in (4,8,12,14): print('ICM n',n,'binomial SD of share at p=0.52:',round((p*(1-p)/n)**.5,3))
