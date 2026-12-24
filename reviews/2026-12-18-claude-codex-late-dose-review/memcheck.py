import json, numpy as np
B='/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/late-fgf4-half-dose-v1/runs'
fold=2.0881
for h in ['1501','1502','1503','1504','1505']:
    r=json.load(open(f'{B}/{h}/late_half.json'))
    x=[x for x in r['rows'] if abs(x['t']-21.5)<1e-9][0]
    lab=np.array(x['labels']); icm=np.array([c=='I' for c in x['cls']]); m=np.array(x['commitment'])
    g=(lab==-1)&icm
    print(h,'tagged',int(g.sum()),'memory min %.3f'%m[g].min(),'below fold/3 (%.3f): %d'%(fold/3,int((m[g]<fold/3).sum())), 'sorted low',np.round(np.sort(m[g])[:4],3))
# 1505 differing cells
c=json.load(open(f'{B}/1505/control.json'))['rows'][-1]; l=json.load(open(f'{B}/1505/late_half.json'))['rows'][-1]
cl=dict(zip(c['addresses'],c['labels'])); ll=dict(zip(l['addresses'],l['labels'])); ci=dict(zip(c['addresses'],c['cls']))
diff=[a for a in cl if cl[a]!=ll.get(a) and ci[a]=='I']
print('1505 differing ICM cells',[(a,cl[a],ll[a]) for a in diff])
x=[x for x in json.load(open(f'{B}/1505/late_half.json'))['rows'] if abs(x['t']-21.5)<1e-9][0]
d=dict(zip(x['addresses'],x['labels']))
for a in diff:
    anc=[a[:k] for k in range(len(a),0,-1) if a[:k] in d]
    print(a,'ancestor at 21.5',anc[0],'label',d[anc[0]])
