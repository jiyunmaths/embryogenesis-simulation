import json, numpy as np
B='/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/late-fgf4-half-dose-v1/runs'
S=json.load(open('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/late-fgf4-half-dose-v1/summary.json'))
for h in ['1501','1502','1503','1504','1505']:
    for arm in ['control','late_half']:
        r=json.load(open(f'{B}/{h}/{arm}.json')); x=r['rows'][-1]
        lab=np.array(x['labels']); icm=np.array([c=='I' for c in x['cls']])
        mine=dict(nanog=int(((lab==1)&icm).sum()),gata6=int(((lab==-1)&icm).sum()),unresolved=int(((lab==0)&icm).sum()),icm=int(icm.sum()))
        theirs=S['histories'][h]['pair'][arm]['counts']
        print(h,arm,'t',x['t'],'n',x['n'],mine,'MATCH' if mine==theirs else ('DIFF',theirs),'checks',{k:v for k,v in r['checks'].items()} if isinstance(r['checks'],dict) else r['checks'], 'dose_steps',r['dose_steps'])
