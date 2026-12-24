import json, sys, numpy as np
B='/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/frozen-lead-size-v1/runs'
for h in ['1501','1503','1505']:
    out=[]
    for arm in ['control','half']:
        r=json.load(open(f'{B}/{h}/{arm}.json'))
        rows=r['rows']
        for t in (22.,24.,27.):
            x=min(rows,key=lambda q:abs(q['t']-t))
            lab=np.array(x['labels']); icm=np.array([c=='I' for c in x['cls']]); inner=np.array(x['inner'],bool)
            n=x['n']; ni=int(icm.sum())
            out.append((arm,x['t'],n,ni,round(ni/n,3),int(((lab==1)&icm).sum()),int(((lab==-1)&icm).sum()),int(((lab==0)&icm).sum()),int(inner.sum()),round(float(x.get('water_pl',0) if not isinstance(x.get('water_pl'),list) else sum(x['water_pl'])),1)))
    print(h)
    for o in out: print('  %-7s t %5.2f cells %3d ICM %2d (share %.3f) N/G/U %2d/%2d/%2d strict-inside %2d water %s'%o)
