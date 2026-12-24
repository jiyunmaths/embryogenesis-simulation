import json, numpy as np, sys
B='/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/late-fgf4-half-dose-v1/runs'
out={}
for h in ['1501','1502','1503','1504','1505']:
    for arm in ['control','late_half']:
        r=json.load(open(f'{B}/{h}/{arm}.json'))
        rows=[x for x in r['rows'] if x['t']>=21.5-1e-9]
        first=rows[0]; tag=[a for a,l,c in zip(first['addresses'],first['labels'],first['cls']) if l==-1 and c==1] if 'cls' in first else None
        res=[]
        for x in rows:
            lab=np.array(x['labels']); raw=np.array(x['raw_fgf4']); eff=np.array(x['effective_signal']); com=np.array(x['commitment'])
            cls=np.array(x['cls']); g=lab==-1
            ng=np.array(x['ng'])
            res.append((x['t'], float(raw[g].mean()) if g.any() else None, float(raw[g].min()) if g.any() else None, float(eff[g].mean()) if g.any() else None, float(com[g].mean()) if g.any() else None, float(raw.mean())))
        out[f'{h}-{arm}']=res
        print(h,arm,'cls sample',first['cls'][:5],'labels',sorted(set(first['labels'])), 'ng shape',np.array(first['ng']).shape)
        for t,a,b,c,d,e in res[::8]+[res[-1]]:
            print(f'  t {t:6.3f} G-high raw mean {a:.3f} min {b:.3f} eff {c:.3f} memory {d:.3f} all-cell raw {e:.3f}')
json.dump(out,open(sys.argv[1],'w'))
