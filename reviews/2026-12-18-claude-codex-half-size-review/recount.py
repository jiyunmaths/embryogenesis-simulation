import json, hashlib, numpy as np
B='/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/frozen-lead-size-v1'
S=json.load(open(f'{B}/summary.json'))
for h in ['1501','1502','1503','1504','1505']:
    print(h)
    for arm in ['control','half']:
        p=f'{B}/runs/{h}/{arm}.json'
        sha=hashlib.sha256(open(p,'rb').read()).hexdigest()
        ok = sha==S['histories'][h][arm]['sha256']
        r=json.load(open(p))
        for x in r['rows']:
            if x['t'] not in (22.0,24.0,27.0): continue
            lab=np.array(x['labels']); icm=np.array([c=='I' for c in x['cls']]); ins=np.array([c=='1' for c in x['inner']]) if isinstance(x['inner'],str) else np.array(x['inner'],bool)
            face=np.array(x['cav_face'],float)
            N=int(((lab==1)&icm).sum()); G=int(((lab==-1)&icm).sum()); U=int(((lab==0)&icm).sum())
            fi=face[icm].sum(); fg=face[icm&(lab==-1)].sum()
            cov = fg/fi if fi>0 else float('nan')
            s=S['histories'][h][arm]['ages'][f"{x['t']}"]
            sc=s['marker_counts']; scov=s['cavity_faces']['pre_coverage']['icm']
            match = (sc['epi'],sc['pre'],sc['unresolved'])==(N,G,U) and (np.isnan(cov) and scov is None or abs((scov or 0)-cov)<1e-6 if not np.isnan(cov) else True)
            # N fraction among resolved ICM
            print(f"  {arm:7s} t{x['t']:5.1f} n{x['n']:4d} ICM {icm.sum():3d} N/G/U {N:2d}/{G:2d}/{U:2d} Nfrac {N/max(icm.sum(),1):.3f} ICMface {fi:8.1f} PrEcov {cov:.3f} inside {ins.sum():2d} water {x['water_pl']:.0f} sha_ok {ok} match {match}")
