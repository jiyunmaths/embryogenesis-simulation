"""Independent native-edge and scalar recount of the marker/histone fold comparisons."""
from collections import Counter, defaultdict
from math import exp, isfinite, log, sqrt
from statistics import mean, median

import numpy as np
from scipy.stats import spearmanr

from benchmarks.stage_response import histone_marker_change as study


def verify():
    saved=study.joint.read(study.REVIEW/'result.json')
    parent=study.joint.read(study.PARENT)
    cfg=study.joint.read(study.joint.CONFIG)['recordings']
    previous=study.joint.read(study.LINEAGES)
    entry_by_unit=study.joint.read(study.joint.previous.LAUNCH/'registration.json')['entry_frames']
    checked,paths=0,0
    for u in study.TEST:
        with np.load(study.joint.raw_path(cfg[u])) as raw:
            names=raw['Name'].tolist()
            xyz=list(zip(raw['Nanog_raw'],raw['Gata6_raw'],raw['Histone_raw'],strict=True))
            frames=[int(n.split('_')[0]) for n in names]
            ancestor,degree={},Counter()
            for a,b in raw['edge_index']:
                p,q=sorted([a,b],key=frames.__getitem__)
                assert q not in ancestor and frames[q]==frames[p]+1
                ancestor[q]=p
                degree[p]+=1
        floor=np.asarray(parent['floor'][u])
        jitter=np.array(parent['jitter'][u])
        hs=saved['embryos'][u]['histone_jitter']
        entry=entry_by_unit[u]
        roots=previous['founders'][u]
        tracks=[]
        for leaf,t in enumerate(frames):
            if t!=entry+64:
                continue
            i=leaf
            w=1.
            samples={}
            while frames[i]>entry and i in ancestor:
                samples[frames[i]]=xyz[i]
                i=ancestor[i]
                w/=degree[i]
            if frames[i]!=entry or names[i] not in roots:
                continue
            samples[entry]=xyz[i]
            tracks.append((names[i],w,[samples[entry+4*h] for h in (0,1,2,14,15,16)]))
        assert len(tracks)==saved['embryos'][u]['branches']
        paths+=len(tracks)
        off=float(np.quantile([v[2] for v in xyz if all(isfinite(f) for f in v)],.05))
        assert abs(off-saved['embryos'][u]['histone_fifth_percentile'])<1e-12
        for name,h0 in [('raw',0.),('q05',off)]:
            for shift,f in study.own.settings():
                groups={'icm':[],'other':[]}
                for root,w,six in tracks:
                    a,b=[[v for v in group if all(map(isfinite,v))] for group in (six[:3],six[3:])]
                    if min(len(a),len(b))<2:
                        continue
                    vals_a=[mean(col)-base for col,base in zip(zip(*a),[*list(floor+shift),h0])]
                    vals_b=[mean(col)-base for col,base in zip(zip(*b),[*list(floor+shift),h0])]
                    if any(vals_a[i]<3*s/sqrt(len(a)) for i,s in enumerate([*jitter,hs])) or vals_b[2]<3*hs/sqrt(len(b)):
                        continue
                    n,g=[max(vals_b[i],jitter[i]/sqrt(len(b)))/vals_a[i] for i in (0,1)]
                    groups['icm' if roots[root] else 'other'].append((root,w,n,g,vals_b[2]/vals_a[2]))
                control=defaultdict(list)
                for root,w,n,g,h in groups['other']:
                    control[root].append((w,log(h)))
                typical=exp(median(sum(w*v for w,v in pairs)/sum(w for w,_ in pairs) for pairs in control.values()))
                for group,rows in groups.items():
                    saved_group=saved['embryos'][u]['grid'][name][study.own.setting_key(shift,f)][group]
                    total=sum(w for _,w,_,_,_ in rows)
                    stats=[total,*[sum(w for _,w,n,g,h in rows if n>=f*d(h) and g>=f*d(h))/total
                              for d in [lambda h:1.,lambda h:h,lambda h:h/typical]]]
                    expected=[saved_group[k] for k in ('matched_weight','matched_corise','divided_by_histone','detrended_histone')]
                    np.testing.assert_allclose(stats,expected,rtol=0,atol=1e-12)
                    checked+=len(stats)
                    if group=='icm' and name=='raw' and (shift,f)==study.own.NOMINAL:
                        by=defaultdict(list)
                        for root,w,n,g,h in rows:
                            by[root].append((w,(log(n)+log(g))/2,log(h)))
                        vals=[[sum(w*p[j] for w,*p in v)/sum(t[0] for t in v) for j in (0,1)] for v in by.values()]
                        np.testing.assert_allclose(spearmanr(*zip(*vals)).statistic,saved['founder_association']['by_embryo'][u],atol=1e-12)
    return dict(independent_native_paths=paths,matched_statistics_verified=checked,founder_rank_correlations_verified=2,
                result_sha256=study.own.C.sha(study.REVIEW/'result.json'))


if __name__=='__main__':
    study.save(study.REVIEW/'audit.json',verify())
