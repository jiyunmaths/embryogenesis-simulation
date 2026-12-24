"""Recount source labels on native frames, reconstruct daughter paths and verify adjusted effects."""
import json
import math
from collections import Counter, defaultdict

import numpy as np

from benchmarks.stage_response.double_positive_formation import ROOT, sha
from benchmarks.stage_response.sister_distance_match import PARENT, PLAIN
from benchmarks.stage_response.sister_marker_order_audit import native_tracks
from benchmarks.stage_response.sister_nanog_neighbor import DRAWS, REVIEW, SEED


def fractionally_weighted_fit(data, sign, *, endpoint=False):
    y=np.asarray([r['delta_later' if endpoint else 'delta_change'] for r in data])
    markers=np.asarray([r['delta_start'] for r in data])
    counts=Counter(r['embryo'] for r in data)
    w=np.asarray([1/counts[r['embryo']] for r in data])
    # Orient each pair near minus far and explicitly fit the intercept.
    x=np.column_stack([np.ones(len(data)),markers*sign[:,None]])
    return np.linalg.solve((x.T*w)@x,(x.T*w)@(y*sign))[0]


def audit():
    result=json.loads((REVIEW/'summary.json').read_text())
    saved={(r['embryo'],r['mother']):r for r in json.loads((REVIEW/'paired_observations.json').read_text())}
    config=json.loads((ROOT/'benchmarks/stage_response/raw_division_config.json').read_text())['recordings']
    flow=json.loads((PARENT/'summary.json').read_text())['movie_flow']
    checked, pools, gap=[],[],[]
    for u,spec in config.items():
        if spec['role']!='development':
            continue
        tracks,iqr=native_tracks(u,spec,flow[u])
        if not tracks:
            continue
        paired=defaultdict(list)
        for t in tracks:
            paired[t['mother']].append(t)
        with np.load(PLAIN/'plain'/spec['file']) as z:
            names=z['Name']
            frames=np.array([int(n.split('_')[0]) for n in names])
            xyz=np.column_stack([z['Centroid_'+c] for c in 'XYZ'])
            nanog=z['Nanog_raw']
            edges=z['edge_index']
        parents,children={},defaultdict(list)
        for a,b in edges:
            a,b=sorted((int(a),int(b)),key=frames.__getitem__)
            parents[b]=a
            children[a].append(b)
        idx={k:i for i,k in enumerate(names)}
        for mother,ds in paired.items():
            r=saved[u,mother]
            a,b=sorted(ds,key=lambda t:r['daughters'].index(t['name']))
            assert a['start']==b['start']==r['frame']
            focal=[idx[d['nodes'][0]] for d in (a,b)]
            eligible=[i for i in np.flatnonzero(frames==r['frame']) if i not in focal and math.isfinite(nanog[i])
                      and np.isfinite(xyz[i]).all()]
            assert len(eligible)==r['candidate_count']==r['tracked_others']
            # Explicit linear percentile from the ordered list, independent of np.quantile.
            ranked=sorted(nanog[i] for i in eligible)
            j,frac=divmod(.75*(len(ranked)-1),1)
            threshold=(1-frac)*ranked[int(j)]+frac*ranked[int(j)+1]
            hi=[i for i in eligible if nanog[i]>=threshold]
            assert len(hi)==r['high_count'] and abs(r['threshold']-threshold)<1e-12
            distances=np.array([[math.dist(xyz[k],xyz[i]) for i in eligible] for k in focal])
            near=[min(hi,key=lambda i:math.dist(xyz[k],xyz[i])) for k in focal]
            assert [[str(names[i])] for i in near]==r['selected_sources']
            mins=[math.dist(xyz[k],xyz[h]) for k,h in zip(focal,near,strict=True)]
            assert np.allclose(mins,r['distance'],rtol=0,atol=1e-12)
            gap.append(math.log2(mins[1]/mins[0]))
            baseline=(a['trace'][0]-b['trace'][0])/iqr
            final=(a['trace'][-1,1]-b['trace'][-1,1])/iqr[1]
            assert np.allclose(baseline,r['delta_start']) and abs(final-baseline[1]-r['delta_change'])<1e-12
            checked.append(dict(embryo=u,mother=mother,delta_change=final-baseline[1],delta_later=final,delta_start=baseline))
            segs=[]
            for i in eligible:
                while i in parents and len(children[parents[i]])==1:
                    i=parents[i]
                segs.append((u,str(names[i])))
            pools.append((segs,len(hi),distances))
    gap=np.array(gap)
    sign=np.sign(gap)
    assert len(checked)==len(saved) and min(abs(gap))>1e-12
    estimate=fractionally_weighted_fit(checked,sign)
    assert abs(estimate-result['analyses']['primary']['adjusted_near_minus_far'])<1e-12
    assert abs(estimate-fractionally_weighted_fit(checked,sign,endpoint=True))<1e-12
    wins=sum(y['delta_change']*s>0 for y,s in zip(checked,sign,strict=True))
    assert wins==result['analyses']['primary']['wins']
    units=np.array([r['embryo'] for r in checked])
    for u,summary in result['by_movie'].items():
        local=[r for r in checked if r['embryo']==u]
        assert abs(fractionally_weighted_fit(local,sign[units==u])-summary['adjusted_near_minus_far'])<1e-12
    # Check every randomization by sorting priorities and projecting out baseline markers.
    keys={s:i for i,s in enumerate(sorted({s for segs,_,_ in pools for s in segs}))}
    priority=np.random.Generator(np.random.PCG64(SEED)).random((DRAWS,len(keys)))
    perm_sign=[]
    for segs,k,dist in pools:
        indices=np.argsort(priority[:,[keys[s] for s in segs]],axis=1)[:,:k]
        perm_sign.append(np.sign(dist[1][indices].min(axis=1)-dist[0][indices].min(axis=1)))
    ss=np.array(perm_sign)
    assert not np.any(ss==0) and result['spatial_null']['draws_with_distance_ties']==0
    wt=np.sqrt(np.array([1./sum(units==u) for u in units]))
    baseline=np.array([r['delta_start'] for r in checked])*wt[:,None]
    q,_=np.linalg.qr(baseline,mode='reduced')
    y=np.array([r['delta_change'] for r in checked])*wt
    ss=ss*wt[:,None]
    residual=ss-q@(q.T@ss)
    null=(residual.T@y)/(residual**2).sum(axis=0)
    old=np.load(REVIEW/'shuffled_effects.npy')
    error=float(np.max(abs(null-old)))
    assert error<1e-12 and (1+sum(null>=estimate))/(DRAWS+1)==result['spatial_null']['upper_tail']
    details=dict(status='passed',families=len(checked),raw_wins=int(wins),primary_adjusted_effect=estimate,
                 per_movie_fits_checked=len(set(units)),spatial_shuffles_checked=DRAWS,
                 max_shuffle_coefficient_difference=error,summary_sha256=sha(REVIEW/'summary.json'),
                 observations_sha256=sha(REVIEW/'paired_observations.json'))
    (REVIEW/'audit.json').write_text(json.dumps(details,indent=2)+'\n')
    print(json.dumps(details,indent=2))


if __name__=='__main__':
    audit()
