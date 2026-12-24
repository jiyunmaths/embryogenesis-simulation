"""Check movie predictions from native lineage edges, direct rank counts and pairwise fate ordering."""
from collections import Counter, defaultdict
import math

import numpy as np

from benchmarks.stage_response import four_hour_marker_prediction as study


def compare_number(a,b):
    if a is None or b is None:
        assert a is None and b is None
    else:
        assert abs(a-b)<1e-11, (a,b)


def direct_reference(samples):
    if not samples:
        return {}
    cohort = np.array(list(samples.values()))
    med = np.median(cohort,axis=0)
    estimates = {}
    for key,x in samples.items():
        p = (np.count_nonzero(cohort<x,axis=0)+.5*np.count_nonzero(cohort==x,axis=0))/len(cohort)
        d = x-med
        side = 'N' if d[0]>0>d[1] else 'G' if d[1]>0>d[0] else 'other'
        estimates[key] = ((p[0]+1-p[1])/2,side)
    return estimates


def check_performance(rows, key, saved):
    if not rows:
        assert all(saved[k] is None for k in ('accuracy','brier','auc'))
        return
    def win(a,b):
        a,b = round(float(a),12),round(float(b),12)
        return 1 if a>b else 0 if a<b else .5
    w = sum(r['w'] for r in rows)
    accuracy = sum(r['w']*win(r[key],.5) if r['y'] else r['w']*win(.5,r[key]) for r in rows)/w
    brier = sum(r['w']*(r[key]-r['y'])**2 for r in rows)/w
    pos,neg = [[r for r in rows if r['y']==y] for y in (1,0)]
    auc = sum(a['w']*b['w']*win(a[key],b[key]) for a in pos for b in neg)/(
          sum(r['w'] for r in pos)*sum(r['w'] for r in neg)) if pos and neg else None
    for v,k in [(accuracy,'accuracy'),(brier,'brier'),(auc,'auc')]:
        compare_number(v,saved[k])


def audit_movie(unit, scored):
    reader = study.reader
    spec = reader.read(reader.CONFIG)['recordings'][unit]
    ids,labels = reader.annotation(spec)
    with np.load(reader.raw_path(spec)) as data:
        names = data['Name'].tolist()
        x = np.column_stack([data['Nanog_raw'],data['Gata6_raw']])
        edges = data['edge_index']
    assert not spec['quality_intervals']
    f = [int(n.split('_')[0]) for n in names]
    entry = min(k for k,v in Counter(f).items() if v>=32)
    entry += (-entry)%spec['stride']
    assert entry==scored['entry_frame']
    t = entry+64
    parents, degree = {}, Counter()
    for i,j in edges:
        if f[j]<f[i]:
            i,j = j,i
        assert j not in parents and f[j]==f[i]+1
        parents[j] = i
        degree[i] += 1
    by_cell = defaultdict(list)
    for end in range(len(names)):
        if degree[end] or f[end]<t:
            continue
        anc = {f[end]:end}
        j = end
        while j in parents and f[j]>entry:
            j = parents[j]
            anc[f[j]] = j
        if entry in anc:
            by_cell[anc[t]].append((end,anc))
    by_cell = {i:paths for i,paths in by_cell.items() if all(names[j] in ids for j,_ in paths)}
    baselines = {}
    for i in by_cell:
        vals,j = [],i
        while f[j]>t-8:
            if np.isfinite(x[j]).all():
                vals.append(x[j])
            if j not in parents or degree[parents[j]]!=1:
                break
            j = parents[j]
        if len(vals)>=2:
            baselines[i] = np.mean(vals,axis=0)
    base = direct_reference(baselines)
    hourly = {}
    for h in range(16,21):
        frame = entry+4*h
        unique = {path[frame] for paths in by_cell.values() for _,path in paths if frame in path}
        hourly[h] = direct_reference({j:x[j] for j in unique if np.isfinite(x[j]).all()})
    saved = {(r['cell'],r['endpoint']):r for r in scored['rows']}
    rec = []
    for i,paths in by_cell.items():
        for end,anc in paths:
            r = saved[names[i],names[end]]
            w = math.prod(1/degree[k] for frame,k in anc.items() if t<=frame<f[end])
            assert (r['weight'],r['founder'])==(w,names[anc[entry]])
            pre,side = base.get(i,(None,'?'))
            label = labels.get(names[end])
            y = 0 if label=='PE' else 1 if label and label.startswith('EPI') else None
            assert (r['target'],r['side'],r['label'])==(y,side,label)
            vals, calls = {},[]
            for h in range(16,21):
                j = anc.get(entry+4*h)
                if j not in hourly[h]:
                    assert str(h) not in r['readings']
                    continue
                vals[h],d = hourly[h][j]
                saved_reading = r['readings'][str(h)]
                compare_number(saved_reading['score'],vals[h])
                assert (saved_reading['node'],saved_reading['direction'])==(names[j],d)
                if h>16:
                    calls.append(d)
            complete = len(calls)==4
            strict = 1. if calls==['N']*4 else 0. if calls==['G']*4 else None
            four = np.mean([vals[h] for h in (17,18,19,20)]) if complete else None
            joint = (pre+4*four)/5 if pre is not None and complete else None
            row = dict(w=w,y=y,side=side,snapshot=pre,four_hours=four,hour20=vals.get(20),strict=strict,
                       including_snapshot=joint,single16=vals.get(16))
            for key in (*study.SCORES,'strict','single16'):
                compare_number(row[key],r[key])
            assert (r['exclusion'] is None)==(y is not None and pre is not None and complete)
            rec.append(row)
    assert len(rec)==len(saved)
    for key in ('primary','all_measured'):
        rs = [r for r in rec if None not in (r['y'],r['snapshot'],r['four_hours']) and
              (key=='all_measured' or r['side'] in ('N','G'))]
        group = scored[key]
        assert (len(rs),sum(r['w'] for r in rs))==(group['paired']['paths'],group['paired']['weight'])
        for s in study.SCORES:
            check_performance(rs,s,group['metrics'][s])
        for field,methods in [('strict',['strict','snapshot']),('literal_single_frame',['single16','four_hours','hour20'])]:
            subset = [r for r in rs if r[methods[0]] is not None]
            for method in methods:
                check_performance(subset,method,group[field]['metrics'][method])
    return dict(native_endpoints_checked=len(rec),hourly_reference_sizes={str(h):len(v) for h,v in hourly.items()},
                paired_forecasts_and_controls_verified=True)


def synthetic():
    sample = {1:[2,0],2:[1,1],3:[1,1]}
    ref = study.score_peers(sample)
    direct = direct_reference({k:np.array(v) for k,v in sample.items()})
    for k,r in ref.items():
        compare_number(r['score'],direct[k][0])
        assert r['direction']==direct[k][1]
    rows = [dict(weight=.5,target=0,snapshot=.5),dict(weight=.5,target=1,snapshot=.5)]
    stats = study.performance(rows,'snapshot')
    assert (stats['accuracy'],stats['brier'],stats['auc'])==(.5,.25,.5)
    assert study.performance(rows[:1],'snapshot')['auc'] is None


if __name__=='__main__':
    synthetic()
    study.verify()
    p = study.REVIEW/'result.json'
    result = study.reader.read(p)
    assert result['registration_sha256']==study.lineage.sha(study.PIN)
    study.lineage.write_new(study.REVIEW/'audit.json',dict(result_sha256=study.lineage.sha(p),
               movies={k:audit_movie(k,m) for k,m in result['movies'].items()}))
