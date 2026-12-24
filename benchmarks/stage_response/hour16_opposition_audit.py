"""Reconstruct the cohort, thresholds and scored windows by walking native edges backward."""
from collections import Counter, defaultdict

import numpy as np

from benchmarks.stage_response import hour16_opposition as study


def relative(x, center):
    if not np.isfinite(x).all():
        return '?'
    if x[0]>center[0] and x[1]<center[1]:
        return 'N'
    if x[0]<center[0] and x[1]>center[1]:
        return 'G'
    return 'other'


def absolute(x, anchors):
    if anchors is None or not np.isfinite(x).all():
        return '?'
    epi, pe = anchors
    low = np.array([pe[0],epi[1]])
    high = np.array([epi[0],pe[1]])
    v = (x-low)/(high-low)
    if v[0]>=.6 and v[1]<=.4:
        return 'N'
    if v[1]>=.6 and v[0]<=.4:
        return 'G'
    if np.all(v>=.6):
        return 'both_high'
    if np.all(v<=.4):
        return 'both_low'
    return 'intermediate'


def test_synthetic():
    test = study.outcomes({h:'N' for h in range(17,26)}, {}, 'N',25,'EPI-2')
    assert test['joint'] and test['immediate'] and test['first_run']==[17,21]
    assert test['late_relative'] is None
    assert study.window({21:'G'},range(21,26),'N') is False
    assert study.window({21:'N'},range(21,26),'N') is None
    assert study.direction([.5,.3],np.array([.5,.5]))=='other'
    assert study.direction([.4,.6],np.array([.5,.5]))=='G'
    assert study.outcomes({}, {}, 'N',19,None)['joint'] is None


def audit(unit, result):
    reader = study.reader
    spec = reader.read(reader.CONFIG)['recordings'][unit]
    with np.load(reader.raw_path(spec)) as d:
        names = d['Name'].tolist()
        xy = np.column_stack([d['Nanog_raw'],d['Gata6_raw']])
        edges = d['edge_index']
    fs = [int(n.split('_')[0]) for n in names]
    start = min(f for f,n in Counter(fs).items() if n>=32)
    while start%spec['stride']:
        start += 1
    cutoff = start+64
    stop = max(fs)
    assert start==result['entry_frame'] and stop==result['final_frame'] and not spec['quality_intervals']
    parent, degree = {}, Counter()
    for i,j in edges:
        if fs[i]>fs[j]:
            i,j = j,i
        assert fs[i]+1==fs[j] and j not in parent
        parent[j] = i
        degree[i] += 1
    ids, labels = reader.annotation(spec)
    ids = set(ids)
    ends = [i for i in range(len(names)) if degree[i]==0]
    roots, paths = {}, defaultdict(list)
    for end in ends:
        p = [end]
        while fs[p[-1]]>start and p[-1] in parent:
            p.append(parent[p[-1]])
        if fs[p[-1]]!=start:
            continue
        roots[end] = names[p[-1]]
        by_frame = {fs[j]:j for j in p}
        if cutoff in by_frame:
            w = 1.
            for j in p:
                if cutoff<=fs[j]<fs[end]:
                    w /= degree[j]
            paths[by_frame[cutoff]].append((end,w,by_frame))
    eligible = {k:ps for k,ps in paths.items() if all(names[e] in ids for e,_,_ in ps)}
    inv = {r['cell']:r for r in result['cells']}
    assert set(inv)=={names[j] for j in eligible}
    baseline = {}
    for k in eligible:
        j = k
        vals = []
        while fs[j]>cutoff-8:
            if np.isfinite(xy[j]).all():
                vals.append(xy[j])
            if j not in parent or degree[parent[j]]>1:
                break
            j = parent[j]
        r = inv[names[k]]
        assert r['paired_readings']==len(vals)
        if len(vals)>=2:
            baseline[k] = np.mean(vals,axis=0)
            np.testing.assert_allclose(r['raw'],baseline[k],rtol=0,atol=1e-12)
        else:
            assert r['raw'] is None
    centers = np.median(list(baseline.values()),axis=0) if baseline else None
    anchors = {}
    for founder, fold in result['folds'].items():
        train = [(j,labels[names[j]]) for j in roots if roots[j]!=founder and names[j] in labels and np.isfinite(xy[j]).all()]
        ref = [[j for j,lab in train if lab.startswith(side)] for side in ('EPI','PE')]
        assert {names[j] for j in ref[0]}==set(fold['training_nodes']['EPI'])
        assert {names[j] for j in ref[1]}==set(fold['training_nodes']['PE'])
        anchors[founder] = None
        if min(map(len,ref))>=3:
            epi,pe = [np.median(xy[js],axis=0) for js in ref]
            if epi[0]>pe[0] and pe[1]>epi[1]:
                anchors[founder] = epi,pe
        assert (anchors[founder] is None)==(fold['bounds'] is None)
    hourly = defaultdict(set)
    for ps in eligible.values():
        for _,_,frames in ps:
            for f,j in frames.items():
                if f>cutoff and f<stop and (f-cutoff)%4==0 and np.isfinite(xy[j]).all():
                    hourly[(f-start)//4].add(j)
    med = {h:np.median(xy[sorted(indices)],axis=0) for h,indices in hourly.items()}
    scored = {(r['cell'],r['endpoint']):r for r in result['paths']}
    count = hours_checked = 0
    for k,ps in eligible.items():
        side = relative(baseline[k],centers) if k in baseline else '?'
        assert side==inv[names[k]]['direction']
        if side not in ('N','G'):
            continue
        assert sum(w for _,w,_ in ps)==1
        for end, w, fs_to_node in ps:
            r = scored[names[k],names[end]]
            assert (w,roots[end],labels.get(names[end]))==(r['weight'],r['founder'],r['terminal_label'])
            n_hours = list(range(17,(stop-start-1)//4+1))
            fc,rc = [],[]
            for h in n_hours:
                j = fs_to_node.get(start+4*h)
                x = xy[j] if j is not None else np.full(2,np.nan)
                fc.append(absolute(x,anchors[roots[end]]))
                rc.append(relative(x,med.get(h)) if h in med else '?')
                assert fc[-1]==r['absolute_calls'].get(str(h),'?')
                assert rc[-1]==r['relative_calls'].get(str(h),'?')
                hours_checked += 1
            def verdict(seq, expected, n):
                if len(seq)<n:
                    return None
                if any(v!=expected and v!='?' for v in seq):
                    return False
                return None if '?' in seq else True
            matches = [verdict(fc[a:a+5],side,5) for a in range(len(fc)-4)]
            first_run = next(([h,h+4] for h,v in zip(n_hours,matches) if v),None)
            late = verdict(fc[-5:],side,5)
            terminal = labels.get(names[end])
            term = None if terminal is None else (terminal.startswith('EPI') if side=='N' else terminal=='PE')
            joint = False if late is False or term is False else True if late and term else None
            assert (r['late'],r['joint'],r['first_run'],r['late_relative'],r['terminal_match'])==(
                    late,joint,first_run,verdict(rc[-5:],side,5),term)
            count += 1
    assert count==len(scored)
    return dict(eligible_cells=len(eligible), descendant_paths=count, hourly_pair_checks=hours_checked,
                checked_folds=len(anchors), status='passed')


if __name__=='__main__':
    test_synthetic()
    study.verify()
    result = study.reader.read(study.REVIEW/'result.json')
    assert result['registration_sha256']==study.lineage.sha(study.PIN)
    study.lineage.write_new(study.REVIEW/'audit.json',dict(result_sha256=study.lineage.sha(study.REVIEW/'result.json'),
          movies={unit:audit(unit,result['movies'][unit]) for unit in study.UNITS}))
