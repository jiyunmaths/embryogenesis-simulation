"""Rebuild the comparison from native movie nodes and an independent pair enumeration."""
import json
from collections import Counter, defaultdict
from itertools import combinations
from statistics import mean

import numpy as np

from benchmarks.stage_response.double_positive_formation import MOVIES, ROOT, sha
from benchmarks.stage_response.sister_marker_order import REVIEW


def native_tracks(unit, spec, reference):
    folder = MOVIES/'live-reporter-python-reader-v1/extraction-v2'
    path = folder/'plain'/spec['file']
    assert sha(path) == json.loads((folder/'result.json').read_text())['artifacts'][str(path)]
    with np.load(path) as data:
        names, edges = data['Name'], data['edge_index']
        values = np.stack((data['Nanog_raw'],data['Gata6_raw']),axis=-1)
    frames = np.array([int(s.split('_')[0]) for s in names])
    parent, children = {}, defaultdict(list)
    for n,m in edges:
        n,m = sorted((int(n),int(m)),key=lambda i:frames[i])
        assert frames[m]==frames[n]+1 and m not in parent
        parent[m] = n
        children[n].append(m)
    entry = min(t for t,c in Counter(frames).items() if c>=32)
    while entry % spec['stride']:
        entry += 1
    assert entry == reference['entry_frame']
    flagged = {t for a,b in spec['quality_intervals'] for t in range(a,b+1)}
    baseline = (frames==entry) & np.isfinite(values).all(axis=1)
    if entry in flagged:
        assert not reference['complete_pairs']
        return [], None
    q1,q3 = np.percentile(values[baseline],(25,75),axis=0)
    assert np.allclose(q3-q1, reference['entry_iqr_N_G'], rtol=0, atol=1e-12)
    # Walk backwards from each single-cell segment's final node and record its
    # birth. Use the mother's path back to the landmark to establish eligibility.
    segments = {}
    for end in range(len(names)):
        if len(children[end])==1:
            continue
        seg = [end]
        while seg[-1] in parent and len(children[parent[seg[-1]]])==1:
            seg.append(parent[seg[-1]])
        segments[seg[-1]] = seg[::-1]
    by_mother = defaultdict(list)
    for born, seg in segments.items():
        if born not in parent or frames[born]<=entry:
            continue
        mother = parent[born]
        i = mother
        while frames[i]>entry and i in parent and len(children[parent[i]])==1:
            i = parent[i]
        if frames[i]!=entry or not baseline[i]:
            continue
        root = i
        while root in parent:
            root = parent[root]
        first = int(frames[born])
        while (first-entry)%4:
            first += 1
        if frames[seg[-1]]<first+32 or any(entry<=t<=first+32 for t in flagged):
            continue
        valid_mother = True
        k = mother
        while frames[k]>=entry:
            if (frames[k]-entry)%4==0 and not np.isfinite(values[k]).all():
                valid_mother = False
            if k==i:
                break
            k=parent[k]
        if not valid_mother:
            continue
        samples=[k for k in seg if first<=frames[k]<=first+32 and (frames[k]-entry)%4==0]
        if len(samples)!=9 or not np.isfinite(values[samples]).all():
            continue
        by_mother[names[i]].append(dict(mother=names[i], root=names[root], name=names[born],
                                        birth=int(frames[born]),start=first,trace=values[samples],
                                        nodes=list(names[samples])))
    complete = [d for ds in by_mother.values() if len(ds)==2 for d in ds]
    assert len(complete)==2*reference['complete_pairs']
    return complete, q3-q1


def compare_trace(a,b,delta):
    # Difference inequalities are checked one channel and one time at a time.
    codes=[]
    for (n,g),(other_n,other_g) in zip(a,b,strict=True):
        if n-other_n>delta[0] and other_g-g>delta[1]:
            codes.append('+')
        elif other_n-n>delta[0] and g-other_g>delta[1]:
            codes.append('-')
        else:
            codes.append('.')
    return ''.join(codes)


def event(code,terminal):
    starts=(4,) if terminal else range(5)
    return any(all(code[j]==sign for j in range(i,i+5)) for sign in '+-' for i in starts)


def main():
    results=json.loads((REVIEW/'summary.json').read_text())
    primary_pairs=json.loads((REVIEW/'pair_orderings.json').read_text())
    families=json.loads((REVIEW/'families.json').read_text())
    cfg=json.loads((ROOT/'benchmarks/stage_response/raw_division_config.json').read_text())
    checked = Counter()
    largest_error = 0.
    for u,spec in cfg['recordings'].items():
        if spec['role']!='development':
            continue
        tracks,iqr=native_tracks(u,spec,results['movie_flow'][u])
        if not tracks:
            continue
        recorded_nodes = {daughter:nodes for f in families[u] for daughter,nodes in zip(f['daughters'],f['sampled_nodes'],strict=True)}
        assert {t['name']:t['nodes'] for t in tracks}==recorded_nodes
        icm = {f['mother'] for f in families[u] if f['final_icm_subtree']}
        raw_scores={(r['daughter_a'],r['daughter_b']):r['signs'] for r in primary_pairs[u]['controls']}
        actual_controls={}
        for label,detail in results['analyses'].items():
            controls=defaultdict(list)
            true={}
            count=successes=0
            margin=iqr*(float(label.split('_')[1]) if label.startswith('margin_') else 0)
            for a,b in combinations(tracks,2):
                am,bm=a['mother'],b['mother']
                if label=='eventual_icm' and not {am,bm}<=icm:
                    continue
                if am!=bm and (a['root']==b['root'] or abs(a['birth']-b['birth'])>4 or
                               (label=='same_frame' and a['start']!=b['start'])):
                    continue
                code=compare_trace(a['trace'],b['trace'],margin)
                ok=event(code,label=='endpoint')
                if am==bm:
                    assert am not in true
                    true[am]=ok
                else:
                    count+=1
                    successes+=ok
                    controls[am].append(ok)
                    controls[bm].append(ok)
                    if label=='primary':
                        key=(a['name'],b['name'])
                        if key not in raw_scores:
                            key=key[::-1]
                            code=code.translate(str.maketrans('+-','-+'))
                        actual_controls[key]=code
            report=detail['units'][u]
            assert (report['matched'],report['control_pairs'],report['control_positive'],report['true_positive'])==(
                    len(controls),count,successes,sum(true[k] for k in controls))
            if controls:
                error=abs(mean(mean(values) for values in controls.values())-report['control'])
                assert error<1e-14
                largest_error=max(largest_error,error)
            checked[label]+=count
        assert actual_controls==raw_scores
    audit=dict(status='passed',native_daughter_paths=sum(2*len(fs) for fs in families.values()),
               controls_checked_by_analysis=dict(checked),largest_control_rate_difference=largest_error,
               protocol_sha256=results['protocol_sha256'],summary_sha256=sha(REVIEW/'summary.json'))
    (REVIEW/'audit.json').write_text(json.dumps(audit,indent=2)+'\n')
    print(json.dumps(audit,indent=2))


if __name__=='__main__':
    main()
