"""Recount NG-2 calls backward from original graph edges and fluorescence."""
import math
from collections import Counter
from statistics import mean, median

import numpy as np

from benchmarks.stage_response import lineage_heldout_persistence as study


def audit():
    result = study.prior.read(study.REVIEW/'result.json')
    entry, final = result['entry_frame'],result['final_frame']
    spec = study.prior.read(study.prior.CONFIG)['recordings'][study.UNIT]
    _,labels = study.prior.annotation(spec)
    with np.load(study.prior.raw_path(spec)) as z:
        names = z['Name'].tolist()
        x = dict(zip(names, zip(z['Nanog_raw'],z['Gata6_raw']),strict=True))
        edges = z['edge_index']
    frames = {n:int(n.split('_')[0]) for n in names}
    parent,deg = {},Counter()
    for a,b in edges:
        p,q = sorted((names[a],names[b]),key=frames.get)
        assert q not in parent and frames[q]==frames[p]+1
        parent[q]=p
        deg[p]+=1
    paths={}
    for leaf in names:
        if deg[leaf] or frames[leaf]<entry:
            continue
        path,weight={},1.
        n=leaf
        while frames[n]>=entry:
            path[frames[n]]=n
            if frames[n]==entry or n not in parent:
                break
            n=parent[n]
            weight/=deg[n]
        if entry in path:
            paths[leaf]=(n,path,weight)
    def pair(nodes,minimum):
        rows=[x[n] for n in nodes if n is not None and all(math.isfinite(v) for v in x[n])]
        return tuple(mean(col) for col in zip(*rows)) if len(rows)>=minimum else None

    checks=Counter()
    for mode,data in result['modes'].items():
        observations={}
        for n in labels.keys() & paths.keys():
            if mode=='terminal_frame':
                observations[n]=pair([n],1)
            else:
                chain=[n]
                while chain[-1] in parent and frames[parent[chain[-1]]]>final-8 and deg[parent[chain[-1]]]==1:
                    chain.append(parent[chain[-1]])
                observations[n]=pair(chain,2)
        for founder,fold in data['folds'].items():
            groups={lab:sorted(k for k,xy in observations.items() if xy is not None and
                     labels[k].startswith(lab) and paths[k][0]!=founder) for lab in ('EPI','PE')}
            assert groups==fold['training_nodes']
            if min(map(len,groups.values()))<3:
                assert fold['bounds'] is None
                continue
            e,g = [[median(observations[k][j] for k in groups[lab]) for j in range(2)] for lab in ('EPI','PE')]
            lo,hi=[g[0],e[1]],[e[0],g[1]]
            if min(h-l for l,h in zip(lo,hi))<=0:
                assert fold['bounds'] is None
                continue
            np.testing.assert_allclose(fold['bounds'],[lo,hi],atol=1e-12,rtol=0)
            checks['reference_folds']+=1
        def classify(xy, f):
            bounds=data['folds'][f]['bounds']
            if xy is None or bounds is None:
                return '?'
            lo,hi=bounds
            low=[v <= l+.4*(h-l) for v,l,h in zip(xy,lo,hi)]
            high=[v >= l+.6*(h-l) for v,l,h in zip(xy,lo,hi)]
            if high[0] and low[1]: return 'N'
            if low[0] and high[1]: return 'G'
            if all(high): return 'both_high'
            if all(low): return 'both_low'
            return 'intermediate'
        for r in data['reference_nuclei']:
            assert classify(observations[r['node']],r['root'])==r['heldout_profile']
            checks['terminal_calls']+=1
        enrolled_leaves={k for k,(f,_,_) in paths.items() if f in result['cohort']}
        for h,obs in data['landmarks'].items():
            hour=int(h)
            assert {r['end_node'] for r in obs['rows']}==enrolled_leaves
            counter=Counter()
            for r in obs['rows']:
                leaf=r['end_node']
                founder,path,w=paths[leaf]
                assert r['founder']==founder and r['weight']==w
                def at(hours,minimum):
                    return classify(pair([path.get(entry+4*t) for t in hours],minimum),founder)
                before=at(range(3),2)
                end=at(range(hour-2,hour+1),2)
                enrolled=before in ('both_high','both_low','intermediate') and end in ('N','G') and entry+4*hour in path
                assert before==r['entry_profile'] and end==r['mean_landmark'] and enrolled==r['enrolled']
                assert at([hour],1)==r['actual_landmark']
                calls={t:at([t],1) for t in range(hour+1,hour+5)}
                assert {str(k):v for k,v in calls.items()}==r['calls']
                checks['branch_windows']+=1
                if enrolled:
                    bad=[t for t,c in calls.items() if c not in ('?',end)]
                    status='interrupted' if bad else ('censored' if '?' in calls.values() else 'persistent')
                    assert r['outcome']==status and r['first_contrary_hour']==(min(bad) if bad else None)
                    counter[status]+=w
            for state in study.OUTCOMES:
                assert obs['primary']['all'][state]==counter[state]
    return dict(verified=True, counts=dict(checks), result_sha256=study.sha(study.REVIEW/'result.json'))


if __name__=='__main__':
    study.write_new(study.REVIEW/'audit.json',audit())
