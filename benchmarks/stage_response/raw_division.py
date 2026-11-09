"""Raw, local division responses with explicit censoring and embryo-level summaries."""
import hashlib
from collections import Counter
import numpy as np


def verify_split(config):
    records=config['recordings']
    files=[r['file'] for r in records.values()]
    if len(set(files))!=len(files):raise ValueError('Duplicate recording')
    if records['NG-6']['role']!='quarantine':raise ValueError('NG-6 provenance unresolved')
    for stride in [2,4]:
        ids=[k for k,v in records.items() if v['stride']==stride and v['role']!='quarantine']
        order=sorted(ids,key=lambda x:hashlib.sha256((config['split_salt']+x).encode()).hexdigest())
        for i,k in enumerate(order):
            if records[k]['role']!=('evaluation' if i==0 else 'development'):raise ValueError('Split differs from rule')


def topology(names,edges):
    names=np.asarray(names).astype(str)
    if len(set(names))!=len(names):raise ValueError('Duplicate node')
    frames=np.array([int(x.split('_')[0]) for x in names]);n=len(names)
    parents=np.full(n,-1,int);children=[[] for _ in range(n)];seen=set()
    e=np.asarray(edges)
    if e.ndim!=2 or e.shape[1]!=2 or e.dtype.kind not in 'iu':raise ValueError('Bad edge array')
    for a,b in e:
        a=int(a);b=int(b)
        if min(a,b)<0 or max(a,b)>=n:raise ValueError('Invalid endpoint')
        pair=tuple(sorted((a,b)))
        if pair in seen:raise ValueError('Duplicate edge')
        seen.add(pair)
        if frames[a]>frames[b]:a,b=b,a
        if frames[b]!=frames[a]+1 or parents[b]!=-1:raise ValueError('Nonconsecutive edge or multiple parents')
        parents[b]=a;children[a].append(b)
    if any(len(c)>2 for c in children):raise ValueError('More than two daughters')
    for c in children:c.sort(key=lambda i:names[i])
    return frames,parents,children


def segments(mother,parents,children):
    pre=[mother];i=mother
    while parents[i]>=0 and len(children[parents[i]])==1:
        i=int(parents[i]);pre.append(i)
    pre.reverse();post=[]
    for daughter in children[mother]:
        seg=[daughter];i=daughter
        while len(children[i])==1:
            i=children[i][0];seg.append(i)
        post.append(seg)
    return pre,post


def marker_response(raw,pre,bins,minimum_pre=2):
    raw=np.asarray(raw);p=[i for i in pre if np.isfinite(raw[i])]
    q=[[[i for i in ids if np.isfinite(raw[i])] for ids in daughter] for daughter in bins]
    reasons=[]
    if len(p)<minimum_pre:reasons.append('insufficient_mother_samples')
    baseline=float(np.median(raw[p])) if len(p)>=minimum_pre else None
    if baseline is not None and baseline<=0:reasons.append('nonpositive_baseline')
    if any(not ids for daughter in q for ids in daughter):reasons.append('missing_daughter_bin')
    out=dict(pre_observation_indices=p,daughter_bin_indices=q,baseline=baseline,reasons=reasons)
    if not reasons:
        means=[[float(np.mean((raw[ids]-baseline)/baseline)) for ids in d] for d in q]
        early=float(np.mean([d[0] for d in means]));late=float(np.mean([d[1] for d in means]))
        out['metrics']=dict(early=early,late=late,late_minus_early=late-early)
    return out


def analyze(names,edges,raw,config,quality_intervals):
    frames,parents,children=topology(names,edges);events=[];references=Counter()
    before=config['pre_frames'];after=config['post_frames'];width=config['bin_frames']
    for m in sorted((i for i,c in enumerate(children) if len(c)==2),key=lambda i:(frames[i],str(names[i]))):
        f=int(frames[m]);pre,post=segments(m,parents,children);reasons=[]
        if frames[pre[0]]>f-before:reasons.append('incomplete_mother_window')
        if any(frames[d[-1]]<f+after for d in post):reasons.append('incomplete_daughter_window')
        if any(f-before<=hi and f+after>=lo for lo,hi in quality_intervals):reasons.append('quality_window_intersection')
        p=[i for i in pre if f-before<=frames[i]<=f]
        windows=[[[i for i in d if f<frames[i]<=f+width],[i for i in d if f+width<frames[i]<=f+after]] for d in post]
        markers={k:marker_response(raw[k],p,windows,config['minimum_pre_samples']) for k in config['markers']}
        eligible=not reasons and all(not markers[k]['reasons'] for k in config['primary_markers'])
        used={i for z in markers.values() for i in z['pre_observation_indices']}
        used.update(i for z in markers.values() for d in z['daughter_bin_indices'] for ids in d for i in ids)
        references.update(used)
        events.append(dict(mother_id=str(names[m]),mother_index=int(m),mother_frame=f,
            daughter_ids=[str(names[i]) for i in children[m]],
            division_interval_frames=[f,int(frames[children[m][0]])],
            mother_segment_indices=pre,daughter_segment_indices=post,
            common_exclusions=reasons,markers=markers,primary_eligible=bool(eligible)))
    summaries={}
    for k in config['markers']:
        valid=[e['markers'][k]['metrics'] for e in events if e['primary_eligible'] and not e['markers'][k]['reasons']]
        summaries[k]=dict(events=len(valid),median={metric:float(np.median([v[metric] for v in valid])) if valid else None
            for metric in ['early','late','late_minus_early']})
    return dict(events=events,summary=dict(divisions=len(events),primary_eligible=sum(e['primary_eligible'] for e in events),
        exclusions=dict(Counter(r for e in events for r in e['common_exclusions'])),markers=summaries,
        unique_referenced_nodes=len(references),nodes_reused_between_events=sum(v>1 for v in references.values()),
        maximum_event_reuse=max(references.values(),default=0)))
