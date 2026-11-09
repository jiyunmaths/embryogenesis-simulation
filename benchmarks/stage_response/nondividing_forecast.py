"""Same-time uninterrupted controls with target-matched native sampling."""
import numpy as np
from raw_division import topology
from division_forecast import forecast_event,mean_scores


def uninterrupted(anchor,frames,parents,children,quality,half=8):
    chain=[int(anchor)]
    for _ in range(half):
        p=int(parents[chain[0]])
        if p<0 or len(children[p])!=1 or frames[chain[0]]-frames[p]!=1:return None
        chain.insert(0,p)
    i=int(anchor)
    for _ in range(half):
        if len(children[i])!=1:return None
        j=children[i][0]
        if frames[j]-frames[i]!=1:return None
        chain.append(j);i=j
    if np.any(quality[chain]):return None
    return chain


def match_marker(obs,target,marker,chain):
    source=target['markers'][marker]
    if source['reasons']:return None,'target_marker_unavailable'
    by_frame={int(obs['frame'][i]):int(i) for i in chain}
    pre=[by_frame[int(obs['frame'][i])] for i in source['pre_observation_indices']]
    bins=[[[by_frame[int(obs['frame'][i])] for i in ids] for ids in d] for d in source['daughter_bin_indices']]
    needed=set(pre);needed.update(i for d in bins for ids in d for i in ids)
    if not np.isfinite(obs[marker][list(needed)]).all():return None,'missing_requested_raw_value'
    baseline=float(np.median(obs[marker][pre]))
    if baseline<=0:return None,'nonpositive_baseline'
    return dict(reasons=[],baseline=baseline,pre_observation_indices=pre,daughter_bin_indices=bins),None


def control_pair(obs,target,chain,anchor,markers):
    matches={};failures={}
    for marker in markers:
        match,error=match_marker(obs,target,marker,chain)
        if error:failures[marker]=error
        else:matches[marker]=match
    if not {'Nanog','Gata6'}<=matches.keys():return None,failures
    event=dict(primary_eligible=True,mother_frame=target['mother_frame'],markers=matches)
    forecasts={m:forecast_event(obs,event,m) for m in matches}
    return dict(anchor_id=str(obs['Name'][anchor]),anchor_index=int(anchor),window_indices=chain,
        marker_failures=failures,markers=forecasts),None


def summarize(pairs,markers):
    out={}
    for marker in markers+['joint']:
        rows=[]
        for pair in pairs:
            target=pair['target'];controls=pair['controls']
            if marker=='joint':
                if not controls:continue
                t={model:mean_scores([target['markers'][m]['models'][model]['scores'] for m in ['Nanog','Gata6']]) for model in ['constant','linear']}
                c={model:mean_scores([mean_scores([x['markers'][m]['models'][model]['scores'] for m in ['Nanog','Gata6']]) for x in controls]) for model in ['constant','linear']}
            else:
                usable=[x for x in controls if marker in x['markers']]
                if marker not in target['markers'] or not usable:continue
                t={model:target['markers'][marker]['models'][model]['scores'] for model in ['constant','linear']}
                c={model:mean_scores([x['markers'][marker]['models'][model]['scores'] for x in usable]) for model in ['constant','linear']}
            rows.append(dict(target=t,control=c))
        if not rows:
            out[marker]=dict(matched_targets=0);continue
        means={side:{model:mean_scores([r[side][model] for r in rows]) for model in ['constant','linear']} for side in ['target','control']}
        penalties={side:{h:means[side]['linear']['mae'][h]-means[side]['constant']['mae'][h] for h in ['hour1','hour2','combined']} for side in means}
        excess={h:penalties['target'][h]-penalties['control'][h] for h in penalties['target']}
        out[marker]=dict(matched_targets=len(rows),scores=means,linear_penalty=penalties,excess_linear_penalty=excess)
    return out
