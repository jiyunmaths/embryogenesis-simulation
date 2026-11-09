"""Independent graph matching, least-squares and weighted-score reconstruction."""
from pathlib import Path
from collections import Counter
import hashlib,json,math
import numpy as np
BASE=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/saiz2016-stage-response')
RAW=BASE/'raw-division-v1';FORE=BASE/'division-forecast-baselines-v1';ROOT=BASE/'nondividing-forecast-control-v1'
MODELS=['constant','linear'];HOURS=['hour1','hour2','combined'];KINDS=['mae','bias']
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def avg(xs):return math.fsum(xs)/len(xs)
def pool(xs):return {k:{h:avg([x[k][h] for x in xs]) for h in HOURS} for k in KINDS}
def main():
    reg=json.loads((ROOT/'registration.json').read_text());result=json.loads((ROOT/'result.json').read_text());cfg=reg['config']
    for p,h in reg['source_hashes'].items():assert sha(p)==h
    for p,h in result['artifacts'].items():assert sha(p)==h
    assert set(result['opened_observation_arrays'])=={str(RAW/(n+'-observations.npz')) for n in cfg['development']}
    maxima=dict(predictions=0.,scores=0.);ncontrols=0;nforecasts=0;nvalues=0;reviewed=[]
    def check(x,y,kind='scores'):
        err=abs(float(x)-float(y));maxima[kind]=max(maxima[kind],err);assert err<=1e-12,(kind,err)
    def compare_score(a,b):
        for k in KINDS:
            for h in HOURS:check(a[k][h],b[k][h])
    for row in result['embryos']:
        name=row['embryo'];assert name in cfg['development']
        with np.load(RAW/(name+'-observations.npz'),allow_pickle=False) as z:o=dict(z)
        f=o['frame'];n=len(f);earlier={i:[] for i in range(n)};later={i:[] for i in range(n)}
        for a,b in o['edge_index']:
            a,b=sorted([int(a),int(b)],key=lambda i:f[i]);earlier[b].append(a);later[a].append(b)
        def chain(a):
            ids=[a]
            for _ in range(8):
                prev=earlier[ids[0]]
                if len(prev)!=1 or len(later[prev[0]])!=1:return None
                ids.insert(0,prev[0])
            for _ in range(8):
                nxt=later[ids[-1]]
                if len(nxt)!=1:return None
                ids.append(nxt[0])
            if not np.array_equal(f[ids],np.arange(f[a]-8,f[a]+9)) or o['quality'][ids].any():return None
            return ids
        target_events={e['mother_id']:e for e in json.loads((RAW/(name+'-events.json')).read_text())['events'] if e['primary_eligible']}
        target_forecasts={e['mother_id']:e for e in json.loads((FORE/(name+'-forecasts.json')).read_text())['events']}
        pairs=json.loads((ROOT/(name+'-pairs.json')).read_text())['pairs']
        assert {p['target']['mother_id'] for p in pairs}==set(target_events) and len(pairs)==len(target_events)
        summaries={m:[] for m in cfg['markers']+['joint']};reuse=Counter();nodes=set();rejects=Counter();total_pairs=0;unmatched=[]
        for pair in pairs:
            tid=pair['target']['mother_id'];e=target_events[tid];assert pair['target']==target_forecasts[tid]
            anchors=np.flatnonzero(f==e['mother_frame']);assert pair['anchor_nodes']==len(anchors)
            candidates={int(a):chain(int(a)) for a in anchors};candidates={a:c for a,c in candidates.items() if c is not None}
            assert len(candidates)==pair['structural_candidates']
            expected={};rejected=[]
            for a,c in candidates.items():
                lookup={int(f[i]):i for i in c};matches={};why={}
                for m in cfg['markers']:
                    s=e['markers'][m]
                    if s['reasons']:why[m]='target_marker_unavailable';continue
                    pre=[lookup[int(f[i])] for i in s['pre_observation_indices']]
                    post=[[[lookup[int(f[i])] for i in ids] for ids in d] for d in s['daughter_bin_indices']]
                    needed=set(pre)|{i for d in post for ids in d for i in ids}
                    if not all(math.isfinite(o[m][i]) for i in needed):why[m]='missing_requested_raw_value';continue
                    b=float(np.median(o[m][pre]))
                    if b<=0:why[m]='nonpositive_baseline';continue
                    matches[m]=(pre,post,b)
                if not {'Nanog','Gata6'}<=matches.keys():
                    rejected.append(dict(anchor_id=str(o['Name'][a]),marker_failures=why));rejects.update(why.values())
                else:expected[a]=(c,matches,why)
            assert rejected==pair['rejected_primary_pairs']
            controls=pair['controls'];assert len(controls)==len(expected) and {x['anchor_index'] for x in controls}==set(expected)
            if not controls:unmatched.append(tid)
            reconstructed_controls=[]
            for ctrl in controls:
                a=ctrl['anchor_index'];c,matches,why=expected[a];assert ctrl['window_indices']==c and ctrl['anchor_id']==o['Name'][a]
                assert ctrl['marker_failures']==why and set(ctrl['markers'])==set(matches)
                reuse[ctrl['anchor_id']]+=1;total_pairs+=1;ncontrols+=1;channel={}
                for m,(pre,post,b) in matches.items():
                    s=ctrl['markers'][m];assert s['pre_indices']==pre and s['target_indices']==post and s['baseline']==b and s['pre_samples']==len(pre)
                    nodes.update(i for d in post for ids in d for i in ids)
                    t=(f[pre]-e['mother_frame'])*.25;y=o[m][pre];coef=np.linalg.lstsq(np.column_stack([np.ones(len(t)),t]),y,rcond=None)[0]
                    channel[m]={}
                    for model,(intercept,slope) in [('constant',(b,0.)),('linear',coef)]:
                        v=s['models'][model];check(intercept,v['coefficients']['intercept'],'predictions');check(slope,v['coefficients']['slope'],'predictions')
                        mae=[[],[]];bias=[[],[]];negative=0;nforecasts+=1
                        for d in range(2):
                            for h in range(2):
                                ids=post[d][h];pred=[float(intercept+slope*(f[i]-e['mother_frame'])*.25) for i in ids]
                                assert len(pred)==len(v['predictions'][d][h])
                                for x,z in zip(pred,v['predictions'][d][h]):check(x,z,'predictions')
                                nvalues+=len(pred);negative+=sum(x<=0 for x in pred)
                                residual=[(x-float(o[m][i]))/b for x,i in zip(pred,ids)]
                                mae[h].append(avg(list(map(abs,residual))));bias[h].append(avg(residual))
                        score={k:dict(hour1=avg(x[0]),hour2=avg(x[1]),combined=(avg(x[0])+avg(x[1]))/2) for k,x in [('mae',mae),('bias',bias)]}
                        compare_score(score,v['scores']);assert negative==v['nonpositive_predictions'];channel[m][model]=score
                reconstructed_controls.append(channel)
            for marker in cfg['markers']+['joint']:
                if marker=='joint':
                    if not controls:continue
                    target={model:pool([pair['target']['markers'][m]['models'][model]['scores'] for m in ['Nanog','Gata6']]) for model in MODELS}
                    control={model:pool([pool([c[m][model] for m in ['Nanog','Gata6']]) for c in reconstructed_controls]) for model in MODELS}
                else:
                    usable=[c for c in reconstructed_controls if marker in c]
                    if not usable or marker not in pair['target']['markers']:continue
                    target={model:pair['target']['markers'][marker]['models'][model]['scores'] for model in MODELS}
                    control={model:pool([c[marker][model] for c in usable]) for model in MODELS}
                summaries[marker].append(dict(target=target,control=control))
        counts=row['counts'];assert counts['target_control_pairs']==total_pairs and counts['unmatched_target_ids']==unmatched
        assert counts['matched_targets']==len(pairs)-len(unmatched) and counts['unique_control_windows']==len(reuse)
        assert counts['reused_control_windows']==sum(v>1 for v in reuse.values()) and counts['maximum_window_reuse']==max(reuse.values(),default=0)
        assert counts['unique_scored_control_node_observations']==len(nodes) and counts['primary_rejection_reasons']==dict(rejects)
        reconstructed={}
        for marker,items in summaries.items():
            s=row['channels'][marker];assert s['matched_targets']==len(items)
            if not items:continue
            means={side:{model:pool([i[side][model] for i in items]) for model in MODELS} for side in ['target','control']}
            for side in means:
                for model in MODELS:compare_score(means[side][model],s['scores'][side][model])
            for h in HOURS:
                penalties={side:means[side]['linear']['mae'][h]-means[side]['constant']['mae'][h] for side in means}
                for side in means:check(penalties[side],s['linear_penalty'][side][h])
                check(penalties['target']-penalties['control'],s['excess_linear_penalty'][h])
            reconstructed[marker]=means
        reviewed.append(reconstructed)
    for marker,s in result['aggregate'].items():
        items=[x[marker] for x in reviewed if marker in x];assert s['embryos']==len(items)
        if not items:continue
        means={side:{model:pool([i[side][model] for i in items]) for model in MODELS} for side in ['target','control']}
        for side in means:
            for model in MODELS:compare_score(means[side][model],s['scores'][side][model])
        for h in HOURS:
            penalties={side:means[side]['linear']['mae'][h]-means[side]['constant']['mae'][h] for side in means}
            for side in means:check(penalties[side],s['linear_penalty'][side][h])
            check(penalties['target']-penalties['control'],s['excess_linear_penalty'][h])
    out=dict(status='pass',input_pins_verified=len(reg['source_hashes']),output_hashes_verified=len(result['artifacts']),
        target_events=201,target_control_pairs_reconstructed=ncontrols,channel_forecasts_reconstructed=nforecasts,
        predicted_values_reconstructed=nvalues,max_absolute_discrepancies=maxima,reserved_arrays_opened=False,
        scope='internal numerical and matching consistency; not causal validation',result_sha256=sha(ROOT/'result.json'),reviewer_sha256=sha(Path(__file__)))
    with (ROOT/'review.json').open('x') as fp:json.dump(out,fp,indent=2);fp.write('\n')
    print(json.dumps(out,indent=2))
if __name__=='__main__':main()
