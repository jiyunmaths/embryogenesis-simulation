"""Independent reconstruction of every development event and eligibility gate."""
from pathlib import Path
from collections import Counter
import hashlib,json,math
import numpy as np
BASE=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/saiz2016-stage-response')
ROOT=BASE/'raw-division-v1';INPUT=BASE/'live-reporter-python-reader-v1/extraction-v2'
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def main():
    reg=json.loads((ROOT/'registration.json').read_text());result=json.loads((ROOT/'result.json').read_text());cfg=reg['config']
    for p,h in reg['source_hashes'].items():assert sha(p)==h
    for p,h in result['artifacts'].items():assert sha(p)==h
    allowed={str(INPUT/'plain'/v['file']) for v in cfg['recordings'].values() if v['role']=='development'}
    assert set(result['opened_npz_files'])==allowed and len(allowed)==4
    summaries=[];error=0.;checked=0;primary=0;raw_nodes=0
    for saved in result['embryos']:
        name=saved['embryo'];settings=cfg['recordings'][name];assert settings['role']=='development'
        with np.load(ROOT/(name+'-observations.npz'),allow_pickle=False) as z:d=dict(z)
        with np.load(INPUT/'plain'/settings['file'],allow_pickle=False) as z:
            assert np.array_equal(d['Name'],z['Name']) and np.array_equal(d['edge_index'],z['edge_index'])
            for m in cfg['markers']:assert np.array_equal(d[m],z[m+'_raw'],equal_nan=True)
        n=len(d['Name']);raw_nodes+=n;assert len(set(d['Name']))==n
        f=d['frame'];assert np.array_equal(f,np.array([int(x.split('_')[0]) for x in d['Name']]))
        quality=np.array([any(lo<=x<=hi for lo,hi in settings['quality_intervals']) for x in f])
        assert np.array_equal(quality,d['quality'])
        upstream={};downstream={i:[] for i in range(n)}
        for a,b in d['edge_index']:
            a,b=sorted((int(a),int(b)),key=lambda x:f[x]);assert f[b]-f[a]==1 and b not in upstream
            upstream[b]=a;downstream[a].append(b)
        events=json.loads((ROOT/(name+'-events.json')).read_text())['events']
        assert {e['mother_index'] for e in events}=={i for i,c in downstream.items() if len(c)==2}
        metrics={m:[] for m in cfg['markers']};excluded=Counter();refs=Counter()
        for e in events:
            m=e['mother_index'];mf=int(f[m]);checked+=1
            assert e['mother_id']==d['Name'][m] and e['division_interval_frames']==[mf,mf+1]
            pre=[];i=m
            while True:
                pre.insert(0,i)
                if i not in upstream or len(downstream[upstream[i]])!=1:break
                i=upstream[i]
            posts=[]
            for i in sorted(downstream[m],key=lambda x:d['Name'][x]):
                chain=[]
                while True:
                    chain.append(i)
                    if len(downstream[i])!=1:break
                    i=downstream[i][0]
                posts.append(chain)
            assert pre==e['mother_segment_indices'] and posts==e['daughter_segment_indices']
            reasons=[]
            if f[pre[0]]>mf-8:reasons.append('incomplete_mother_window')
            if any(f[x[-1]]<mf+8 for x in posts):reasons.append('incomplete_daughter_window')
            if any(mf-8<=hi and mf+8>=lo for lo,hi in settings['quality_intervals']):reasons.append('quality_window_intersection')
            assert reasons==e['common_exclusions'];excluded.update(reasons)
            allok={};eventmetrics={};used=set()
            for marker in cfg['markers']:
                values=d[marker];s=e['markers'][marker]
                pi=[i for i in pre if mf-8<=f[i]<=mf and math.isfinite(values[i])]
                qi=[[[i for i in c if mf+lo<f[i]<=mf+hi and math.isfinite(values[i])] for lo,hi in [(0,4),(4,8)]] for c in posts]
                assert pi==s['pre_observation_indices'] and qi==s['daughter_bin_indices']
                used.update(pi);used.update(i for q in qi for ids in q for i in ids)
                b=float(np.median(values[pi])) if len(pi)>=2 else None
                assert b==s['baseline']
                why=[]
                if len(pi)<2:why.append('insufficient_mother_samples')
                if b is not None and b<=0:why.append('nonpositive_baseline')
                if any(not ids for q in qi for ids in q):why.append('missing_daughter_bin')
                assert why==s['reasons'];allok[marker]=not why
                if not why:
                    points=[[math.fsum((float(values[i])-b)/b for i in ids)/len(ids) for ids in q] for q in qi]
                    early=(points[0][0]+points[1][0])/2;late=(points[0][1]+points[1][1])/2
                    q=dict(early=early,late=late,late_minus_early=late-early)
                    for k,v in q.items():error=max(error,abs(v-s['metrics'][k]));assert abs(v-s['metrics'][k])<1e-12
                    eventmetrics[marker]=q
                else:assert 'metrics' not in s
            eligible=not reasons and all(allok[k] for k in ['Nanog','Gata6'])
            assert eligible==e['primary_eligible'];primary+=eligible;refs.update(used)
            if eligible:
                for marker,q in eventmetrics.items():metrics[marker].append(q)
        assert saved['primary_eligible']==len(metrics['Nanog']) and saved['exclusions']==dict(excluded)
        assert saved['nodes_reused_between_events']==sum(v>1 for v in refs.values())
        reconstructed={}
        for marker,items in metrics.items():
            assert saved['markers'][marker]['events']==len(items)
            reconstructed[marker]={k:float(np.median([x[k] for x in items])) if items else None for k in ['early','late','late_minus_early']}
            for k,v in reconstructed[marker].items():
                sv=saved['markers'][marker]['median'][k]
                assert (v is None and sv is None) or abs(v-sv)<1e-12
        summaries.append(reconstructed)
    for marker in cfg['markers']:
        for k in ['early','late','late_minus_early']:
            v=[s[marker][k] for s in summaries if s[marker][k] is not None];a=result['aggregate'][marker][k]
            assert a['contributing_embryos']==len(v) and abs(math.fsum(v)/len(v)-a['equal_embryo_mean'])<1e-12
    out=dict(status='pass',input_pins_verified=len(reg['source_hashes']),artifact_hashes_verified=len(result['artifacts']),
        canonical_node_rows=raw_nodes,division_events_reconstructed=checked,eligible_divisions=primary,embryos=4,
        max_abs_metric_disagreement=error,reserved_arrays_opened_this_review=False,scope='numerical and protocol consistency only',
        result_sha256=sha(ROOT/'result.json'),reviewer_sha256=sha(Path(__file__)))
    with (ROOT/'review.json').open('x') as fp:json.dump(out,fp,indent=2);fp.write('\n')
    print(json.dumps(out,indent=2))
if __name__=='__main__':main()
