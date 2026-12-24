"""Recount noisy forecasts from sealed trajectories and the original full reference."""
import json

import numpy as np

from benchmarks.stage_response import progenitor_snapshot_noise as study
from benchmarks.stage_response.progenitor_fold_forecast import LOW, HIGH, digest, save
from benchmarks.stage_response.progenitor_snapshot_score import interval


def read_duration(wave, gain):
    """Independent crossing-time reconstruction, using contiguous sampled runs."""
    signal = gain*wave/(2+wave)
    below = signal < LOW
    starts = np.flatnonzero(below & ~np.r_[False,below[:-1]])
    ends = np.flatnonzero(below & ~np.r_[below[1:],False])
    for i,j in zip(starts,ends):
        left,right = study.T[i],study.T[j]
        if i:
            left -= (LOW-signal[i])/(signal[i-1]-signal[i])*(study.T[i]-study.T[i-1])
        if j+1<len(signal):
            right += (LOW-signal[j])/(signal[j+1]-signal[j])*(study.T[j+1]-study.T[j])
        if right-left>=16.:
            return 'N'
    return 'G' if signal[-1]>HIGH else 'C'


def history_result(h, record):
    path=study.OUTPUT/f'h{h}.npz'
    if digest(path)!=record['sha256']:
        raise ValueError(f'Changed noisy forecasts in h{h}')
    initial,ref_path,gain_path=study.source_files(h)
    rows=[]
    with np.load(path) as predicted, np.load(initial) as clean, np.load(ref_path) as ref, np.load(gain_path) as orig:
        if not np.array_equal(ref['keep'],predicted['keep']) or not np.array_equal(predicted['t'],study.T):
            raise ValueError('Reference roster or clock mismatch')
        tags=predicted['tags']
        roster=clean['roster']
        keep=ref['keep']
        jtag=np.flatnonzero(roster[keep]=='C')
        if not np.array_equal(keep[jtag],tags) or not np.array_equal(tags,np.flatnonzero(roster=='C')):
            raise ValueError('Tagged roster changed')
        end=ref['radau'][-1,:-3].reshape(-1,4)[jtag]
        truth=study.parent.parent.model.bands(end[:,0],end[:,1])
        positive=truth=='N'
        f0=float(clean['f0'])
        use=study.T<=100
        reference=ref['radau'][use,-3]
        for i,(source,cv) in enumerate(study.CONDITIONS):
            wave=predicted[f'wave{i}']
            factor=predicted[f'gain{i}']
            actual_calls=study.BANDS[predicted[f'duration{i}']]
            direct=study.BANDS[predicted[f'direct{i}']]
            for j,g in enumerate(factor):
                rebuilt=np.array([read_duration(wave[j],v) for v in g[tags]],dtype=str)
                if not np.array_equal(actual_calls[j],rebuilt):
                    raise ValueError(f'Marker readout differs: {h}/{i}/{j}')
            called=actual_calls=='N'
            counts=np.stack([(called & positive).sum(axis=1),(called & ~positive).sum(axis=1),
                             (~called & ~positive).sum(axis=1),(~called & positive).sum(axis=1)],axis=1)
            def early(w):
                return np.trapezoid(abs(w[:,use]-reference)/f0,study.T[use],axis=1)/100
            boundary=predicted[f'boundary{i}']
            rows.append(dict(history=h,source=source,cv=cv,counts=counts.tolist(),
                early=early(wave).tolist(),fixed=early(predicted[f'fixed{i}']).tolist(),
                direct_correct=(direct==truth).sum(axis=1).tolist(),
                absolute_gain_error=np.median(abs(factor/orig['gain']-1),axis=1).tolist(),
                boundary=boundary.sum(axis=1).tolist(),
                roster_disagreements=(study.BANDS[predicted[f'readout{i}']]!=roster).sum(axis=1).tolist(),
                false_negative_tags=np.sum(~called & positive,axis=0).tolist(),
                false_positive_tags=np.sum(called & ~positive,axis=0).tolist(),
                tags=tags.tolist(),truth=truth.tolist(),zero_error=float(predicted['zero_error'])))
    return rows


def summarize(group,draws,qualified):
    counts=np.array([r['counts'] for r in group])
    hist=counts.sum(axis=1)
    tp,fp,tn,fn=hist.sum(axis=0).tolist()
    pooled=counts.sum(axis=0)
    repeated=counts.shape[1]
    early=np.array([r['early'] for r in group])
    fixed=np.array([r['fixed'] for r in group])
    bt,bf,bn,bm=hist[draws].sum(axis=1).T
    with np.errstate(invalid='ignore',divide='ignore'):
        sensitivity_ci=interval(bt/(bt+bm))
        fpr_ci=interval(bf/(bf+bn))
    avg,baseline=float(early.mean()),float(fixed.mean())
    sensitivity,fpr=tp/(tp+fn),fp/(fp+tn)
    wave_pass=avg<=.025 and avg<=.75*baseline
    cell_pass=sensitivity>=.8 and fpr<=.15
    missed_cells=int(sum(np.count_nonzero(r['false_negative_tags']) for r in group))
    return dict(source=group[0]['source'],cv=group[0]['cv'],histories=len(group),replicates=repeated,
        counts=dict(TP=tp,FP=fp,TN=tn,FN=fn),sensitivity=sensitivity,FPR=fpr,
        sensitivity_interval=sensitivity_ci,FPR_interval=fpr_ci,
        sensitivity_draw_range=[float(v) for v in (pooled[:,0].min()/(tp+fn)*repeated,pooled[:,0].max()/(tp+fn)*repeated)],
        FPR_draw_range=[float(v) for v in (pooled[:,1].min()/(fp+tn)*repeated,pooled[:,1].max()/(fp+tn)*repeated)],
        early=avg,early_interval=interval(early.mean(axis=1)[draws].mean(axis=1)),
        fixed=baseline,any_missed_tags=missed_cells,
        estimated_gain_error_median_history_draw=float(np.median([r['absolute_gain_error'] for r in group])),
        boundary_fraction=float(np.sum([r['boundary'] for r in group])/(16*repeated*len(group))),
        roster_disagreement_fraction=float(np.sum([r['roster_disagreements'] for r in group])/(16*repeated*len(group))),
        direct_accuracy=float(np.sum([r['direct_correct'] for r in group])/(tp+fp+tn+fn)),
        numerical_pass=qualified,wave_pass=wave_pass,cell_pass=cell_pass,
        joint_pass=bool(wave_pass and cell_pass) if qualified else None)


def main():
    seal=json.loads((study.OUTPUT/'seal.json').read_text())
    if seal['registration']!=digest(study.LAUNCH/'registration_pins.json'):
        raise ValueError('Forecast registration mismatch')
    if [r['history'] for r in seal['files']]!=list(study.IDS):
        raise ValueError('Histories missing')
    rows=[]
    for r in seal['files']:
        rows.extend(history_result(r['history'],r))
    draws=np.random.default_rng(2026112322).integers(len(study.IDS),size=(4000,len(study.IDS)))
    summary=[]
    for i,(source,cv) in enumerate(study.CONDITIONS):
        checks=[v for r in seal['files'] for v in r['checks'] if v['condition']==i]
        if len(checks)!=2:
            raise ValueError('Expected both cross-solver checks')
        group=[r for r in rows if r['source']==source and r['cv']==cv]
        summary.append(summarize(group,draws,all(v['ok'] for v in checks)))
    zero=summary[0]
    previous=json.loads((study.parent.REVIEW/'refined_summary.json').read_text())
    if any(zero['counts'][k]!=previous['metrics']['dynamic'][k] for k in zero['counts']) or abs(zero['early']-previous['waves']['dynamic']['early'])>1e-6:
        raise ValueError('Exact-snapshot baseline changed')
    history_file=study.REVIEW/'history_scores.json'
    if history_file.exists():
        if json.loads(history_file.read_text())!=rows:
            raise ValueError('Saved history recount changed')
    else:
        save(history_file,rows)
    summary_file=study.REVIEW/'summary.json'
    payload=json.dumps(summary,indent=2,allow_nan=False)+'\n'
    with summary_file.open('x') as fh:
        fh.write(payload)
    print('source CV% sensitivity% FPR% early% fixed% FN FP passed')
    for r in summary:
        print(r['source'],*[round(100*r[k],3) for k in ('cv','sensitivity','FPR','early','fixed')],
              r['counts']['FN'],r['counts']['FP'],r['joint_pass'])


if __name__=='__main__':
    main()
