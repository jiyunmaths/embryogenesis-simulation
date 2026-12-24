"""Read sealed paired predictions, reconstruct calls and score known-gain substitutions."""
import json

import numpy as np

from benchmarks.stage_response import progenitor_known_gain as study
from benchmarks.stage_response.progenitor_fold_forecast import digest, save
from benchmarks.stage_response.progenitor_snapshot_noise_score import read_duration
from benchmarks.stage_response.progenitor_snapshot_score import interval

noise = study.noise
ARMS = ('inferred','readout','dynamics','both','inferred_direct','exact_direct')


def paired_errors(observed, baseline, alternate):
    """Count corrected and introduced calls at identical draw, cell and history."""
    pos, before, after = observed=='N', baseline=='N', alternate=='N'
    return dict(corrected_fp=int(np.sum(~pos & before & ~after)),
                new_fp=int(np.sum(~pos & ~before & after)),
                rescued_fn=int(np.sum(pos & ~before & after)),
                lost_tp=int(np.sum(pos & before & ~after)))


def verify_calls(saved, waves, gains):
    for j,(wave,g) in enumerate(zip(waves,gains,strict=True)):
        calls=np.array([read_duration(wave,v) for v in g],dtype=str)
        if not np.array_equal(saved[j],calls):
            raise ValueError('Independent duration recount differs')


def score_history(history,record):
    file=study.OUTPUT/f'h{history}.npz'
    if digest(file)!=record['sha256']:
        raise ValueError('Forecast checksum mismatch')
    clean,ref_file,start_file=noise.source_files(history)
    with np.load(clean) as f, np.load(ref_file) as ref, np.load(start_file) as a:
        f0, exact = float(f['f0']),a['gain']
        keep=ref['keep']
        tags=np.flatnonzero(f['roster']=='C')
        tag_ix=np.flatnonzero(f['roster'][keep]=='C')
        ref_ligand=ref['radau'][:,-3]
        end=ref['radau'][-1,:-3].reshape(-1,4)[tag_ix]
        truth=noise.parent.parent.model.bands(end[:,0],end[:,1])
    early=study.T<=100
    results=[]
    with np.load(file) as new, np.load(noise.OUTPUT/f'h{history}.npz') as old:
        if not np.array_equal(new['tags'],tags) or not np.array_equal(new['keep'],keep):
            raise ValueError('Changed reference roster')
        for i,(source,cv) in enumerate(noise.CONDITIONS):
            ow,nw=old[f'wave{i}'],new[f'wave{i}']
            inferred=old[f'gain{i}'][:,tags]
            assigned=np.broadcast_to(exact[tags],inferred.shape)
            labels={k:noise.BANDS[new[f'{k}{i}']] for k in ('readout','dynamics','both')}
            labels['inferred']=noise.BANDS[old[f'duration{i}']]
            for arm,w,g in [('inferred',ow,inferred),('readout',ow,assigned),
                            ('dynamics',nw,inferred),('both',nw,assigned)]:
                verify_calls(labels[arm],w,g)
            labels.update(inferred_direct=noise.BANDS[old[f'direct{i}']],exact_direct=noise.BANDS[new[f'direct{i}']])
            def wave_error(curve):
                return float(np.mean(np.trapezoid(abs(curve[:,early]-ref_ligand[early])/f0,study.T[early],axis=1)/100))
            summaries={}
            for arm,calls in labels.items():
                pos,called=truth=='N',calls=='N'
                counts=[int(np.sum(v)) for v in (pos & called, ~pos & called, ~pos & ~called, pos & ~called)]
                summaries[arm]=dict(counts=counts,exact=int(np.sum(calls==truth)),
                                    **paired_errors(truth,labels['inferred'],calls))
            results.append(dict(history=history,source=source,cv=cv,arms=summaries,
                old_error=wave_error(ow),new_error=wave_error(nw),fixed_error=wave_error(old[f'fixed{i}']),
                max_early_wave_change=float(np.max(abs(nw[:,early]-ow[:,early]))/f0),
                duration_changed=int(np.sum(labels['inferred']!=labels['both'])),
                direct_changed=int(np.sum(labels['inferred_direct']!=labels['exact_direct']))))
    return results


def finite_ratio(n,d):
    with np.errstate(divide='ignore',invalid='ignore'):
        values=np.asarray(n,dtype=float)/d
    return np.where(np.asarray(d)>0,values,np.nan)


def summarize(group,draws,qualified):
    arms={}
    totals={}
    for arm in ARMS:
        hist=np.array([r['arms'][arm]['counts'] for r in group])
        counts=hist.sum(axis=0).tolist()
        tp,fp,tn,fn=counts
        totals[arm]=hist
        changes={k:sum(r['arms'][arm][k] for r in group)
                 for k in ('corrected_fp','new_fp','rescued_fn','lost_tp')}
        arms[arm]=dict(TP=tp,FP=fp,TN=tn,FN=fn,FPR=fp/(fp+tn),sensitivity=tp/(tp+fn),
                       exact=sum(r['arms'][arm]['exact'] for r in group),**changes)
    old,new=arms['inferred'],arms['both']
    if old['FP']-new['FP'] != new['corrected_fp']-new['new_fp'] or new['TP']-old['TP'] != new['rescued_fn']-new['lost_tp']:
        raise ValueError('Paired and marginal counts disagree')
    base=totals['inferred'][draws].sum(axis=1)
    alt=totals['both'][draws].sum(axis=1)
    reduction=finite_ratio(base[:,1]-alt[:,1],base[:,1])
    fpr_change=finite_ratio(alt[:,1]-base[:,1],base[:,1]+base[:,2])
    sens_change=finite_ratio(alt[:,0]-base[:,0],base[:,0]+base[:,3])
    err=np.array([r['new_error'] for r in group])
    prev=float(np.mean([r['old_error'] for r in group]))
    fixed=float(np.mean([r['fixed_error'] for r in group]))
    relative=(old['FP']-new['FP'])/old['FP'] if old['FP'] else None
    cell=new['sensitivity']>=.8 and new['FPR']<=.15
    wave=float(err.mean())<=min(.025,.75*fixed)
    return dict(source=group[0]['source'],cv=group[0]['cv'],arms=arms,net_reduction=relative,
                reduction_interval=interval(reduction),reduction_evaluable_draws=int(np.isfinite(reduction).sum()),
                FPR_difference_interval=interval(fpr_change),sensitivity_difference_interval=interval(sens_change),
                inferred_wave_error=prev,exact_wave_error=float(err.mean()),fixed_wave_error=fixed,
                exact_wave_error_interval=interval(err[draws].mean(axis=1)),cell_pass=cell,wave_pass=wave,
                qualified=qualified,joint_pass=bool(cell and wave) if qualified else None,
                majority_test=bool(relative>.5 and new['sensitivity']>=old['sensitivity']-.05)
                    if qualified and relative is not None else None)


def main():
    study.check_inputs()
    archive=study.LAUNCH/'registration_pins.json'
    seal=json.loads((study.OUTPUT/'seal.json').read_text())
    if seal['registration']!=digest(archive) or [r['history'] for r in seal['files']]!=list(noise.IDS):
        raise ValueError('Unexpected execution seal')
    rows=[r for file in seal['files'] for r in score_history(file['history'],file)]
    draws=np.random.default_rng(2026112323).integers(len(noise.IDS),size=(4000,len(noise.IDS)))
    previous=json.loads((noise.REVIEW/'summary.json').read_text())
    result=[]
    for i,(source,cv) in enumerate(noise.CONDITIONS):
        group=[r for r in rows if r['source']==source and r['cv']==cv]
        checks=[v for f in seal['files'] for v in f['checks'] if v['condition']==i]
        if len(checks)!=2:
            raise ValueError('Missing solver audit')
        row=summarize(group,draws,all(v['ok'] for v in checks))
        parent=previous[i]
        if (parent['source'],parent['cv'])!=(source,cv) or any(row['arms']['inferred'][k]!=v for k,v in parent['counts'].items()):
            raise ValueError('Failed to reproduce paired baseline')
        if abs(row['inferred_wave_error']-parent['early'])>1e-12:
            raise ValueError('Original waveform error mismatch')
        result.append(row)
    save(study.REVIEW/'histories.json',rows)
    save(study.REVIEW/'summary.json',result)
    for row in result:
        old,new=row['arms']['inferred'],row['arms']['both']
        print(row['source'],100*row['cv'],'FP',old['FP'],new['FP'],'FN',old['FN'],new['FN'],
              'wave%',round(100*row['exact_wave_error'],3),'joint pass',row['joint_pass'])


if __name__=='__main__':
    main()
