"""Score sealed ERK-assisted forecasts against their matched references."""
import json

import numpy as np

from benchmarks.stage_response import progenitor_erk_reading as study
from benchmarks.stage_response.progenitor_fold_forecast import digest, save
from benchmarks.stage_response.progenitor_known_gain_score import paired_errors, verify_calls
from benchmarks.stage_response.progenitor_snapshot_score import interval

noise = study.noise


def counts(truth, labels):
    pos,called = truth=='N', labels=='N'
    return [int(np.sum(x)) for x in (pos&called, ~pos&called, ~pos&~called, pos&~called)]


def history_rows(record):
    h = record['history']
    path = study.OUTPUT/f'h{h}.npz'
    if digest(path)!=record['sha256']:
        raise ValueError('Unsealed prediction')
    i_parent=study.PARENT_CONDITION
    clean,ref,start = noise.source_files(h)
    with np.load(clean) as c, np.load(ref) as a, np.load(start) as b:
        f0, roster, keep = float(c['f0']),c['roster'],a['keep']
        ref_wave=a['radau'][:,-3]
        tags=np.flatnonzero(roster[keep]=='C')
        actual_state=a['radau'][-1,:-3].reshape(-1,4)[tags]
        truth=study.snapshot.parent.model.bands(actual_state[:,0],actual_state[:,1])
        true_gain=b['gain'][keep]
    early=study.T<=100
    def err(wave):
        return float(np.trapezoid(abs(wave[:,early]-ref_wave[early])/f0,study.T[early],axis=1).mean()/100)
    rows=[]
    p=study.snapshot.parent.model.params()
    with np.load(noise.OUTPUT/f'h{h}.npz') as base, np.load(study.prior.OUTPUT/f'h{h}.npz') as oracle, np.load(path) as f:
        for store in (base,oracle,f):
            if not np.array_equal(store['keep'],keep) or not np.array_equal(store['tags'],keep[tags]) or not np.array_equal(store['t'],study.T):
                raise ValueError('Mismatched roster or clock')
        m,ligand=f['markers'],f['ligand']
        if not np.array_equal(m,base[f'markers{i_parent}'][:,keep]) or not np.array_equal(ligand,base[f'wave{i_parent}'][:,0]):
            raise ValueError('Unpaired starting measurements')
        base_call=noise.BANDS[base[f'duration{i_parent}']]
        oracle_call=noise.BANDS[oracle[f'both{i_parent}']]
        base_err=err(base[f'wave{i_parent}'])
        oracle_err=err(oracle[f'wave{i_parent}'])
        fixed_err=err(base[f'fixed{i_parent}'])
        receptor=study.snapshot.receptor(m[...,0],m[...,1],p)
        for i,(assignment,cv) in enumerate(study.CONDITIONS):
            wave,gain=f[f'wave{i}'],f[f'gains{i}']
            perm,raw=f[f'perm{i}'],f[f'raw{i}']
            classes=study.snapshot.parent.classify(m)
            ids=np.broadcast_to(np.arange(len(keep)),perm.shape)
            if (not np.array_equal(np.sort(perm,axis=1),ids) or
                not np.array_equal(np.take_along_axis(classes,perm,axis=1),classes)):
                raise ValueError('Shuffle changed class counts or readings')
            if assignment=='matched' and not np.array_equal(perm,ids):
                raise ValueError('Unmatched activity')
            if assignment=='shuffled' and not np.array_equal(raw,f[f'raw{study.CONDITIONS.index(("matched",cv))}']):
                raise ValueError('Primary and shuffled readings differ')
            readings=np.take_along_axis(raw,perm,axis=1)
            used=np.clip(readings,1e-10,1.-1e-10)
            if not np.array_equal(f[f'clipped{i}'],used!=readings):
                raise ValueError('Undeclared observation clipping')
            measured=study.snapshot.steady_erk(receptor,ligand[:,None],gain,p)
            balance=float(np.max(abs(measured-used)))
            if balance>1e-10:
                raise ValueError('ERK forward reconstruction failed')
            labels=noise.BANDS[f[f'duration{i}']]
            verify_calls(labels,wave,gain[:,tags])
            direct=noise.BANDS[f[f'direct{i}']]
            rows.append(dict(history=h,assignment=assignment,erk_cv=cv,counts=counts(truth,labels),
                base_counts=counts(truth,base_call),oracle_counts=counts(truth,oracle_call),
                exact=int(np.sum(labels==truth)),direct_exact=int(np.sum(direct==truth)),
                direct_counts=counts(truth,direct),changes=paired_errors(truth,base_call,labels),
                wave=err(wave),base_wave=base_err,oracle_wave=oracle_err,fixed_wave=fixed_err,
                gain_errors=(abs(gain/true_gain-1)).ravel().tolist(),
                clipped=int(np.sum(used!=readings)),reassigned=int(np.sum(perm!=ids)),
                balance=balance,receiver_observations=int(gain.size)))
    return rows


def summarize(group,draws,qualified):
    hist=np.array([r['counts'] for r in group])
    base=np.array([r['base_counts'] for r in group])
    tp,fp,tn,fn=hist.sum(axis=0).tolist()
    btp,bfp,btn,bfn=base.sum(axis=0).tolist()
    alt=hist[draws].sum(axis=1)
    old=base[draws].sum(axis=1)
    with np.errstate(invalid='ignore',divide='ignore'):
        sens_ci=interval(alt[:,0]/(alt[:,0]+alt[:,3]))
        fpr_ci=interval(alt[:,1]/(alt[:,1]+alt[:,2]))
        fpr_diff=interval((alt[:,1]-old[:,1])/(alt[:,1]+alt[:,2]))
        sens_diff=interval((alt[:,0]-old[:,0])/(alt[:,0]+alt[:,3]))
        reduction_ci=interval((old[:,1]-alt[:,1])/old[:,1])
    err=np.array([r['wave'] for r in group])
    fixed=float(np.mean([r['fixed_wave'] for r in group]))
    base_err=np.array([r['base_wave'] for r in group])
    change={k:sum(r['changes'][k] for r in group) for k in group[0]['changes']}
    if bfp-fp!=change['corrected_fp']-change['new_fp'] or tp-btp!=change['rescued_fn']-change['lost_tp']:
        raise ValueError('Paired transitions disagree with marginal counts')
    sens,fpr=tp/(tp+fn),fp/(fp+tn)
    reduction=(bfp-fp)/bfp
    cell=sens>=.8 and fpr<=.15
    wave=float(err.mean())<=min(.025,.75*fixed)
    return dict(assignment=group[0]['assignment'],erk_cv=group[0]['erk_cv'],TP=tp,FP=fp,TN=tn,FN=fn,
        sensitivity=sens,FPR=fpr,sensitivity_interval=sens_ci,FPR_interval=fpr_ci,
        exact=sum(r['exact'] for r in group),direct_exact=sum(r['direct_exact'] for r in group),
        direct_counts=np.sum([r['direct_counts'] for r in group],axis=0).tolist(),
        wave_error=float(err.mean()),wave_interval=interval(err[draws].mean(axis=1)),fixed_error=fixed,
        difference_wave_interval=interval((err-base_err)[draws].mean(axis=1)),
        median_gain_error=float(np.median(np.concatenate([r['gain_errors'] for r in group]))),
        changes=change,reduction=reduction,reduction_interval=reduction_ci,FPR_difference_interval=fpr_diff,
        sensitivity_difference_interval=sens_diff,clipped=sum(r['clipped'] for r in group),
        reassigned=sum(r['reassigned'] for r in group),receiver_observations=sum(r['receiver_observations'] for r in group),
        max_balance=max(r['balance'] for r in group),qualified=qualified,cell_pass=cell,wave_pass=wave,
        joint_pass=bool(cell and wave) if qualified else None,
        majority_test=bool(reduction>.5 and sens>=btp/(btp+bfn)-.05) if qualified else None)


def main():
    study.verify_parents()
    seal=json.loads((study.OUTPUT/'seal.json').read_text())
    if seal['registration']!=digest(study.LAUNCH/'registration_pins.json') or [r['history'] for r in seal['files']]!=list(noise.IDS):
        raise ValueError('Unrecognized forecast seal')
    rows=[r for record in seal['files'] for r in history_rows(record)]
    draws=np.random.default_rng(2026112326).integers(len(noise.IDS),size=(4000,len(noise.IDS)))
    prior=json.loads((study.prior.REVIEW/'summary.json').read_text())[study.PARENT_CONDITION]
    results=[]
    for i,(assignment,cv) in enumerate(study.CONDITIONS):
        group=[r for r in rows if r['assignment']==assignment and r['erk_cv']==cv]
        audits=[a for rec in seal['files'] for a in rec['checks'] if a['condition']==i]
        if len(audits)!=2:
            raise ValueError('Missing numerical qualification')
        for key,arm,wave_key in [('base','inferred','inferred_wave_error'),('oracle','both','exact_wave_error')]:
            expected=prior['arms'][arm]
            actual=np.sum([r[f'{key}_counts'] for r in group],axis=0).tolist()
            if actual!=[expected[k] for k in ('TP','FP','TN','FN')] or abs(np.mean([r[f'{key}_wave'] for r in group])-prior[wave_key])>1e-12:
                raise ValueError('Paired comparator mismatch')
        results.append(summarize(group,draws,all(a['ok'] for a in audits)))
    # Gains and noisy readings are stored alongside the trajectories on data4.
    for r in rows:
        del r['gain_errors']
    save(study.REVIEW/'histories.json',rows)
    save(study.REVIEW/'summary.json',results)
    for r in results:
        print(r['assignment'],100*r['erk_cv'],'TP FP',r['TP'],r['FP'],
              'wave%',round(100*r['wave_error'],3),'pass',r['joint_pass'])


if __name__=='__main__':
    main()
