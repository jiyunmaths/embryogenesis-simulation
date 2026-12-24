"""Score the prespecified replication cohort from sealed forecasts and full references."""
import json

import numpy as np

from benchmarks.stage_response import progenitor_erk_replication as study
from benchmarks.stage_response.progenitor_erk_reading_score import counts
from benchmarks.stage_response.progenitor_known_gain_score import paired_errors, verify_calls
from benchmarks.stage_response.progenitor_fold_forecast import save, digest
from benchmarks.stage_response.progenitor_snapshot_score import interval


def score_history(forecast, reference):
    h=forecast['history']
    if (h,forecast['feasible'])!=(reference['history'],reference['feasible']):
        raise ValueError('Mismatched reference target')
    row=dict(history=h,feasible=forecast['feasible'],tags=forecast['tags'])
    if not row['feasible']:
        return row
    with np.load(study.OUTPUT/'forecast'/f'h{h}.npz') as f, np.load(study.OUTPUT/'reference'/f'h{h}.npz') as ref:
        keep,tag_ids,roster=f['keep'],f['tags'],f['roster']
        ids=np.flatnonzero(roster[keep]=='C')
        if not (np.array_equal(keep,ref['keep']) and np.array_equal(keep[ids],tag_ids)
                and np.array_equal(study.T,ref['t']) and np.array_equal(study.T,f['t'])):
            raise ValueError('Tag, removal or clock mismatch')
        markers,ligand,raw=f['markers'],f['ligand'],f['raw_erk']
        orig=f['adapted'][:-3].reshape(-1,4)
        if not np.array_equal(study.model.classify(orig),roster):
            raise ValueError('Adapted roster mismatch')
        f0=float(f['adapted'][-3])
        for j in range(len(ligand)):
            m,z=study.noise.observe(orig[:,:2],f0,.02,'joint',h,j)
            e=study.sensor.observe(orig[:,3],.02,h,j)[keep]
            if not (np.array_equal(m[keep],markers[j]) and z==ligand[j] and np.array_equal(e,raw[j])):
                raise ValueError('Measurement realization mismatch')
        ref_trace=ref['radau']
        end=ref_trace[-1,:-3].reshape(-1,4)[ids]
        truth=study.model.model.bands(end[:,0],end[:,1])
        early=study.T<=100
        target=ref_trace[early,-3]
        def waveform_error(w):
            return float(np.trapezoid(np.abs(w[:,early]-target)/f0,study.T[early],axis=1).mean()/100.)
        p=study.model.model.params()
        receptor=study.sensor.snapshot.receptor(markers[...,0],markers[...,1],p)
        base=study.noise.BANDS[f['marker_calls']]
        row.update(ok=reference['ok'],positive=int(np.sum(truth=='N')),draws=len(ligand),
                   tagged_outcomes={c:int(np.sum(truth==c)) for c in 'CNGO'},fixed=waveform_error(f['fixed']),arms={})
        for arm in study.ARMS:
            g,w=f[f'{arm}_gain'],f[f'{arm}_wave']
            labels=study.noise.BANDS[f[f'{arm}_calls']]
            verify_calls(labels,w,g[:,ids])
            if arm in ('matched','shuffled'):
                perm=f['permutation']
                noisy_labels=study.model.classify(markers)
                if not np.array_equal(np.take_along_axis(noisy_labels,perm,axis=1),noisy_labels):
                    raise ValueError('Shuffle changed marker class')
                expected=raw if arm=='matched' else np.take_along_axis(raw,perm,axis=1)
                expected=np.clip(expected,1e-10,1-1e-10)
                recovered=study.sensor.snapshot.steady_erk(receptor,ligand[:,None],g,p)
                if np.max(abs(recovered-expected))>1e-10:
                    raise ValueError('Inferred gain failed activity balance')
            direct=study.model.classify(f[f'{arm}_end'])[:,ids]
            row['arms'][arm]=dict(counts=counts(truth,labels),exact=int(np.sum(labels==truth)),
                                   direct_exact=int(np.sum(direct==truth)),wave=waveform_error(w),
                                   changes=paired_errors(truth,base,labels))
    return row


def ratio(n,d):
    return float(n/d) if d else None


def evaluate(rows,arm,audit_ok,bootstrap=None):
    selected=[r for r in rows if r['feasible'] and r['ok']]
    unqualified=[r for r in rows if r['feasible'] and not r['ok']]
    if not selected:
        return dict(qualified_histories=0,pass_point=None,pass_sensitivity=None)
    npos_hist=sum(r['positive']>0 for r in selected)
    data=np.array([r['arms'][arm]['counts'] if r['feasible'] and r['ok'] else [0]*4 for r in rows])
    tp,fp,tn,fn=data.sum(axis=0).tolist()
    npos,nneg=tp+fn,tn+fp
    sens,fpr=ratio(tp,npos),ratio(fp,nneg)
    wave=float(np.mean([r['arms'][arm]['wave'] for r in selected]))
    fixed=float(np.mean([r['fixed'] for r in selected]))
    evaluable=npos_hist>=5 and nneg>0
    pass_sens=bool(sens>=.8) if evaluable and not unqualified and audit_ok else None
    pass_point=bool(pass_sens and fpr<=.15 and wave<=min(.025,.75*fixed)) if pass_sens is not None else None
    change={k:sum(r['arms'][arm]['changes'][k] for r in selected) for k in selected[0]['arms'][arm]['changes']}
    base=np.sum([r['arms']['marker']['counts'] for r in selected],axis=0).tolist()
    if base[1]-fp!=change['corrected_fp']-change['new_fp'] or tp-base[0]!=change['rescued_fn']-change['lost_tp']:
        raise ValueError('Paired transitions disagree with marginal totals')
    before=ratio(base[0],npos)
    reduction=ratio(base[1]-fp,base[1])
    result=dict(qualified_histories=len(selected),positive_histories=npos_hist,
        qualified_tags=sum(r['tags'] for r in selected),positive_tags=sum(r['positive'] for r in selected),
        counts=dict(TP=tp,FP=fp,TN=tn,FN=fn),sensitivity=sens,FPR=fpr,wave_error=wave,fixed_error=fixed,
        direct_exact=sum(r['arms'][arm]['direct_exact'] for r in selected),
        exact=sum(r['arms'][arm]['exact'] for r in selected),changes=change,
        net_false_alarm_reduction=reduction,pass_point=pass_point,pass_sensitivity=pass_sens,
        secondary_pass=bool(reduction>.5 and sens>=before-.05) if pass_sens is not None and reduction is not None else None)
    if unqualified:
        u=np.sum([r['arms'][arm]['counts'] for r in unqualified],axis=0)
        up,un=int(u[0]+u[1]),int(u[2]+u[3])
        result['sensitivity_bounds']=[ratio(tp,npos+un),ratio(tp+up,npos+up)]
    if bootstrap is None:
        return result
    def boot_field(key):
        x=np.array([r['arms'][arm][key] if r['feasible'] and r['ok'] else np.nan for r in rows])
        return np.nanmean(x[bootstrap],axis=1)
    bt,bf,bn,bm=data[bootstrap].sum(axis=1).T
    base_dat=np.array([r['arms']['marker']['counts'] if r['feasible'] and r['ok'] else [0]*4 for r in rows])
    baseboot=base_dat[bootstrap].sum(axis=1)
    with np.errstate(invalid='ignore',divide='ignore'):
        sci=interval(bt/(bt+bm))
        result.update(sensitivity_ci=sci,FPR_ci=interval(bf/(bf+bn)),wave_ci=interval(boot_field('wave')),
                      sensitivity_difference_ci=interval((bt-baseboot[:,0])/(bt+bm)),
                      FPR_difference_ci=interval((bf-baseboot[:,1])/(bf+bn)),
                      sensitivity_lower_clears=bool(sci[0]>=.8) if sci and pass_sens is not None else None)
    return result


def main():
    this_pin=study.LAUNCH/'scoring_pins.json'
    if any(digest(study.ROOT/k)!=v for k,v in json.loads(this_pin.read_text())['files'].items()):
        raise ValueError('Scoring registration changed')
    forecasts=study.verify_stage('forecast')
    refs=study.verify_stage('reference')
    rows=[score_history(f,r) for f,r in zip(forecasts,refs,strict=True)]
    draws=np.random.default_rng(2026112327).integers(len(rows),size=(4000,len(rows)))
    audits=[a for r in forecasts for a in r['audits']]
    auditable=sum(r['feasible'] for r in forecasts[:3])
    ok={arm:auditable>0 and len([a for a in audits if a['arm']==arm and a['ok']])==auditable for arm in study.ARMS}
    overall={arm:evaluate(rows,arm,ok[arm],draws) for arm in study.ARMS}
    blocks=[]
    for i in range(0,len(rows),36):
        block=rows[i:i+36]
        blocks.append(dict(first=block[0]['history'],last=block[-1]['history'],
                           primary=evaluate(block,'matched',ok['matched'])))
    summary=dict(histories=len(rows),feasible=sum(r['feasible'] for r in rows),
                 no_tags=sum(r['feasible'] and not r['tags'] for r in rows),
                 infeasible=[r['history'] for r in rows if not r['feasible']],
                 unqualified=[r['history'] for r in rows if r['feasible'] and not r['ok']],
                 refined=[r['history'] for r in refs if r['feasible'] and r['refined'] is not None],
                 audits=audits,arms=overall,blocks=blocks)
    save(study.REVIEW/'histories.json',rows)
    save(study.REVIEW/'summary.json',summary)
    for arm,r in overall.items():
        print(arm, r.get('counts'),r.get('sensitivity'),r.get('FPR'),r.get('wave_error'),r['pass_point'])
    print('Unqualified',summary['unqualified'],'refined',summary['refined'])


if __name__=='__main__':
    main()
