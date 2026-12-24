"""Score sealed marker calls and ligand curves with the full-system reference."""
import json

import numpy as np

from benchmarks.stage_response import progenitor_snapshot_forecast as study
from benchmarks.stage_response.progenitor_fold_forecast import BASE, predict, save

RULES = (*study.METHODS,'direct','supplied')


def confusion(actual, forecast):
    positive, called = actual=='N', forecast=='N'
    return [int(np.sum(x)) for x in (positive&called, ~positive&called,
                                      ~positive&~called, positive&~called)]


def ratio(n, d):
    return float(n/d) if d else None


def interval(values):
    values = np.asarray(values)
    values = values[np.isfinite(values)]
    return np.percentile(values,[2.5,97.5]).tolist() if len(values) else None


def ligand_errors(wave, actual, f0):
    delta = (wave-actual)/f0
    early = study.T<=100
    return dict(early=float(np.trapezoid(abs(delta[early]),study.T[early])/100),
                minimum=float(abs(min(wave)-min(actual))/f0),
                maximum=float(abs(max(wave)-max(actual))/f0), final=float(abs(delta[-1])))


def main():
    out = BASE/study.NAME
    forecasts = study.verify_seal(out)
    checks = { (r['history'],r['op']):r for r in json.loads((out/'checks.json').read_text()) }
    histories,tag_rows,gain_errors = [],[],[]
    boundary_count = 0
    for record in forecasts:
        h=record['history']
        folder=out/f'h{h}'
        with np.load(folder/'forecast.npz') as f, np.load(folder/'truth_start.npz') as start:
            gains,estimated = start['gain'],f['inferred']
            gain_errors.extend(abs(estimated/gains-1))
            boundary_count += int(f['boundary'].sum())
            for op in record['ops']:
                check = checks[h,op]
                with np.load(folder/f'{op}-reference.npz') as ref:
                    ref_trace,keep = ref['radau'],ref['keep']
                end = ref_trace[-1,:-3].reshape(-1,4)
                observed = study.parent.model.bands(end[:,0],end[:,1])
                ligand = ref_trace[:,-3]
                f0=float(f['f0'])
                waves={k:f[f'{op}_{k}'] for k in study.METHODS}
                errors={k:ligand_errors(w,ligand,f0) for k,w in waves.items()}
                rows = {r['cell']:r for r in record['calls'] if r['op']==op}
                if set(rows)!=set(np.flatnonzero(f['roster']=='C')):
                    raise ValueError('Incomplete tagged roster')
                arm=[]
                for j,cell in enumerate(keep):
                    if cell not in rows:
                        continue
                    r = rows[cell]
                    rebuilt = {k:predict(study.T,w,estimated[cell],16.)['duration'] for k,w in waves.items()}
                    direct = f[f'{op}_reduced'][-1,:-1].reshape(-1,2)[j]
                    if any(v!=r[k] for k,v in rebuilt.items()) or study.parent.model.bands(*direct).item()!=r['direct']:
                        raise ValueError('Stored call disagrees with sealed arrays')
                    supplied = predict(study.T,ligand,gains[cell],16.)['duration']
                    arm.append(dict(**r,history=h,observed=str(observed[j]),supplied=supplied,qualified=check['ok']))
                tag_rows.extend(arm)
                actual=np.array([r['observed'] for r in arm],dtype=str)
                counts,correct={},{}
                for k in RULES:
                    called=np.array([r[k] for r in arm],dtype=str)
                    counts[k]=confusion(actual,called)
                    correct[k]=int(sum(called==actual))
                histories.append(dict(history=h,op=op,qualified=check['ok'],tags=len(arm),errors=errors,
                    confusion=counts,exact=correct,observed={c:int(sum(actual==c)) for c in 'NGCO'}))
    save(study.REVIEW/'histories.json',histories)
    save(study.REVIEW/'cells.json',tag_rows)
    ops={}
    rng=np.random.default_rng(2026112319)
    for op in ('sham','G','N'):
        group=[r for r in histories if r['op']==op and r['qualified']]
        if not group:
            ops[op]=None
            continue
        draws=rng.integers(len(group),size=(4000,len(group)))
        waves={}
        for k in study.METHODS:
            waves[k]={name:float(np.mean([r['errors'][k][name] for r in group]))
                      for name in ('early','minimum','maximum','final')}
        fixed=np.array([r['errors']['fixed']['early'] for r in group])
        dynamic=np.array([r['errors']['dynamic']['early'] for r in group])
        improvement=interval((fixed-dynamic)[draws].mean(axis=1))
        metrics={}
        for k in RULES:
            table=np.array([r['confusion'][k] for r in group])
            tp,fp,tn,fn=table.sum(axis=0).tolist()
            bt,bf,bn,bm=table[draws].sum(axis=1).T
            with np.errstate(invalid='ignore',divide='ignore'):
                sens_ci=interval(bt/(bt+bm))
                fpr_ci=interval(bf/(bf+bn))
            metrics[k]=dict(TP=tp,FP=fp,TN=tn,FN=fn,sensitivity=ratio(tp,tp+fn),FPR=ratio(fp,tn+fp),
                 sensitivity_interval=sens_ci,FPR_interval=fpr_ci,correct=sum(r['exact'][k] for r in group))
        ops[op]=dict(histories=len(group),tags=sum(r['tags'] for r in group),waves=waves,metrics=metrics,
            positive_histories=sum(r['observed']['N']>0 for r in group),tagged_histories=sum(r['tags']>0 for r in group),
            observed={c:sum(r['observed'][c] for r in group) for c in 'NGCO'},early_improvement_interval=improvement)
    primary=ops['N']
    verified=all(a['ok'] for a in checks.values() if a['op']=='N')
    wave_pass=cell_pass=None
    if primary and verified:
        w,m=primary['waves'],primary['metrics']['dynamic']
        if w['fixed']['early']>0:
            wave_pass=w['dynamic']['early']<=.025 and w['dynamic']['early']<=.75*w['fixed']['early']
        if primary['positive_histories']>=5 and m['FPR'] is not None:
            cell_pass=m['sensitivity']>=.8 and m['FPR']<=.15
    audit=list(checks.values())
    summary=dict(histories=len(forecasts),tagged_histories=sum('C' in r['roster'] for r in forecasts),
        unique_tags=sum(r['roster'].count('C') for r in forecasts),arms=len(audit),
        failed=[[r['history'],r['op']] for r in audit if not r['ok']],wave_pass=wave_pass,cell_pass=cell_pass,
        inferred_gain=dict(boundary=boundary_count,total=len(gain_errors),max_relative_error=float(max(gain_errors)),
                           median_relative_error=float(np.median(gain_errors))),
        full_path_error=max(r['path_error'] for r in audit),budget=max(r['budget'] for r in audit),
        reduced_path_error=max(r['reduced_error'] for r in audit if r['reduced_error'] is not None),
        operations=ops)
    save(study.REVIEW/'summary.json',summary)
    print(json.dumps({k:v for k,v in summary.items() if k!='operations'},indent=2))
    for op,arm in ops.items():
        if arm:
            print(op,arm['tags'],arm['observed'],'early errors',[arm['waves'][k]['early'] for k in study.METHODS])
            print({k:(v['TP'],v['FP'],v['FN'],v['correct']) for k,v in arm['metrics'].items()})


if __name__=='__main__':
    main()
