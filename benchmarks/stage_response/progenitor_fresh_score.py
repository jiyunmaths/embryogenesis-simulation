"""Recount prospectively sealed forecasts and evaluate the history-level evidence."""
from collections import Counter
import json

import numpy as np

from benchmarks.stage_response.progenitor_fold_forecast import BASE, ROOT, digest, save
from benchmarks.stage_response.progenitor_fresh_forecast import NAME, IDS
from benchmarks.stage_response.progenitor_repair import bands

REVIEW = ROOT/'archive/study-reviews/2026-11-23-progenitor-fresh-forecast'
RULES = ('final','ever_N','duration')


def confusion(rows, rule):
    counts = Counter()
    for row in rows:
        positive = row[rule] if rule == 'ever_N' else row[rule] == 'N'
        hit = row['observed'] == 'N'
        counts[('TP' if hit else 'FP') if positive else ('FN' if hit else 'TN')] += 1
    return [counts[k] for k in ('TP','FP','TN','FN')]


def rate(num, den):
    return num/den if den else None


def main():
    out = BASE/NAME
    forecasts = json.loads((out/'forecasts.json').read_text())
    checks = json.loads((out/'observations.json').read_text())
    seal = json.loads((out/'seal.json').read_text())
    if digest(out/'forecasts.json') != seal['sha256']:
        raise ValueError('Forecast checksum mismatch')
    rows, failures, history_scores = [], [], []
    arms = {(a['history'],a['op']): a for a in checks}
    for record in forecasts:
        h = record['history']
        folder = out/f'h{h:02}'
        with np.load(folder/'preparation.npz') as a:
            x = a['adapted'][:-3].reshape(-1,4)
            tags = np.flatnonzero(bands(x[:,0], x[:,1])=='C')
        for op in record['operations']:
            arm = arms[h,op]
            qualified = arm['ok'] and max(record['adaptation'].values()) <= 1e-9
            with np.load(folder/f'{op}-reference.npz') as a:
                end, keep = a['trace5'][-1,:-3].reshape(-1,4), a['keep']
            observed = dict(zip(map(int,keep), bands(end[:,0],end[:,1]), strict=True))
            predicted = [r for r in record['rows'] if r['op']==op]
            if sorted(r['cell'] for r in predicted) != list(tags):
                raise ValueError('Incomplete forecast roster')
            for r in predicted:
                code = str(observed[r['cell']])
                if arm['calls'][str(r['cell'])] != code:
                    raise ValueError('Scorer disagreement')
                rows.append(dict(**r, observed=code, qualified=qualified))
            if not qualified:
                failures.append([h,op,len(tags)])
        valid_n = [r for r in rows if r['history']==h and r['op']=='N' and r['qualified']]
        history_scores.append(dict(history=h, amplitude=record['amplitude'], counts=record['counts'],
                    feasible=record['operations'], primary={k:confusion(valid_n,k) for k in RULES}))
    save(REVIEW/'history_scores.json',history_scores)
    save(REVIEW/'cell_scores.json',rows)
    totals = np.array([[h['primary'][rule] for rule in RULES] for h in history_scores])
    counts = totals.sum(axis=0)
    metrics = {}
    for rule,(tp,fp,tn,fn) in zip(RULES,counts.tolist()):
        metrics[rule] = dict(TP=tp,FP=fp,TN=tn,FN=fn,sensitivity=rate(tp,tp+fn),FPR=rate(fp,tn+fp))
    rng = np.random.default_rng(2026112318)
    boot = totals[rng.integers(len(IDS),size=(4000,len(IDS)))].sum(axis=1)
    delta = {}
    for j,key in ((0,'sensitivity'),(1,'FPR')):
        base, now = boot[:,1],boot[:,2]
        denominator = base[:,0]+base[:,3] if j==0 else base[:,1]+base[:,2]
        good = denominator>0
        change = (now[good,j]-base[good,j])/denominator[good]
        delta[key] = dict(duration_minus_ever=(metrics['duration'][key]-metrics['ever_N'][key]
                    if metrics['ever_N'][key] is not None else None),
                    interval=np.percentile(change,[2.5,97.5]).tolist() if len(change) else None,
                    evaluable_draws=int(good.sum()))
    ops = {}
    for op in ['sham','G','N']:
        sl = [r for r in rows if r['op']==op and r['qualified']]
        ops[op] = dict(feasible=sum(op in r['operations'] for r in forecasts),
                    tagged_histories=len({r['history'] for r in sl}),tags=len(sl),
                    observed=dict(Counter(r['observed'] for r in sl)),
                    correct={k:sum(r[k]==r['observed'] for r in sl) for k in ('final','duration')},
                    fine_changes={k:sum(r[k]!=r['fine'][k] for r in sl) for k in RULES})
    unresolved = [r for r in rows if r['op']=='N' and not r['qualified']]
    # Bounds over every possible positive/negative assignment of unresolved tags.
    # Since duration positives are a subset of ever positives, each unresolved
    # tag belongs to exactly one of three groups.
    groups = Counter((r['ever_N'],r['duration']=='N') for r in unresolved)
    t,e,d = counts
    possible = set()
    for both in range(groups[True,True]+1):
        for ever in range(groups[True,False]+1):
            for neither in range(groups[False,False]+1):
                ever_fp = int(e[1])+groups[True,True]+groups[True,False]-both-ever
                dur_fp = int(d[1])+groups[True,True]-both
                positives = int(e[0]+e[3])+both+ever+neither
                if ever_fp and positives:
                    possible.add(bool(3*dur_fp<=2*ever_fp and
                                      10*(int(e[0]-d[0])+ever)<=positives))
                else:
                    possible.add(None)
    summary = dict(seal=seal, histories=len(history_scores), roster=sum(r['counts']['C'] for r in forecasts),
        histories_without_tags=sum(r['counts']['C']==0 for r in forecasts),
        hist_with_N_positive=int(sum(totals[:,0,0]+totals[:,0,3]>0)),
        hist_with_N_negative=int(sum(totals[:,0,1]+totals[:,0,2]>0)),
        qualified_arms=len(checks)-len(failures), arms=len(checks), failed_arms=failures,
        maximum_path_error=max(a['path_error'] for a in checks),
        maximum_adaptation_error=max(a['pre_error'] for a in checks),
        maximum_budget=max(max(a['budget'] for a in checks),max(r['adaptation']['budget'] for r in forecasts)),
        maximum_slack=max(max(a['slack'] for a in checks),max(r['adaptation']['slack'] for r in forecasts)),
        operations=ops, primary=metrics, differences=delta,
        possible_primary_decisions=sorted(possible,key=str), unresolved_primary=len(unresolved))
    save(REVIEW/'summary.json',summary)
    print(json.dumps(summary,indent=2))


if __name__=='__main__':
    main()
