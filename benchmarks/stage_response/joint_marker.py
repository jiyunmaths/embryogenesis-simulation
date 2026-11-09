"""Unfitted joint-marker observable from frozen early model/data endpoints."""
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path
import sys
import time
import numpy as np
from scipy.stats import rankdata

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import endpoint_observation as eo
b=eo.b
SOURCE=b.BASE/'bounded-response-v1'
ROOT=b.BASE/'joint-marker-v1'
ALPHA=10.


def rho(x,y,tolerance=0.):
    x=np.asarray(x,float);y=np.asarray(y,float)
    if len(x)<5 or len(x)!=len(y) or not np.isfinite(x).all() or not np.isfinite(y).all():return None
    def ranks(v):
        if tolerance==0:return rankdata(v,method='average')
        order=np.argsort(v,kind='stable');r=np.empty(len(v));start=0
        while start<len(v):
            end=start+1
            while end<len(v) and v[order[end]]-v[order[start]]<=tolerance:end+=1
            r[order[start:end]]=(start+1+end)/2;start=end
        return r
    a=ranks(x);a-=a.mean();c=ranks(y);c-=c.mean()
    den=np.linalg.norm(a)*np.linalg.norm(c)
    return None if den==0 else float(np.clip(a@c/den,-1,1))


def sample_size(x,y,index):
    if len(x)<8:return dict(available=False,reason='fewer_than_eight_cells')
    rng=np.random.default_rng(np.random.SeedSequence([12081,index]));values=[];missing=0
    for _ in range(256):
        take=rng.choice(len(x),8,replace=False);v=rho(x[take],y[take])
        if v is None:missing+=1
        else:values.append(v)
    return dict(available=bool(values) and missing==0,mean_rho=float(np.mean(values)) if values else None,
                undefined_draws=missing,total_draws=256)


def experimental(rows):
    grouped=defaultdict(list)
    for r in rows:grouped[r['Embryo_ID']].append(r)
    out=[];profiles={}
    for idx,(embryo,rr) in enumerate(sorted(grouped.items())):
        x,y=b.arrays(rr)[0].T;v=rho(x,y);ranges=np.ptp(np.array([x,y]),axis=1)
        qualified=v is not None and len(x)>=5 and bool(np.all(ranges>1e-12))
        out.append(dict(embryo=embryo,experiment=rr[0]['Experiment'],arm=rr[0]['Treatment'],cells=len(x),
                        rho=v,ranges=ranges.tolist(),qualified=qualified,
                        reason=None if qualified else 'too_few_cells_or_constant_channel',subsample=sample_size(x,y,idx)))
        profiles[embryo]=np.array([x,y])
    return out,profiles


def modeled(saved):
    out=[];profiles={};idx=1000
    for fit in saved['fits']:
        if fit['excluded'] is None:continue
        path=SOURCE/('fold_'+fit['excluded']+'_references.npz')
        if b.digest(path)!=fit['references']['arrays_sha256']:raise ValueError('Changed frozen reference array')
        with np.load(path) as arrays:
            for row in fit['references']['rows']:
                values={};collapsed={};ranges={};raw={}
                for method in ['Radau','LSODA','BDF']:
                    key=row['embryo']+'_'+row['arm']+'_'+method;y=arrays[key][-1];n=(len(y)-1)//2
                    x,g=y[:n],y[n:2*n];raw[method]=np.array([x,g]);profiles[key]=raw[method]
                    values[method]=rho(x,g);collapsed[method]=rho(x,g,1e-7*ALPHA)
                    ranges[method]=[float(np.ptp(x)/ALPHA),float(np.ptp(g)/ALPHA)]
                reasons=[]
                if n<5 or any(min(v)<=1e-5 for v in ranges.values()):reasons.append('insufficient_cell_count_or_model_range')
                if any(v is None for v in values.values()) or any(v is None for v in collapsed.values()):reasons.append('undefined_rank')
                spread=None if any(v is None for v in values.values()) else max(values.values())-min(values.values())
                drift=None if any(v is None for v in values.values()) or any(v is None for v in collapsed.values()) else max(abs(values[k]-collapsed[k]) for k in values)
                if spread is not None and spread>.02:reasons.append('solver_rank_disagreement')
                if drift is not None and drift>.05:reasons.append('near_tie_rank_sensitivity')
                out.append(dict(embryo=row['embryo'],experiment=row['experiment'],arm=row['arm'],cells=n,
                    rho=values['Radau'],solver_rhos=values,collapsed_rhos=collapsed,ranges_over_alpha=ranges,
                    solver_spread=spread,tie_shift=drift,qualified=not reasons,reasons=reasons,
                    subsample=sample_size(*raw['Radau'],idx)))
                idx+=1
    return out,profiles


def group_mean(rows,experiment,arm,subsample=False):
    selected=[r for r in rows if r['experiment']==experiment and r['arm']==arm]
    if not selected:return None
    if any(not r['qualified'] for r in selected):return None
    if subsample:
        if any(not r['subsample']['available'] for r in selected):return None
        return float(np.mean([r['subsample']['mean_rho'] for r in selected]))
    return float(np.mean([r['rho'] for r in selected]))


def comparisons(model,observed,experiments,subsample=False):
    rows=[]
    for e in experiments:
        for arm in eo.ARMS:
            m=group_mean(model,e,arm,subsample);o=group_mean(observed,e,arm,subsample)
            error=None if m is None or o is None else m-o
            rows.append(dict(experiment=e,arm=arm,model_mean=m,observed_mean=o,error=error,
                evaluable=error is not None,within_budget=None if error is None else abs(error)<=.20))
    return rows


def assessment(rows,experiments):
    evaluable=all(r['evaluable'] for r in rows);effects=[]
    for e in experiments:
        c=next(r for r in rows if r['experiment']==e and r['arm']=='Control')
        t=next(r for r in rows if r['experiment']==e and r['arm']=='PD03_1')
        effects.append(dict(experiment=e,model_change=None if c['model_mean'] is None or t['model_mean'] is None else t['model_mean']-c['model_mean'],
                observed_change=None if c['observed_mean'] is None or t['observed_mean'] is None else t['observed_mean']-c['observed_mean']))
    metrics={}
    if evaluable:
        rng=np.random.default_rng(12082);draws=rng.integers(0,len(experiments),(10000,len(experiments)))
        for arm in eo.ARMS:
            rr=[next(r for r in rows if r['experiment']==e and r['arm']==arm) for e in experiments]
            error=np.abs([r['error'] for r in rr]);boot=np.mean(error[draws],axis=1)
            metrics[arm]=dict(MAE=float(error.mean()),maximum_error=float(error.max()),
                cluster_bootstrap_MAE_95=np.quantile(boot,[.025,.975]).tolist(),
                zero_baseline_MAE=float(np.mean([abs(r['observed_mean']) for r in rr])),
                negative_one_baseline_MAE=float(np.mean([abs(r['observed_mean']+1) for r in rr])))
    return dict(all_evaluable=evaluable,within_budget_count=sum(r['within_budget'] is True for r in rows),
                status='inconclusive' if not evaluable else ('passes_descriptive_budget' if all(r['within_budget'] for r in rows) else 'fails_descriptive_budget'),
                effects=effects,arm_metrics=metrics)


def run():
    ROOT.mkdir(parents=True,exist_ok=False)
    files=[Path(__file__),HERE/'JOINT_MARKER.md',HERE/'endpoint_observation.py',HERE/'observation_bridge.py',HERE/'protocol.json',
        HERE.parents[1]/'embryo/regulation.py',HERE.parents[1]/'tests/test_joint_marker.py',SOURCE/'result.json',SOURCE/'review.json',SOURCE/'registration.json']
    files += [b.INPUT/n for n in ['calibration_cells.json','preparation.json','split.json']]
    files += sorted(SOURCE.glob('fold_*_references.npz'))
    hashes={str(p):b.digest(p) for p in files}
    b.write_new(ROOT/'registration.json',dict(source_hashes=hashes,registered_utc=datetime.now(timezone.utc).isoformat(),late_evaluation_allowed=False))
    begin=time.monotonic();source=b.read(SOURCE/'result.json')
    if source['status']!='complete' or not source['numerical_passed']:raise ValueError('Incomplete or numerically unqualified source')
    if b.read(SOURCE/'review.json')['result_sha256']!=b.digest(SOURCE/'result.json'):raise ValueError('Source review mismatch')
    for p,h in b.read(SOURCE/'registration.json')['source_hashes'].items():
        if b.digest(p)!=h:raise ValueError('Source pins changed')
    rows,experiments,records,duplicates=eo.load_endpoints()
    data,exp_profiles=experimental(rows);model,model_profiles=modeled(source)
    unique=[];seen=set()
    for r in rows:
        key=tuple(sorted(r.items()))
        if key not in seen:unique.append(r);seen.add(key)
    dedup,_=experimental(unique)
    comp=comparisons(model,data,experiments);ss=comparisons(model,data,experiments,True);dd=comparisons(model,dedup,experiments)
    np.savez_compressed(ROOT/'profiles.npz',**{'experiment_'+k:v for k,v in exp_profiles.items()},
                        **{'model_'+k:v for k,v in model_profiles.items()})
    result=dict(status='complete',seconds=time.monotonic()-begin,cohort=dict(experimental_embryos=len(records),experimental_rows=len(rows),
            modeled_endpoints=len(model),modeled_starting_embryos=len({r['embryo'] for r in model}),litters=len(experiments),duplicate_rows=duplicates),
            model=model,experimental=data,deduplicated_experimental=dedup,comparisons=comp,assessment=assessment(comp,experiments),
            subsample_comparisons=ss,subsample_assessment=assessment(ss,experiments),deduplicated_comparisons=dd,
            deduplicated_assessment=assessment(dd,experiments),profiles_sha256=b.digest(ROOT/'profiles.npz'),
            numerical_rank_qualification_passed=all(r['qualified'] for r in model),late_outcomes_opened=False,
            experimental_noise_calibrated=False,new_dynamics_runs=0)
    if any(b.digest(p)!=h for p,h in hashes.items()):raise ValueError('Source changed during analysis')
    b.write_new(ROOT/'result.json',result)
    print(__import__('json').dumps({k:result[k] for k in ['status','seconds','cohort','assessment','numerical_rank_qualification_passed']},indent=2))


if __name__=='__main__':run()
