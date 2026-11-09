"""Joint fraction/rank constraints with unchanged shared-ligand dynamics."""
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime, timezone
from pathlib import Path
import sys
import time
import traceback
import numpy as np
from numba import njit

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import bounded_response as br
import joint_marker as jm
b=br.bridge
CONFIG=HERE/'transient_feasibility_protocol.json'


def grids(cfg):
    rates=np.r_[np.geomspace(.0002,.02,cfg['early_clock_points'],endpoint=False),np.geomspace(.02,1.,cfg['old_range_clock_points'])]
    signals=np.unique(np.r_[np.geomspace(.0001,1.,cfg['log_signal_points']),np.linspace(.3,1.,cfg['linear_signal_points'])])
    return rates,signals


@njit(cache=False)
def ranks(v,tolerance):
    order=np.argsort(v);out=np.empty(len(v));start=0
    while start<len(v):
        end=start+1
        while end<len(v) and v[order[end]]-v[order[start]]<=tolerance:end+=1
        for i in range(start,end):out[order[i]]=(start+1+end)/2
        start=end
    return out


@njit(cache=False)
def rank_corr(x,y,tolerance):
    a=ranks(x,tolerance);c=ranks(y,tolerance);a-=a.mean();c-=c.mean()
    den=np.sqrt(np.sum(a*a)*np.sum(c*c))
    return np.nan if den==0 else max(-1.,min(1.,np.sum(a*c)/den))


@njit(cache=False)
def observables(states,ncut,gcut,alpha):
    n=(states.shape[1]-1)//2;out=np.empty((len(states),3))
    for i in range(len(states)):
        N=states[i,:n];G=states[i,n:2*n]
        raw=rank_corr(N,G,0.);tied=rank_corr(N,G,1e-7*alpha)
        valid=n>=5 and (N.max()-N.min())/alpha>1e-5 and (G.max()-G.min())/alpha>1e-5 and np.isfinite(raw) and np.isfinite(tied) and abs(raw-tied)<=.05
        out[i,0]=np.sum((N>ncut)&(G<gcut))/n;out[i,1]=raw;out[i,2]=1. if valid else 0.
    return out


def aggregate(per_embryo,groups,experiments):
    # dimensions: embryo, clock, reception, arm, fraction/rho/qualification
    out=[]
    for e in experiments:
        values=per_embryo[[i for i,g in enumerate(groups) if g['experiment']==e]]
        means=values.mean(axis=0)
        means[...,2]=np.all(values[...,2]==1,axis=0)
        out.append(means)
    return np.asarray(out)


def scores(predicted,initial,observed,initial_target,indices):
    p=predicted[indices];t=observed[indices,None,None,:,:]
    arm=np.max(abs(p[...,0]-t[...,0]),axis=(0,3))/.1
    effect=np.max(abs((p[:,:,:,1,0]-p[:,:,:,0,0])-(t[:,:,:,1,0]-t[:,:,:,0,0])),axis=0)/.1
    init=float(np.max(abs(initial[indices]-initial_target[indices])))/.1
    frac=np.maximum(np.maximum(arm,effect),init)
    corr=np.max(abs(p[...,1]-t[...,1]),axis=(0,3))/.2
    valid=np.all(p[...,2]==1,axis=(0,3)) & np.isfinite(corr)
    total=np.where(valid,np.maximum(frac,corr),np.inf)
    return total,frac,corr,valid


def choose(score):
    if not np.isfinite(score).any():return None
    ties=np.argwhere(score==np.min(score));center=(np.array(score.shape)-1)/2
    return tuple(map(int,min(ties,key=lambda x:(float(np.sum((x-center)**2)),*x))))


def family(job,cells,records,experiments,cfg,root):
    key,excluded,widths=job;start=time.monotonic();training=[e for e in experiments if e!=excluded]
    mapping=b.fit([r for r in cells if r['Xpoint']=='sp' and r['Experiment'] in training])
    groups=br.make_groups(cells,records,mapping,widths);rates,signals=grids(cfg);nc,gc=b.model_cuts()
    per=np.empty((len(groups),len(rates),len(signals),2,3));initial=[]
    for gi,g in enumerate(groups):
        times=rates*g['hours'];control=observables(br.integrate(g,1.,times,cfg),nc,gc,10.)
        per[gi,:,:,0,:]=control[:,None,:]
        initial.append(float(br.fraction(g['y0'])[0]))
        for ri,r in enumerate(signals):
            per[gi,:,ri,1,:]=control if r==1. else observables(br.integrate(g,r,times,cfg),nc,gc,10.)
    predicted=aggregate(per,groups,experiments)
    initial=np.array([np.mean([initial[i] for i,g in enumerate(groups) if g['experiment']==e]) for e in experiments])
    np.savez_compressed(root/(key+'.npz'),per_embryo=per,predicted=predicted,initial=initial,rates=rates,signals=signals)
    meta=dict(key=key,excluded=excluded,widths=list(widths),training=training,mapping=mapping,
              groups=[{k:g[k] for k in ['embryo','experiment','hours']} for g in groups],seconds=time.monotonic()-start,
              grid_sha256=b.digest(root/(key+'.npz')))
    br.write(root/(key+'.json'),meta);return meta


def target_arrays(targets,rank_rows,experiments):
    out=np.empty((len(experiments),2,2))
    for ei,e in enumerate(experiments):
        for ai,a in enumerate(['Control','PD03_1']):
            out[ei,ai]=[targets[e][a],next(r['observed_mean'] for r in rank_rows if r['experiment']==e and r['arm']==a)]
    return out,np.array([targets[e]['initial'] for e in experiments])


def reference(candidate,cells,records,experiments,cfg,root,label):
    meta=candidate['family'];rate,r=candidate['parameters'];groups=br.make_groups(cells,records,meta['mapping'],meta['widths'])
    arrays={};per=np.empty((len(groups),1,1,2,3));rows=[];nc,gc=b.model_cuts()
    for gi,g in enumerate(groups):
        times=np.linspace(0,g['hours']*rate,13)
        for ai,(arm,reception) in enumerate([('Control',1.),('PD03_1',r)]):
            sols={m:br.integrate(g,reception,times,cfg,m) for m in ['LSODA','Radau','BDF']}
            obs={m:observables(y[-1:],nc,gc,10.)[0] for m,y in sols.items()}
            state_error=max(float(np.max(abs(y-sols['Radau'])))/10 for y in sols.values())
            fractions=[v[0] for v in obs.values()];rhos=[v[1] for v in obs.values()]
            rank_ok=all(v[2]==1 for v in obs.values()) and all(np.isfinite(v) for v in rhos) and max(rhos)-min(rhos)<=.02
            finite_rhos={m:float(v[1]) if np.isfinite(v[1]) else None for m,v in obs.items()}
            rows.append(dict(embryo=g['embryo'],experiment=g['experiment'],arm=arm,state_scaled_error=state_error,
                fractions={m:float(v[0]) for m,v in obs.items()},rhos=finite_rhos,rank_qualified=bool(rank_ok),
                state_fraction_passed=state_error<=cfg['limits']['state_scaled'] and max(fractions)-min(fractions)<=1e-8))
            per[gi,0,0,ai]=obs['Radau'];per[gi,0,0,ai,2]=rank_ok
            for m,y in sols.items():arrays[g['embryo']+'_'+arm+'_'+m]=y
    np.savez_compressed(root/(label+'_references.npz'),**arrays)
    return aggregate(per,groups,experiments),rows,b.digest(root/(label+'_references.npz'))


def descriptive(pred,initial,target,itarget,experiments,indices):
    rows=[]
    for i in indices:
        item=dict(experiment=experiments[i],initial_error=float(initial[i]-itarget[i]),arms={})
        for ai,a in enumerate(['Control','PD03_1']):
            item['arms'][a]=dict(predicted_fraction=float(pred[i,0,0,ai,0]),observed_fraction=float(target[i,ai,0]),
                predicted_rho=float(pred[i,0,0,ai,1]) if np.isfinite(pred[i,0,0,ai,1]) else None,
                observed_rho=float(target[i,ai,1]),rank_qualified=bool(pred[i,0,0,ai,2]))
        item['effect_error']=float((pred[i,0,0,1,0]-pred[i,0,0,0,0])-(target[i,1,0]-target[i,0,0]))
        rows.append(item)
    score,frac,corr,valid=scores(pred,initial,target,itarget,indices)
    return dict(rows=rows,rank_qualified=bool(valid[0,0]),fraction_score=float(frac[0,0]),
                rank_score=float(corr[0,0]) if np.isfinite(corr[0,0]) else None,
                joint_score=float(score[0,0]) if np.isfinite(score[0,0]) else None,
                joint_passed=bool(score[0,0]<=1))


def summarize(families,cells,records,experiments,cfg,root,targets,rank_result):
    target,itarget=target_arrays(targets,rank_result['comparisons'],experiments)
    unique=[];seen=set()
    for row in cells:
        key=tuple(sorted(row.items()))
        if key not in seen:unique.append(row);seen.add(key)
    dedup,dinit=target_arrays(br.old.target_fractions(unique,records),rank_result['deduplicated_comparisons'],experiments)
    rates,signals=grids(cfg);out=[]
    for excluded in [None]+experiments:
        train=[i for i,e in enumerate(experiments) if e!=excluded];test=list(range(len(experiments))) if excluded is None else [experiments.index(excluded)]
        candidates=[];family_reports=[]
        for f in families:
            if f['excluded']!=excluded:continue
            with np.load(root/(f['key']+'.npz')) as d:p=d['predicted'];initial=d['initial']
            score,frac,corr,valid=scores(p,initial,target,itarget,train);ij=choose(score)
            item=dict(widths=f['widths'],key=f['key'],rank_eligible=int(valid.sum()),fraction_feasible=int(np.sum(frac<=1)),
                rank_feasible=int(np.sum(valid & (corr<=1))),joint_feasible=int(np.sum(score<=1)),
                best_fraction_score=float(frac.min()),best_rank_score=float(corr[valid].min()) if valid.any() else None,
                best_joint_score=None if ij is None else float(score[ij]))
            family_reports.append(item)
            if ij is not None:candidates.append(dict(family=f,score=float(score[ij]),indices=list(ij),
                 parameters=[float(rates[ij[0]]),float(signals[ij[1]])],old_clock_range=bool(rates[ij[0]]>=.02),
                 boundary=bool(ij[0] in [0,len(rates)-1] or ij[1] in [0,len(signals)-1])))
        label='full' if excluded is None else 'fold_'+excluded
        br.write(root/'status.json',dict(stage='references',current=label,completed_fits=len(out),of=5))
        if not candidates:
            item=dict(excluded=excluded,selected=None,families=family_reports,reason='no_rank_eligible_training_candidate')
        else:
            center=(np.array([len(rates),len(signals)])-1)/2
            chosen=min(candidates,key=lambda c:(c['score'],float(np.sum((np.array(c['indices'])-center)**2)),*c['indices'],*c['family']['widths']))
            with np.load(root/(chosen['family']['key']+'.npz')) as d:
                i,j=chosen['indices'];grid=d['predicted'][:,i:i+1,j:j+1].copy();initial=d['initial'].copy()
            p,refs,h=reference(chosen,cells,records,experiments,cfg,root,label)
            grid_match=bool(np.max(abs(p[...,0]-grid[...,0]))<=1e-8 and
                            np.allclose(p[...,1],grid[...,1],rtol=0,atol=.02,equal_nan=True))
            item=dict(excluded=excluded,selected=chosen,families=family_reports,reference_rows=refs,reference_arrays_sha256=h,
                grid_reproduced=grid_match,state_fraction_passed=all(r['state_fraction_passed'] for r in refs),
                all_reference_ranks_qualified=all(r['rank_qualified'] for r in refs),
                training=descriptive(p,initial,target,itarget,experiments,train),
                test=descriptive(p,initial,target,itarget,experiments,test),
                deduplicated_test=descriptive(p,initial,dedup,dinit,experiments,test))
        br.write(root/(label+'_assessment.json'),item);out.append(item)
    baseline=[]
    for f in out[1:]:
        e=f['excluded'];training=[ee for ee in experiments if ee!=e]
        effects=[targets[ee]['PD03_1']-targets[ee]['Control'] for ee in training]
        hours={ee:next(r['exposure_hours'] for r in records if r['Experiment']==ee) for ee in experiments}
        coeff=np.linalg.lstsq(np.array([[1.,hours[ee]] for ee in training]),effects,rcond=None)[0]
        baseline.append(dict(experiment=e,observed=targets[e]['PD03_1']-targets[e]['Control'],zero=0.,
                             constant=float(np.mean(effects)),duration=float(np.clip(coeff@[1.,hours[e]],-1,1))))
    cv=[r for f in out[1:] if f['selected'] is not None for r in f['test']['rows']]
    rank_metrics={}
    for arm in ['Control','PD03_1']:
        eligible=[r['arms'][arm] for r in cv if r['arms'][arm]['rank_qualified']]
        rank_metrics[arm]=dict(qualified_litters=len(eligible),complete=len(eligible)==4,
            MAE=float(np.mean([abs(r['predicted_rho']-r['observed_rho']) for r in eligible])) if len(eligible)==4 else None,
            zero_baseline_MAE=float(np.mean([abs(r['observed_rho']) for r in eligible])) if len(eligible)==4 else None,
            negative_one_baseline_MAE=float(np.mean([abs(-1-r['observed_rho']) for r in eligible])) if len(eligible)==4 else None)
    return dict(fits=out,training_passed=out[0]['selected'] is not None and out[0]['training']['joint_passed'],
                cross_validation_passed=all(f['selected'] is not None and f['test']['joint_passed'] for f in out[1:]),
                selected_state_fraction_passed=all(f.get('state_fraction_passed',False) and f.get('grid_reproduced',False) for f in out),
                all_selected_ranks_qualified=all(f.get('all_reference_ranks_qualified',False) for f in out),
                cv_effect_MAE=float(np.mean([abs(r['effect_error']) for r in cv])) if len(cv)==4 else None,
                baselines=baseline,baseline_effect_MAE={a:float(np.mean([abs(r[a]-r['observed']) for r in baseline])) for a in ['zero','constant','duration']},
                cv_rank_metrics=rank_metrics)


def run():
    cfg=b.read(CONFIG);root=Path(cfg['root']);root.mkdir(parents=True,exist_ok=False)
    sources=[Path(__file__),CONFIG,HERE/'TRANSIENT_FEASIBILITY.md',HERE/'bounded_response.py',HERE/'calibrate.py',HERE/'benchmark.py',
             HERE/'observation_bridge.py',HERE/'joint_marker.py',HERE/'endpoint_observation.py',HERE/'protocol.json',
             HERE.parents[1]/'embryo/regulation.py',HERE.parents[1]/'tests/test_transient_feasibility.py']
    sources += [b.INPUT/n for n in ['preparation.json','calibration_cells.json','calibration_embryos.json','split.json']]
    sources += [jm.ROOT/n for n in ['result.json','review.json','registration.json']]
    hashes={str(p):b.digest(p) for p in sources};rates,signals=grids(cfg)
    b.write_new(root/'registration.json',dict(config=cfg,source_hashes=hashes,registered_utc=datetime.now(timezone.utc).isoformat(),
                    rates=rates.tolist(),signals=signals.tolist()))
    begin=time.monotonic()
    try:
        rank_result=b.read(jm.ROOT/'result.json')
        if b.read(jm.ROOT/'review.json')['result_sha256']!=b.digest(jm.ROOT/'result.json'):raise ValueError('Rank source review mismatch')
        for p,h in b.read(jm.ROOT/'registration.json')['source_hashes'].items():
            if b.digest(p)!=h:raise ValueError('Rank input pin changed')
        cells,records,experiments=br.old.load_inputs(cfg);targets=br.old.target_fractions(cells,records)
        jobs=[(('full' if e is None else 'fold_'+e)+f'_w{i}{j}',e,(wn,wg)) for e in [None]+experiments
              for i,wn in enumerate(cfg['width_factors']) for j,wg in enumerate(cfg['width_factors'])]
        br.write(root/'status.json',dict(stage='grid',completed=0,of=len(jobs),grid_shape=[len(rates),len(signals)],workers=cfg['workers']))
        families=[]
        with ProcessPoolExecutor(max_workers=cfg['workers']) as pool:
            pending=[pool.submit(family,job,cells,records,experiments,cfg,root) for job in jobs]
            for future in as_completed(pending):
                f=future.result();families.append(f)
                br.write(root/'status.json',dict(stage='grid',completed=len(families),of=len(jobs),elapsed_seconds=time.monotonic()-begin,last=f['key'],last_family_seconds=f['seconds']))
                print(f"{len(families)}/{len(jobs)} {f['key']} {f['seconds']:.1f}s",flush=True)
        result=summarize(families,cells,records,experiments,cfg,root,targets,rank_result)
        if any(b.digest(p)!=h for p,h in hashes.items()):raise ValueError('Source changed')
        result.update(status='complete',seconds=time.monotonic()-begin,late_outcomes_opened=False)
        b.write_new(root/'result.json',result)
        br.write(root/'status.json',{k:v for k,v in result.items() if k not in ['fits','baselines']})
        print(__import__('json').dumps(b.read(root/'status.json'),indent=2),flush=True)
    except Exception:
        br.write(root/'failure.json',dict(traceback=traceback.format_exc(),seconds=time.monotonic()-begin));raise


if __name__=='__main__':run()
