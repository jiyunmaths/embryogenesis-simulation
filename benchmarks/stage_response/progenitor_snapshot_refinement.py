"""Resolve the single reference path disagreement with the sealed forecast intact."""
import argparse
import json
import warnings

import numpy as np
from scipy.integrate import ODEintWarning, odeint, solve_ivp

from benchmarks.stage_response import progenitor_snapshot_forecast as s
from benchmarks.stage_response.progenitor_fold_forecast import digest, predict, save
from benchmarks.stage_response.progenitor_snapshot_score import confusion, interval, ligand_errors

HISTORY=57
REF='N-reference-refined.npz'


def tight(pool,y,t,method):
    opts=dict(rtol=1e-13,atol=1e-15)
    if method=='Radau':
        sol=solve_ivp(pool.rhs,(t[0],t[-1]),y,t_eval=t,jac=pool.jac,method=method,max_step=2.,**opts)
        if not sol.success:
            raise RuntimeError(sol.message)
        return sol.y.T
    with warnings.catch_warnings():
        warnings.simplefilter('error',ODEintWarning)
        return odeint(pool.rhs,y,t,tfirst=True,Dfun=pool.jac,hmax=2.,mxstep=20000,**opts)


def run():
    out=s.BASE/s.NAME
    s.verify_seal(out)
    folder=out/f'h{HISTORY}'
    if (folder/REF).exists():
        raise FileExistsError(REF)
    with np.load(folder/'truth_start.npz') as a, np.load(folder/'forecast.npz') as f:
        start,gain,roster,keep=a['start'],a['gain'],f['roster'],f['N_keep']
    full=s.parent.pool_for(gain)
    checks=[]
    pres,paths={},{}
    for method in ('LSODA','Radau'):
        pres[method]=tight(full,start,np.arange(0.,601.,5.),method)
        adapted=pres[method][-1]
        labs=s.parent.classify(adapted[:-3].reshape(-1,4))
        if not np.array_equal(labs,roster) or not np.array_equal(keep,s.parent.operations(labs)['N']):
            raise ValueError('Changed roster')
        pool,y=s.parent.arm_start(adapted,gain,keep)
        paths[method]=tight(pool,y,s.T,method)
        checks.extend([s.parent.quality(full,pres[method],start),s.parent.quality(pool,paths[method],y)])
    error=float(np.max(abs(paths['LSODA'][:,:-2]-paths['Radau'][:,:-2])/pool.units))
    pre_error=float(np.max(abs(pres['LSODA'][:,:-2]-pres['Radau'][:,:-2])/full.units))
    stable=all(s.parent.valid_window(pool,x[a:b]) for x in paths.values() for a,b in ((460,481),(500,521)))
    observed=s.parent.classify(paths['Radau'][-1,:-3].reshape(-1,4))
    agreed=np.array_equal(observed,s.parent.classify(paths['LSODA'][-1,:-3].reshape(-1,4)))
    with np.load(folder/'N-reference.npz') as f:
        original=np.array_equal(observed,s.parent.classify(f['radau'][-1,:-3].reshape(-1,4)))
    budget=max(c['budget'] for c in checks)
    slack=max(c['slack'] for c in checks)
    good=bool(max(error,pre_error)<=1e-6 and max(budget,slack)<=1e-9 and stable and agreed and original)
    np.savez_compressed(folder/REF,keep=keep,radau=paths['Radau'],lsoda=paths['LSODA'])
    save(folder/'refinement.json',dict(ok=good,error=error,pre_error=pre_error,budget=budget,slack=slack,
        settled=bool(stable),agreed=bool(agreed),original_agreement=bool(original),sha256=digest(folder/REF)))
    print((folder/'refinement.json').read_text())


def recount():
    out=s.BASE/s.NAME
    records=s.verify_seal(out)
    check=json.loads((out/f'h{HISTORY}'/'refinement.json').read_text())
    if not check['ok'] or digest(out/f'h{HISTORY}'/REF)!=check['sha256']:
        raise ValueError('Refinement failed')
    old=json.loads((s.REVIEW/'histories.json').read_text())
    if [(r['history'],r['op']) for r in old if not r['qualified']]!=[(HISTORY,'N')]:
        raise ValueError('Unexpected qualification roster')
    tagrows=[]
    for r in records:
        folder=out/f'h{r["history"]}'
        item=next(z for z in old if z['history']==r['history'] and z['op']=='N')
        fil=REF if r['history']==HISTORY else 'N-reference.npz'
        with np.load(folder/fil) as ref, np.load(folder/'forecast.npz') as f, np.load(folder/'truth_start.npz') as start:
            path,keep=ref['radau'],ref['keep']
            state=path[-1,:-3].reshape(-1,4)
            actual=s.parent.model.bands(state[:,0],state[:,1])
            cs=[v for v in r['calls'] if v['op']=='N']
            obs=np.array([actual[np.flatnonzero(keep==v['cell']).item()] for v in cs],dtype=str)
            analytic=[predict(s.T,path[:,-3],start['gain'][v['cell']],16.)['duration'] for v in cs]
            for j,v in enumerate(cs):
                tagrows.append(dict(**v,history=r['history'],observed=str(obs[j]),supplied=analytic[j]))
            item['errors']={k:ligand_errors(f['N_'+k],path[:,-3],float(f['f0'])) for k in s.METHODS}
            for k in (*s.METHODS,'direct','supplied'):
                predictions=np.array(analytic if k=='supplied' else [v[k] for v in cs],dtype=str)
                item['confusion'][k]=confusion(obs,predictions)
                item['exact'][k]=int(np.sum(obs==predictions))
            item['observed']={c:int(sum(obs==c)) for c in 'NGCO'}
            item['qualified']=True
    save(s.REVIEW/'refined_histories.json',old)
    save(s.REVIEW/'refined_primary_cells.json',tagrows)
    primary=[r for r in old if r['op']=='N']
    # Match the preregistered sequence of the three arm-level bootstrap draws.
    rng=np.random.default_rng(2026112319)
    for op in ('sham','G','N'):
        n=sum(r['op']==op for r in old)
        draws=rng.integers(n,size=(4000,n))
    wave={k:{key:np.mean([r['errors'][k][key] for r in primary]).item()
             for key in ('early','minimum','maximum','final')} for k in s.METHODS}
    dif=np.array([r['errors']['fixed']['early']-r['errors']['dynamic']['early'] for r in primary])
    metrics={}
    for k in (*s.METHODS,'direct','supplied'):
        counts=np.array([r['confusion'][k] for r in primary])
        tp,fp,tn,fn=counts.sum(axis=0).tolist()
        bt,bf,bn,bm=counts[draws].sum(axis=1).T
        with np.errstate(invalid='ignore',divide='ignore'):
            metrics[k]=dict(TP=tp,FP=fp,TN=tn,FN=fn,sensitivity=tp/(tp+fn),FPR=fp/(fp+tn),
                sensitivity_interval=interval(bt/(bt+bm)),FPR_interval=interval(bf/(bf+bn)),
                exact=sum(r['exact'][k] for r in primary))
    witnesses=sum(r['observed']['N']>0 for r in primary)
    m=metrics['dynamic']
    result=dict(refinement=check,qualified_arms=len(old),primary_histories=len(primary),positive_histories=witnesses,
        tags=len(tagrows),wave_pass=wave['dynamic']['early']<=min(.025,.75*wave['fixed']['early']),
        cell_pass=witnesses>=5 and m['sensitivity']>=.8 and m['FPR']<=.15,waves=wave,metrics=metrics,
        early_improvement_interval=interval(dif[draws].mean(axis=1)))
    save(s.REVIEW/'refined_summary.json',result)
    print(json.dumps(result,indent=2))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('action',choices=('run','recount'))
    if p.parse_args().action=='run':
        run()
    else:
        recount()
