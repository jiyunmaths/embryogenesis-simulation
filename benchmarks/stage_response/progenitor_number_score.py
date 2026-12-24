"""Verify edited populations, then pair each focal cell with its own controls."""
import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor, wait, FIRST_COMPLETED
import gzip
import json
from pathlib import Path
import time

import numpy as np
from scipy.integrate import solve_ivp

from benchmarks.stage_response import progenitor_number as run
from embryo.reporting import write_json

check=run.check
classify=run.audit.classify
METRICS=('stable','G','N','both')


def read_json(path):
    return json.loads(path.read_text())


def native_rows():
    native=defaultdict(dict)
    with gzip.open(run.NATIVE,'rt') as stream:
        for line in stream:
            row=json.loads(line)
            if row['receiver']=='native':
                native[row['spread'],row['history']][row['cell_id']]=row
    return native


def references(native):
    selected=set()
    for s in range(3):
        for single in (True,False):
            selected.add((s,min(h for (spread,h),cells in native.items() if s==spread and (len(cells)==1)==single)))
    return selected


def reference(cells,ligand,y0,ts):
    pool=run.model.X.Pool(cells,ligand)
    sol=solve_ivp(pool.rhs,(float(ts[0]),float(ts[-1])),y0,t_eval=ts,method='Radau',jac=pool.jac,
                  rtol=1e-11,atol=1e-13,max_step=10.)
    check(sol.success and np.array_equal(sol.t,ts),'reference solve')
    return sol.y.T


def assess(task):
    folder,s,h,native,do_ref=task
    dest=folder/f's{s}-h{h}'
    record=read_json(dest/'done.json')
    x,gain,levels,labels=run.load_spread(s)
    host=np.arange(16*h,16*h+16)
    tags=host[labels[host]=='C']
    prod=run.ligand_production(run.model.ligand(),x[:,1])
    targets,specs=run.design(s,h,labels,prod)
    for op in 'GN':
        check(np.array_equal(record['targets'][op],host[labels[host]==op][:2]),'native target IDs')
    lookup={(a,t,c):ids for a,t,c,ids in specs}
    check(len(lookup)==len(record['specs'])==len(specs),'spec count')
    by_tissue=defaultdict(list)
    ref_ids=set()
    for spec in record['specs']:
        arm,focal,choice,j=(spec[k] for k in ('arm','focal','choice','tissue'))
        ids=record['tissues'][j]['ids']
        check(lookup.pop((arm,focal,choice))==tuple(ids),'edited cell roster')
        check(focal in tags and focal in ids and set(np.concatenate(list(targets.values()))).issubset(ids),
              'invariant focal and challenge IDs')
        by_tissue[j].append(spec)
        if do_ref and focal==tags[0] and choice==0 and arm in (
                'native','add_C','swap_C','remove_all','refill_C','refill_single'):
            ref_ids.add(j)
    check(not lookup and len(by_tissue)==len(record['tissues']),'missing tissue')
    cells={i:run.model.make_cell(v) for i,v in enumerate(gain) if i in set().union(
        *(v['ids'] for v in record['tissues']))}
    params,lig=run.model.params(),run.model.ligand()
    out,refs=[],[]
    max_budget=max_slack=0.
    stop_counts=Counter()
    changed=0
    for j,tissue in enumerate(record['tissues']):
        ids=np.array(tissue['ids'])
        ops={'sham':ids,**{op:np.array([i for i in ids if i not in targets[op]]) for op in 'GN'}}
        pools={op:run.prev.ArrayPool([cells[i] for i in keep],gain[keep],params,lig) for op,keep in ops.items()}
        y0={op:np.r_[x[keep].ravel(),levels[h],0.,0.] for op,keep in ops.items()}
        current=y0.copy()
        stable=np.ones(len(ids),bool)
        earliest={}
        endpoints={}
        streak=left=0
        stop=tissue['blocks'][-1]['end']
        ref_paths={}
        if j in ref_ids:
            ts=np.arange(0,stop+1,5.)
            ref_paths={op:reference([cells[i] for i in keep],lig,y0[op],ts) for op,keep in ops.items()}
        ref_max={op:0. for op in ref_paths}
        for block in tissue['blocks']:
            right=block['end']
            check(streak<2 and right==(2600 if left==0 else left+200),'stop schedule')
            p=dest/f'p{j}-t{right}.npz'
            check(run.audit.digest(p)==block['sha256'],'trajectory checksum')
            with np.load(p) as z:
                clock=z['times']
                check(np.array_equal(clock,np.arange(left,right+1,5.)),'time grid')
                ends=(2400,2600) if left==0 else (right,)
                passed=np.ones(len(ends),bool)
                for op,keep in ops.items():
                    y=z[op]
                    n=len(keep)
                    check(y.shape==(len(clock),4*n+3) and np.isfinite(y).all() and np.array_equal(y[0],current[op]),'initial state or restart')
                    bands=classify(y[:,:-3].reshape(len(y),n,4))
                    endpoints[op]={int(i):str(b) for i,b in zip(keep,bands[-1])}
                    if op=='sham':
                        stable&=(bands=='C').all(0)
                    unit=pools[op].units
                    scaled=y[:,:-2]/np.maximum(unit,y0[op][:-2])
                    max_slack=max(max_slack,float(-scaled.min()),float(scaled.max()-1))
                    err=n*(y[:,-3]-levels[h])-(y[:,-2]-y[:,-1])
                    max_budget=max(max_budget,float(np.max(abs(err))/max(1.,n*levels[h])))
                    for k,end in enumerate(ends):
                        mask=(clock>=end-100)&(clock<=end)
                        tail=y[mask]
                        passed[k]&=(np.all(bands[mask]==bands[mask][-1]) and
                                    np.max(np.ptp(tail[:,:-2],axis=0)/unit)<=1e-6 and
                                    np.max(abs(pools[op].rhs(0.,tail)[:,:-2])/unit)<=1e-6)
                    if op in ref_paths:
                        scale=np.r_[np.tile(cells[keep[0]].upper_bounds,n),1.]
                        error=abs(ref_paths[op][left//5:right//5+1,:-2]-y[:,:-2])/scale
                        ref_max[op]=max(ref_max[op],float(np.max(error)))
                    current[op]=y[-1].copy()
            flags=passed.tolist()
            check(flags==block['windows'],'window flags')
            for ok in passed:
                streak=streak+1 if ok else 0
            if right==2600:
                earliest={f:int(stable[np.searchsorted(ids,f)] and endpoints['G'][f]=='G' and endpoints['N'][f]=='N')
                          for f in set(s['focal'] for s in by_tissue[j])}
            left=right
        check(streak>=2,'failed settling')
        stop_counts[str(stop)]+=1
        for op,ref in ref_paths.items():
            b=classify(ref[:,:-3].reshape(len(ref),len(ops[op]),4))
            agree=all(endpoints[op][i]==v for i,v in zip(ops[op],b[-1]))
            if op=='sham':
                agree &= np.array_equal((b=='C').all(0),stable)
            refs.append({'spread':s,'history':h,'tissue':j,'op':op,'error':ref_max[op],'labels_agree':bool(agree)})
        for spec in by_tissue[j]:
            focal=spec['focal']
            stays=bool(stable[np.searchsorted(ids,focal)])
            g=stays and endpoints['G'][focal]=='G'
            n=stays and endpoints['N'][focal]=='N'
            triple=''.join(endpoints[op][focal] for op in run.OPS)
            if spec['arm']=='native':
                prev=native[focal%16]
                check(triple==prev['sham']+prev['after_G_loss']+prev['after_N_loss'] and
                      stays==prev['sham_DP_all_samples'] and gain[focal]==prev['erk_gain'],'native reproduction')
            changed+=int(earliest[focal]!=int(g and n))
            out.append(dict(spec,spread=s,history=h,original_DP=len(tags),start_DP=int(sum(labels[ids]=='C')),
                            start_cells=len(ids),cell_id=focal%16,erk_gain=gain[focal],triple=triple,stable=stays,
                            G=g,N=n,both=g and n,stop=stop))
    return out,refs,dict(stop_counts),max_budget,max_slack,changed


def contrasts(rows,draws):
    """Pair by history, preparation, original cell, and donor/peer choice."""
    arms=defaultdict(dict)
    for r in rows:
        arms[r['arm']][(r['history'],r['spread'],r['cell_id'],r['choice'])]=r
    baseline=arms['native']
    comparisons=[(a,'native') for a in arms if a!='native']
    for edit,ctrl in [('add_C','add_G'),('add_C','add_N'),('swap_C','swap_G'),('swap_C','swap_N'),
                      ('remove_one','remove_one_control'),('remove_all','remove_all_control'),
                      ('refill_single','refill_C')]:
        comparisons.append((edit,ctrl))
    result={}
    for a,b in comparisons:
        by_group=defaultdict(list)
        for key,r in arms[a].items():
            h,s,cell,choice=key
            other=baseline.get((h,s,cell,0)) if b=='native' else arms[b].get(key)
            if other is None:
                continue
            pair=(h,s,cell,r,other)
            by_group['all'].append(pair)
            by_group['singleton' if r['original_DP']==1 else 'multiple'].append(pair)
        summaries={}
        for group,pairs in by_group.items():
            per_cell=defaultdict(list)
            counts=Counter()
            for h,s,cell,r,q in pairs:
                v,w=bool(r['both']),bool(q['both'])
                counts['gain']+=v and not w
                counts['loss']+=w and not v
                counts['both_in_edit']+=v
                counts['both_in_comparator']+=w
                per_cell[h,s,cell].append(int(v)-int(w))
            prep=defaultdict(list)
            for (h,s,_),v in per_cell.items():
                prep[h,s].append(np.mean(v))
            matrix=np.full((24,3),np.nan)
            for key,v in prep.items():
                matrix[key]=np.mean(v)
            means=np.nanmean(matrix[draws],axis=(1,2),where=np.isfinite(matrix[draws])) if len(set(k[0] for k in prep))==24 else None
            if means is None:
                sampled=matrix[draws].reshape(len(draws),-1)
                means=np.nanmean(sampled[np.isfinite(sampled).any(1)],axis=1)
            summaries[group]=dict(counts, comparisons=len(pairs),focals=len(per_cell),preparations=len(prep),
                                  histories=len(set(k[0] for k in prep)),mean_change=float(np.nanmean(matrix)),
                                  interval=np.quantile(means,[.025,.975]))
        result[a+' vs '+b]=summaries
    return result


def main(folder,report,workers):
    native=native_rows()
    selection=references(native)
    outstanding=set(native)
    pending=set()
    rows,refs=[],[]
    stops=Counter()
    max_budget=max_slack=changed=0
    with ProcessPoolExecutor(workers) as pool:
        while outstanding or pending:
            for s,h in list(outstanding):
                if (folder/f's{s}-h{h}'/'done.json').is_file() or (folder/'done.json').is_file():
                    pending.add(pool.submit(assess,(folder,s,h,native[s,h],(s,h) in selection)))
                    outstanding.remove((s,h))
            if pending:
                ready,pending=wait(pending,timeout=3,return_when=FIRST_COMPLETED)
                for job in ready:
                    cases,checks,times,budget,bound,nchanges=job.result()
                    rows.extend(cases)
                    refs.extend(checks)
                    stops.update(times)
                    max_budget=max(max_budget,budget)
                    max_slack=max(max_slack,bound)
                    changed+=nchanges
            elif outstanding:
                time.sleep(3)
    done=read_json(folder/'done.json')
    check(done['registration']==run.audit.digest(run.PINS) and done['tissues']==sum(stops.values()),'completion')
    rows.sort(key=lambda r:(r['history'],r['spread'],r['cell_id'],r['arm'],r['choice']))
    totals=defaultdict(lambda:defaultdict(Counter))
    for r in rows:
        groups=('all','singleton' if r['original_DP']==1 else 'multiple')
        for group in groups:
            t=totals[r['arm']][group]
            t['n']+=1
            for k in METRICS:
                t[k]+=int(r[k])
    check(totals['native']['all']['n']==230 and totals['native']['all']['both']==4,'native cohort')
    draws=np.random.default_rng(2026112218).integers(0,24,(12000,24))
    refs.sort(key=lambda r:(r['history'],r['spread'],r['tissue'],r['op']))
    check(len(selection)==6 and len(refs)==81,'reference inventory')
    qualified=all(r['error']<=1e-6 and r['labels_agree'] for r in refs) and max(max_budget,max_slack)<=1e-9
    result={'qualified':qualified,'tissues':sum(stops.values()),'unique_trajectories':3*sum(stops.values()),
            'histories':len(set(h for s,h in native)),'preparations':len(native),'focal_cells':230,'arm_totals':totals,
            'paired_contrasts':contrasts(rows,draws),'stops':stops,'maximum_budget_error':max_budget,'maximum_bound_error':max_slack,
            'registered_references':refs,'dual_calls_changed_after_2600':changed}
    report.mkdir(parents=True,exist_ok=True)
    with gzip.open(report/'focals.jsonl.gz','wt') as f:
        for row in rows:
            f.write(json.dumps(row,separators=(',',':'))+'\n')
    write_json(report/'result.json',result)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',type=Path,default=run.OUT)
    parser.add_argument('--report',type=Path,default=run.REVIEW)
    parser.add_argument('--workers',type=int,default=5)
    args=parser.parse_args()
    main(args.input,args.report,args.workers)
