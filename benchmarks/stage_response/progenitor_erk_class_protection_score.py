"""Reconstruct cell-level responses, verify physical paths and compare matched protection rules."""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import gzip
from itertools import combinations
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import time

import numpy as np

from benchmarks.stage_response import progenitor_erk_class_protection as run
from embryo.reporting import write_json

check = run.check
prev = run.prev
audit = prev.parent.audit
classify = run.prior_score.classify


def original_control():
    with gzip.open(run.PRIOR/'preparations.json.gz','rt') as f:
        return {(p['spread'],p['history']):p for p in json.load(f)}


def original_projection(perm, mask):
    """Construct each free image independently by following the original cycle."""
    mapping = np.arange(len(mask))
    for i in np.flatnonzero(~mask):
        target = perm[i]
        while mask[target]:
            target = perm[target]
        mapping[i] = target
    return mapping


def validate_design(old, inputs, labels, s, h, ops):
    perms, indices, fixed = (inputs[k] for k in ('permutations','draw_indices','fixed'))
    secure = np.setdiff1d(ops['sham'],np.intersect1d(ops['N'],ops['G']))
    free = np.setdiff1d(ops['sham'],secure)
    check(indices.shape==(16,6) and fixed.shape==(16,6,16),'design dimensions')
    check(np.array_equal(np.unique(indices),np.arange(len(perms))),'missing assignment')
    sizes = {cls:int((labels[free]==cls).sum()) for cls in run.CLASSES}
    for draw in range(16):
        base = old[17+draw]
        order = np.random.default_rng([2026112211,s,h,draw]).permutation(free)
        for j,arm in enumerate(run.ARMS):
            mask = fixed[draw,j]
            cls = arm[-1]
            target_ids = order[:sizes[cls]] if arm.startswith('random') else free[labels[free]==cls]
            check(np.array_equal(np.flatnonzero(mask),np.union1d(secure,target_ids)),'protection set')
            perm = perms[indices[draw,j]]
            check(np.array_equal(perm,original_projection(base,mask)),'projected draw')
            check(np.array_equal(perm[mask],np.flatnonzero(mask)),'protected assignments')
            for ids in ops.values():
                check(np.array_equal(np.sort(perm[ids]),ids),'surviving gain identities')
    return sizes


def read(task):
    folder, s, h, old = task
    dest = folder/f's{s}-h{h}'
    record = json.loads((dest/'done.json').read_text())
    check(audit.digest(dest/'inputs.npz')==record['inputs_sha256'],'input hash')
    with np.load(dest/'inputs.npz') as f:
        inp = dict(f)
    with np.load(prev.parent.path_for(prev.SOURCE,'adapted',s,h,'BDF')) as f:
        original,gains = f['original'], f['gains']
    states, ligand = original[:-1].reshape(16,4),original[-1]
    labels = classify(states)
    check(all(np.array_equal(inp[k],v) for k,v in [('original',original),('labels',labels),('gains',gains)]),
          'initial conditions')
    ops = run.prior_score.independent_ids(labels)
    check(all(np.array_equal(inp[k],v) for k,v in ops.items()),'cell identifiers')
    with np.load(run.OLD/f's{s}-h{h}/inputs.npz') as f:
        base = f['permutations']
        check(np.array_equal(f['original'],original) and np.array_equal(f['gains'],gains),'parent start')
    sizes = validate_design(base,inp,labels,s,h,ops)
    check(len(record['assignments'])==len(inp['permutations']),'assignment inventory')
    refs = set(inp['draw_indices'][0,:3]) if h==0 else set()
    reference_rows = []
    results, at2600, stops = [], [], []
    maxima = {'budget':0.,'bound':0.}
    cells = [prev.parent.model.make_cell(v) for v in gains]
    params, chem = prev.parent.model.params(),prev.parent.model.ligand()
    for i,(perm,blocks) in enumerate(zip(inp['permutations'],record['assignments'])):
        pools = {op:prev.ArrayPool([cells[j] for j in perm[ids]],gains[perm[ids]],params,chem)
                 for op,ids in ops.items()}
        y0 = {op:np.r_[states[ids].ravel(),ligand,0.,0.] for op,ids in ops.items()}
        last, left, streak = y0.copy(), 0, 0
        references = {}
        if i in refs:
            for op,ids in ops.items():
                pool = prev.parent.model.X.Pool([cells[j] for j in perm[ids]],chem)
                references[op] = prev.parent.model.X.integrate(pool,y0[op],0.,blocks[-1]['end'],'Radau')
        worst = {op:0. for op in references}
        for block in blocks:
            right = block['end']
            check(streak<2 and right==(2600 if left==0 else left+200),'block schedule')
            path=dest/f'a{i}-t{right}.npz'
            check(audit.digest(path)==block['sha256'],'trajectory hash')
            ends=[2400,2600] if left==0 else [right]
            passed=np.ones(len(ends),dtype=bool)
            with np.load(path) as f:
                clock = f['times']
                check(np.array_equal(clock,np.arange(left,right+1,5.)) and set(f.files)=={'times',*ops},
                      'time grid or paths')
                for op,ids in ops.items():
                    traj = f[op]
                    pool = pools[op]
                    check(traj.shape==(len(clock),4*len(ids)+3) and np.isfinite(traj).all()
                          and np.array_equal(traj[0],last[op]),'continuity')
                    residual = pool.n*(traj[:,-3]-ligand)-traj[:,-2]+traj[:,-1]
                    maxima['budget'] = max(maxima['budget'],np.max(abs(residual))/max(1.,pool.n*ligand))
                    physical = traj[:,:-2]/np.maximum(y0[op][:-2],pool.units)
                    maxima['bound'] = max(maxima['bound'],-physical.min(),physical.max()-1)
                    for j,end in enumerate(ends):
                        tail=traj[(clock>=end-100)&(clock<=end)]
                        bands=classify(tail[:,:-3].reshape(21,len(ids),4))
                        passed[j] &= (np.all(bands==bands[-1]) and
                                      np.max(np.ptp(tail[:,:-2],axis=0)/pool.units)<=1e-6 and
                                      np.max(abs(pool.rhs(0.,tail)[:,:-2])/pool.units)<=1e-6)
                    if i in refs:
                        times,ref = references[op]
                        selection = np.searchsorted(times,clock)
                        check(np.array_equal(times[selection],clock),'reference clock')
                        scale = np.r_[np.tile(cells[0].upper_bounds,len(ids)),1.]
                        worst[op]=max(worst[op],float(np.max(abs(ref[selection,:-2]-traj[:,:-2])/scale)))
                    last[op]=traj[-1].copy()
            check(np.array_equal(block['windows'],passed),'settling windows')
            for ok in passed:
                streak=streak+1 if ok else 0
            scored=run.prior_score.summarize_assignment(labels,ops,
                         {op:classify(y[:-3].reshape(-1,4)) for op,y in last.items()})
            if right==2600:
                at2600.append(scored['two_way'])
            left=right
        check(streak>=2,'unsettled path')
        for op,(_,ref) in references.items():
            agree=np.array_equal(classify(last[op][:-3].reshape(-1,4)),classify(ref[-1,:-3].reshape(-1,4)))
            reference_rows.append({'assignment':i,'arms':[run.ARMS[j] for j in range(3) if inp['draw_indices'][0,j]==i],
                                   'operation':op,'max_error':worst[op],'classes_agree':bool(agree)})
        results.append(scored)
        stops.append(left)
    rows={arm:[results[i] for i in inp['draw_indices'][:,j]] for j,arm in enumerate(run.ARMS)}
    rows['removal']=old['outcomes']['survivors']
    rows['native']=old['outcomes']['native']
    check(all((r['two_way'] is not None)==bool(sizes['C']) for family in rows.values() for r in family),
          'eligibility changed')
    identical=0
    for d,draw in enumerate(inp['draw_indices']):
        for i in draw:
            if np.array_equal(inp['permutations'][i],base[17+d]):
                prior=rows['removal'][d]
                check(all(results[i][k]==prior[k] for k in results[i]),'replicated control')
                identical+=1
    return {'spread':s,'history':h,'sizes':sizes,'outcomes':rows,'maxima':maxima,'references':reference_rows,
            'unique':len(results),'stop_counts':{str(k):v for k,v in Counter(stops).items()},
            'changes_after_2600':sum(a!=r['two_way'] for a,r in zip(at2600,results)),
            'verified_control_matches':identical}


def contrast(matrix, a, b, draws, tail):
    diffs = matrix[a]-matrix[b]
    blocks = diffs[draws].reshape(len(draws),-1)
    return {'difference':np.nanmean(diffs), 'interval':np.quantile(np.nanmean(blocks,axis=1),[tail,1-tail])}


def summarize(preps):
    arms=(*run.ARMS,'removal','native')
    matrices={k:np.full((24,3),np.nan) for k in arms}
    aggregate={}
    for arm in arms:
        counts=Counter()
        sizes, by_spread, variances = [], np.zeros((3,2),dtype=int), []
        for p in preps:
            rows = p['outcomes'][arm]
            counts['sham_changed']+=sum(r['changed_sham'] for r in rows)
            counts['all_draws']+=len(rows)
            if rows[0]['two_way'] is None:
                continue
            bits=[r['two_way'] for r in rows]
            h,s=p['history'],p['spread']
            matrices[arm][h,s]=np.mean(bits)
            counts['eligible_preparations']+=1
            counts['trials']+=len(bits)
            counts['two_way']+=sum(bits)
            for op in 'GN':
                counts[op]+=sum(r['depletions'][op]['direction'] for r in rows)
            by_spread[s]+=[sum(bits),len(bits)]
            if len(bits)>1:
                variances.append(np.var(bits,ddof=1)/len(bits))
            if arm in run.ARMS:
                sizes.append(p['sizes'][arm[-1]])
        aggregate[arm]={'counts':dict(counts),'rate':np.nanmean(matrices[arm]),'by_spread':by_spread,
                        'conditional_mc_se':np.sqrt(sum(variances))/counts['eligible_preparations'],
                        'protected_extra_min_median_max':np.percentile(sizes,[0,50,100]) if sizes else None}
    draws=np.random.default_rng(2026112212).integers(0,24,(12000,24))
    pairs={}
    for pair in combinations(run.CLASSES,2):
        pairs[' minus '.join(pair)]=contrast(matrices,*pair,draws,0.025/3)
    size_effects = {c:contrast(matrices,c,'random_'+c,draws,0.025/3) for c in run.CLASSES}
    vs_removal = {c:contrast(matrices,c,'removal',draws,0.025) for c in run.CLASSES}
    refs=[r for p in preps for r in p['references']]
    stops=Counter()
    for p in preps:
        stops.update(p['stop_counts'])
    limits={k:max(p['maxima'][k] for p in preps) for k in ('budget','bound')}
    limits['Radau_error']=max(r['max_error'] for r in refs)
    limits['Radau_classes_agree']=all(r['classes_agree'] for r in refs)
    return {'preparations':len(preps),'histories':len(set(p['history'] for p in preps)),
            'unique_trajectories':sum(p['unique']*3 for p in preps),'nominal_trajectories':len(preps)*6*16*3,
            'control_matches':sum(p['verified_control_matches'] for p in preps),
            'stops_by_unique_assignment':dict(stops),'changes_after_2600':sum(p['changes_after_2600'] for p in preps),
            'families':aggregate,'class_differences':pairs,'size_matched_differences':size_effects,
            'increments_over_removal':vs_removal,'maxima':limits,'reference_comparisons':len(refs),
            'qualified':limits['Radau_classes_agree'] and limits['Radau_error']<=1e-6 and
                        limits['budget']<=1e-9 and limits['bound']<=1e-9}


def main(folder, report, workers):
    pins=json.loads(run.PINS.read_text())
    for path,expected in pins['files'].items():
        check(audit.digest(run.ROOT/path)==expected,'changed input '+path)
    old=original_control()
    check(len(old)==72 and json.loads((run.PRIOR/'result.json').read_text())['qualified'],'prior controls')
    report.mkdir(parents=True,exist_ok=True)
    with TemporaryDirectory() as scratch, ProcessPoolExecutor(workers) as pool:
        remaining=set(old)
        pending={}
        while remaining or pending:
            for s,h in sorted(remaining):
                if (folder/f's{s}-h{h}/done.json').exists():
                    pending[pool.submit(read,(folder,s,h,old[s,h]))]=s,h
                    remaining.remove((s,h))
            for future in list(pending):
                if future.done():
                    s,h=pending.pop(future)
                    write_json(Path(scratch)/f'{s}-{h}.json',future.result())
            if remaining or pending:
                time.sleep(3)
        preps=[json.loads((Path(scratch)/f'{s}-{h}.json').read_text()) for s,h in sorted(old)]
    done=json.loads((folder/'done.json').read_text())
    result=summarize(preps)
    check(done['registration']==audit.digest(run.PINS) and done['unique_assignments']*3==result['unique_trajectories']
          and done['preparations']==len(preps),'run completion')
    with gzip.open(report/'preparations.json.gz','wt') as f:
        json.dump(preps,f,allow_nan=False,separators=(',',':'))
    write_json(report/'result.json',result)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',type=Path,default=run.OUT)
    parser.add_argument('--report',type=Path,default=run.REVIEW)
    parser.add_argument('--workers',type=int,default=4)
    args=parser.parse_args()
    main(args.input,args.report,args.workers)
