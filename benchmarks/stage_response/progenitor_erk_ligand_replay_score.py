"""Score reciprocal ligand transfers and audit them against independent forced-cell integrations."""
import argparse
from concurrent.futures import ProcessPoolExecutor, wait, FIRST_COMPLETED
import gzip
import json
from pathlib import Path
import time

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import block_diag

from benchmarks.stage_response import progenitor_erk_ligand_replay as run
from embryo.reporting import write_json

check=run.check
classify=run.audit.classify
METRICS=('G','N','both','G_minus_N')


def tagged_response(sham,treated,missing):
    opposite='N' if missing=='G' else 'G'
    net=int(np.count_nonzero(treated==missing)-np.count_nonzero(sham==missing))
    veto=int(np.count_nonzero((treated==opposite)&(sham!=opposite)))
    return {'direction':net>0 and veto==0,'net_tagged_target':net,'new_opposite':veto,
            'sham_in_target':int(sum(sham==missing)),'treated_in_target':int(sum(treated==missing))}


def score_labels(end):
    result={}
    for src in run.SOURCES:
        rows={}
        for j,receiver in enumerate(run.RECEIVERS):
            sham=end[src+'_sham'][j]
            row={op:tagged_response(sham,end[src+'_'+op][j],op) for op in 'GN'}
            row['both']=row['G']['direction'] and row['N']['direction']
            rows[receiver]=row
        result[src]=rows
    return result


def reference(inp,draw,src,op,pairs,clock,ligand,shadow):
    """Independent BDF donor and Radau receivers driven by dense-output ligand."""
    model=run.prev.parent.model
    keep=inp[op]
    x=inp['original'][:-1].reshape(-1,4)
    native=inp['gains']
    idx=inp['draw_indices'][draw,run.parent.ARMS.index(src)]
    donor_gains=native[inp['permutations'][idx,keep]]
    pool=model.X.Pool([model.make_cell(v) for v in donor_gains],model.ligand())
    y0=np.r_[x[keep].ravel(),inp['original'][-1],0.,0.]
    opts=dict(rtol=2e-10,atol=2e-12,max_step=10.)
    span=(0.,float(clock[-1]))
    source=solve_ivp(pool.rhs,span,y0,method='BDF',jac=pool.jac,dense_output=True,**opts)
    check(source.success,'reference source BDF')
    def F(t):
        return source.sol(t)[-3]
    cells=[model.make_cell(native[j]) for j in pairs[:,1]]
    def rhs(t,y):
        level=F(t)
        return np.concatenate([c.rhs(v,level) for c,v in zip(cells,y.reshape(-1,4))])
    def jac(t,y):
        level=F(t)
        return block_diag(*(c.jacobian(v,level) for c,v in zip(cells,y.reshape(-1,4))))
    forced=solve_ivp(rhs,span,x[pairs[:,0]].ravel(),method='Radau',jac=jac,t_eval=clock,**opts)
    check(forced.success and np.array_equal(forced.t,clock),'reference receiver Radau')
    trajectory=forced.y.T.reshape(shadow.shape)
    return {'source':src,'op':op,'F_error':float(np.max(abs(ligand-F(clock)))),
            'receiver_error':float(np.max(abs(trajectory-shadow)/cells[0].upper_bounds)),
            'classes_agree':bool(np.array_equal(classify(trajectory[-1]),classify(shadow[-1])))}


def read_prep(task):
    folder,s,h,old=task
    dest=folder/f's{s}-h{h}'
    orig=run.parent.OUT/dest.name
    with np.load(orig/'inputs.npz') as f:
        inp=dict(f)
    x=inp['original'][:-1].reshape(-1,4)
    tag=np.flatnonzero(classify(x)=='C')
    if not len(tag):
        check(not dest.exists(),'ineligible preparation scored')
        return None
    with np.load(run.parent.OLD/dest.name/'inputs.npz') as f:
        base=f['permutations'][17:33]
        check(np.array_equal(inp['original'],f['original']) and np.array_equal(inp['gains'],f['gains']),
              'original states and gains')
    meta=json.loads((dest/'done.json').read_text())
    previous=json.loads((orig/'done.json').read_text())
    check(len(meta['draws'])==16,'draw inventory')
    rows=[]
    references=[]
    maxima={k:0. for k in ('self','donor','budget','bounds')}
    diag_matches=changed=0
    for draw,record in enumerate(meta['draws']):
        for name in maxima:
            maxima[name]=max(maxima[name],record['maxima'][name])
        min_end=max(previous['assignments'][inp['draw_indices'][draw,run.parent.ARMS.index(src)]][-1]['end']
                    for src in run.SOURCES)
        left=streak=0
        ends={}
        at2600={}
        last={}
        audit_trace=(h==0 and draw==0)
        tracks={src+'_'+op:[] for src in run.SOURCES for op in run.OPS}
        for block in record['blocks']:
            right=block['end']
            check(right==(2600 if left==0 else left+200) and (streak<2 or left<min_end),'stop schedule')
            filepath=dest/f'd{draw}-t{right}.npz'
            check(run.audit.digest(filepath)==block['sha256'],'saved replay hash')
            with np.load(filepath) as f:
                pairs,indices,ts=f['pairs'],f['receiver_map'],f['times']
                check(np.array_equal(ts,np.arange(left,right+1,5.)),'time grid')
                for j,arm in enumerate(run.RECEIVERS):
                    perm=base[draw] if arm=='removal' else inp['permutations'][inp['draw_indices'][draw,run.parent.ARMS.index(arm)]]
                    check(np.array_equal(pairs[indices[j]],np.column_stack((tag,perm[tag]))),'tag-gain mapping')
                for k in tracks:
                    F,states=f[k+'_F'],f[k+'_receiver']
                    check(states.shape==(len(ts),len(pairs),4) and np.isfinite(states).all()
                          and np.isfinite(F).all(),'finite trace')
                    start=(F[0],states[0])
                    expected=last.get(k,(inp['original'][-1],x[pairs[:,0]]))
                    check(start[0]==expected[0] and np.array_equal(start[1],expected[1]),'start or restart')
                    ends[k]=classify(states[-1])[indices]
                    last[k]=(F[-1],states[-1].copy())
                    if audit_trace:
                        begin=int(left>0)
                        tracks[k].append((ts[begin:],F[begin:],states[begin:]))
            if right==2600:
                at2600=score_labels(ends)
            for passed in block['windows']:
                streak=streak+1 if passed else 0
            left=right
        check(left>=min_end and streak>=2,'unsettled assignment')
        if audit_trace:
            for k,parts in tracks.items():
                op=k.rsplit('_',1)[1]
                src=k[:-(1+len(op))]
                clock,levels,values=(np.concatenate(a) for a in zip(*parts))
                references.append(reference(inp,draw,src,op,pairs,clock,levels,values))
        scores=score_labels(ends)
        for src in run.SOURCES:
            oldcase=old['outcomes'][src][draw]
            diag=scores[src][src]
            check(all(diag[op][key]==oldcase['depletions'][op][key] for op in 'GN'
                      for key in ('net_tagged_target','new_opposite','direction'))
                  and diag['both']==oldcase['two_way'],'self replay failed to reproduce coupled assay')
            diag_matches+=1
            for arm in run.RECEIVERS:
                for op in ('G','N','both'):
                    v,w=scores[src][arm][op],at2600[src][arm][op]
                    changed+=int((v!=w) if op=='both' else (v['direction']!=w['direction']))
        rows.append({'scores':scores,'stop':left})
    return {'spread':s,'history':h,'draws':rows,'maxima':maxima,'references':references,
            'diagonal_matches':diag_matches,'changes_after_2600':changed}


def summarize(preps):
    arrays={(src,arm):np.full((24,3,4),np.nan) for src in run.SOURCES for arm in run.RECEIVERS}
    counts={src:{} for src in run.SOURCES}
    for key,matrix in arrays.items():
        src,arm=key
        total=np.zeros(4,dtype=int)
        cells={op:np.zeros(4,dtype=int) for op in 'GN'}
        for p in preps:
            rows=[r['scores'][src][arm] for r in p['draws']]
            v=np.array([[r['G']['direction'],r['N']['direction'],r['both']] for r in rows],dtype=int)
            values=np.column_stack((v,v[:,0]-v[:,1]))
            matrix[p['history'],p['spread']]=values.mean(axis=0)
            total+=values.sum(axis=0)
            for op in 'GN':
                for r in rows:
                    a=r[op]
                    cells[op]+=[a['sham_in_target'],a['treated_in_target'],a['net_tagged_target'],a['new_opposite']>0]
        counts[src][arm]={'successes':dict(zip(METRICS,total)), 'tag_totals_sham_treatment_net_veto_draws':cells}
    draws=np.random.default_rng(2026112213).integers(0,24,(12000,24))
    def describe(delta):
        estimate=np.nanmean(delta,axis=(0,1))
        # Compute one endpoint at a time to limit memory.
        out={}
        for i,metric in enumerate(METRICS):
            resampled=np.nanmean(delta[:,:,i][draws],axis=(1,2))
            out[metric]={'difference':estimate[i],'interval':np.quantile(resampled,[.0125,.9875])}
        return out
    a,b=run.SOURCES
    receiver={src:arrays[src,a]-arrays[src,b] for src in run.SOURCES}
    source={arm:arrays[a,arm]-arrays[b,arm] for arm in run.SOURCES}
    direct=(receiver[a]+receiver[b])/2
    environment=(source[a]+source[b])/2
    overall=arrays[a,a]-arrays[b,b]
    np.testing.assert_allclose(direct+environment,overall,equal_nan=True)
    refs=[dict(history=p['history'],spread=p['spread'],**r) for p in preps for r in p['references']]
    expected_refs=6*sum(p['history']==0 for p in preps)
    check(len(refs)==expected_refs and expected_refs>0,'reference selections')
    top={k:max(p['maxima'][k] for p in preps) for k in preps[0]['maxima']}
    top.update(BDF_ligand=max(r['F_error'] for r in refs),Radau_receiver=max(r['receiver_error'] for r in refs))
    valid=(all(r['classes_agree'] for r in refs) and max(top[k] for k in ('self','donor','BDF_ligand','Radau_receiver'))<=1e-6
           and max(top['budget'],top['bounds'])<=1e-9)
    from collections import Counter
    stops=Counter(str(d['stop']) for p in preps for d in p['draws'])
    return {'qualified':valid,'eligible_preparations':len(preps),'histories':len(set(p['history'] for p in preps)),
            'draws':sum(len(p['draws']) for p in preps),'source_operation_runs':6*sum(stops.values()),
            'counts':counts,'receiver_advantage':{k:describe(v) for k,v in receiver.items()},
            'source_advantage':{k:describe(v) for k,v in source.items()},'coupled_advantage':describe(overall),
            'symmetric_receiver':describe(direct),'symmetric_source':describe(environment),
            'interaction':describe(receiver[a]-receiver[b]),'stops':stops,'maxima':top,'references':refs,
            'diagonal_matches':sum(p['diagonal_matches'] for p in preps),
            'changes_after_2600':sum(p['changes_after_2600'] for p in preps)}


def main(folder,review,workers,follow=False):
    if not follow:
        check((folder/'done.json').is_file(),'production is incomplete')
    check(json.loads((run.parent.REVIEW/'result.json').read_text())['qualified'],'parent qualification')
    with gzip.open(run.parent.REVIEW/'preparations.json.gz','rt') as f:
        rows=json.load(f)
    check(len(rows)==72 and len({(p['spread'],p['history']) for p in rows})==72,'parent inventory')
    tasks={(p['spread'],p['history']):(folder,p['spread'],p['history'],p) for p in rows}
    pending=set()
    preps=[]
    with ProcessPoolExecutor(workers) as pool:
        while tasks or pending:
            for key,task in list(tasks.items()):
                s,h=key
                if (folder/f's{s}-h{h}'/'done.json').exists() or (folder/'done.json').exists():
                    pending.add(pool.submit(read_prep,task))
                    del tasks[key]
            if pending:
                finished,pending=wait(pending,timeout=3,return_when=FIRST_COMPLETED)
                for future in finished:
                    row=future.result()
                    if row is not None:
                        preps.append(row)
            elif tasks:
                time.sleep(3)
    preps.sort(key=lambda p:(p['history'],p['spread']))
    done=json.loads((folder/'done.json').read_text())
    check(done['registration']==run.audit.digest(run.PINS),'registration mismatch')
    summary=summarize(preps)
    check(summary['draws']==done['matched_draws']==1088 and summary['eligible_preparations']==68,'inventory')
    review.mkdir(parents=True,exist_ok=True)
    with gzip.open(review/'preparations.json.gz','wt') as f:
        json.dump(preps,f,allow_nan=False,separators=(',',':'))
    write_json(review/'result.json',summary)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',type=Path,default=run.OUT)
    parser.add_argument('--report',type=Path,default=run.REVIEW)
    parser.add_argument('--workers',type=int,default=8)
    parser.add_argument('--follow',action='store_true')
    args=parser.parse_args()
    main(args.input,args.report,args.workers,args.follow)
