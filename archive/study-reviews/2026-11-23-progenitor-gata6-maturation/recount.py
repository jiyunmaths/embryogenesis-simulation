"""Reconstruct the stage-matched results independently from the stored concentrations."""
from collections import Counter
import json
from pathlib import Path

import numpy as np
from scipy.special import wrightomega

from benchmarks.stage_response import progenitor_gata6_maturation as exp
from embryo.reporting import write_json


def labels(x):
    g,n=x[...,0]/2.202,x[...,1]/1.856
    a=np.full(np.shape(g),'O')
    a[(g>=.25)&(n>=.25)]='C'
    a[(g>=.8)&(n<=.1)]='G'
    a[(n>=.8)&(g<=.1)]='N'
    return a


def main():
    folder=Path(__file__).resolve().parent
    rows=json.loads((folder/'cells.json').read_text())
    parents=exp.early.keyed(json.loads((exp.early.REVIEW/'cells.json').read_text()))
    cells=[]
    decay=rate=span=0.
    case_count=0
    for row in rows:
        key=(row['history'],row['spread'],row['cell_id'])
        earlier=parents.pop(key)
        path=exp.OUT/row['trace']
        exp.check(exp.paired.digest(path)==row['sha256'],'trace hash')
        times=row['stage_times']
        curr={}
        common_traces={}
        with np.load(exp.early.OUT/earlier['trace']) as z:
            old_time,untreated=z['t0'],z['x0']
        i=np.flatnonzero(labels(untreated)=='G')[0]
        exp.check(old_time[i-1]<=times['marker']<=old_time[i] and
                  times['early']==earlier['T'] and times['settled']==old_time[-1]==2600.,'stage times')
        with np.load(path) as z:
            cell=exp.parent.model.make_cell(row['gain'])
            exp.check(z['focal']==row['focal']==16*key[0]+key[2] and z['gain']==earlier['gain'],
                      'original cell ID and gain')
            for r in row['cases']:
                stage,kind,d,j=(r[k] for k in ('stage','clock','duration','archive_index'))
                t,x,f=(z[k+str(j)] for k in ('t','x','f'))
                entry=z['start_'+stage]
                origin=times['early'] if kind=='common' else times[stage]
                exp.check(origin==r['origin'] and d in t and t[0]==0. and t[-1]==d+r['followup'] and
                          np.all(np.diff(t)>0) and np.allclose(x[0],entry,rtol=0,atol=1e-12),'trajectory grid and origin')
                if stage=='early':
                    exp.check(labels(entry)=='C' and np.allclose(entry,untreated[0],rtol=0,atol=1e-12),'early')
                    common_traces[d]=(t,f)
                elif stage=='marker':
                    exp.check(abs(min(entry[0]/2.202-.8,.1-entry[1]/1.856))<=1e-8,'entry marker')
                else:
                    exp.check(labels(entry)=='G' and np.max(abs(entry-untreated[-1])/cell.upper_bounds)<=1e-6,
                              'mature start')
                if kind=='common':
                    base_t,base_f=common_traces[d]
                    match,ai,bi=np.intersect1d(t,base_t,return_indices=True)
                    exp.check(len(match)>=100 and np.array_equal(f[ai],base_f[bi]),'common waveform')
                sel=t<=d
                ki,vin=(cell.parameters[k] for k in ('Ki','vin'))
                e0=entry[3]
                exact=ki*wrightomega(np.log(e0/ki)+(e0-vin*t[sel])/ki)
                decay=max(decay,float(abs(exact-x[sel,3]).max()))
                bands=labels(x)
                out=str(bands[t==d][0])
                if d==0 and stage=='marker':
                    out='G'
                final=str(bands[-1])
                for end in (t[-1]-200,t[-1]):
                    mask=(t>=end-100)&(t<=end)
                    velocities=np.array([cell.rhs(y,F) for y,F in zip(x[mask],f[mask])])
                    rate=max(rate,float(np.max(abs(velocities)/cell.upper_bounds)))
                    span=max(span,float(np.max(np.ptp(x[mask],axis=0)/cell.upper_bounds)))
                    exp.check(np.all(bands[mask]==final),'settled class')
                exp.check((out,final)==(r['at_release'],r['endpoint']),'saved marker call')
                if stage=='early':
                    old=next(c for c in earlier['cases'] if c['duration']==d)
                    exp.check((out,final)==(old['pulse_end'],old['settled']),'previous early outcome')
                lag=None
                if d>0 and out!='G' and final=='G':
                    last_out=np.flatnonzero((t>=d)&(bands!='G'))[-1]
                    lag=float(t[last_out+1]-d)
                curr[f'{stage}_{kind}_{int(d)}']=dict(release=out,settled=final,
                                                    sampled_G_recovery_lag=lag)
                case_count+=1
        cells.append(dict(history=key[0],spread=key[1],cell_id=key[2],times=times,calls=curr))
    exp.check(not parents and case_count==345 and decay<=1e-8 and max(rate,span)<=1e-6,'complete bounded recount')
    outcomes={}
    for d in (0,1,5):
        for kind in ('chronological','common'):
            for metric in ('release','settled'):
                groups={}
                for r in cells:
                    pattern=''.join(r['calls'][f'{s}_{"chronological" if s=="early" else kind}_{d}'][metric]
                                    for s in ('early','marker','settled'))
                    groups.setdefault(pattern,[]).append([r['history'],r['spread'],r['cell_id']])
                outcomes[f'{kind}_{d}_{metric}']=groups
    report=dict(cells=cells,case_count=case_count,exact_erk_decay_error=decay,max_rate=rate,max_span=span,
                stage_triplets=outcomes, stage_clock_disagreements=sum(
                    r['calls'][f'{s}_common_{d}']['settled']!=r['calls'][f'{s}_chronological_{d}']['settled']
                    for r in cells for s in ('marker','settled') for d in (0,1,5)))
    write_json(folder/'recount.json',report)


if __name__=='__main__':
    main()
