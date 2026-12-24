"""Independent recount of paired rechallenge states, use of the same ligand, and settling."""
from collections import Counter
import json
from pathlib import Path

import numpy as np

from benchmarks.stage_response import progenitor_double_positive_rechallenge as exp
from embryo.reporting import write_json


def classify(x):
    g,n=x[...,0]/2.202,x[...,1]/1.856
    labels=np.full(g.shape,'O')
    labels[(g>=.25)&(n>=.25)]='C'
    labels[(g>=.8)&(n<=.1)]='G'
    labels[(n>=.8)&(g<=.1)]='N'
    return labels


def sustained(t,bands,target):
    if bands[-1]!=target:
        return None
    first=len(t)-1
    while first and bands[first-1]==target:
        first-=1
    return float(t[first])


def describe(values):
    if not values:
        return None
    return dict(n=len(values),median=np.median(values),minimum=min(values),maximum=max(values))


def main():
    folder=Path(__file__).resolve().parent
    rows=json.loads((folder/'cells.json').read_text())
    previous=exp.prior.keyed(json.loads((exp.prior.REVIEW/'cells.json').read_text()))
    donors=exp.prior.keyed(json.loads((exp.paired.REVIEW/'cells.json').read_text()))
    cases=[]
    max_rate=max_span=0.
    for r in rows:
        key=(r['history'],r['spread'],r['cell_id'])
        p,q=previous.pop(key),donors.pop(key)
        cell=exp.parent.model.make_cell(r['gain'])
        trace=exp.OUT/r['trace']
        exp.check(exp.paired.digest(trace)==r['sha256'],'rechallenge checksum')
        with np.load(trace) as z, np.load(exp.prior.OUT/p['trace']) as pulse, np.load(exp.paired.OUT/q['trace']) as cue:
            t=z['times']
            tags=cue['sham_ids'].tolist()
            pos=tags.index(r['focal'])
            di=list(pulse['durations']).index(1.)
            control=list(pulse['durations']).index(0.)
            native=cue['remove_all_sham_receiver'][:,pos]
            starts={name:x for name,x in zip(z['names'].tolist(),z['starts'])}
            expected={'original':native[0],'post_pulse':pulse[f'x{di}'][-1],'pre_pulse':pulse['start'],
                      'intact_late':native[-1],'unpulsed_late':pulse[f'x{control}'][-1]}
            exp.check(set(expected)==set(starts) and all(np.array_equal(x,starts[k]) for k,x in expected.items()),
                      'exact checkpoint provenance')
            exp.check(r['focal']==16*key[0]+key[2]==z['focal']==pulse['tag']==cue['focal'] and
                      r['gain']==z['gain']==pulse['gain']==cue['gain'],'tag and gain')
            exp.check(np.array_equal(t,np.arange(0,r['stop']+1,5.)), 'observation times')
            bands={}
            for op in ('sham','G','N'):
                x=z[op]
                F=z['ligand_'+op]
                exp.check(np.array_equal(x[0],z['starts']) and
                          np.max(abs(F[:len(cue['times'])]-cue['remove_all_'+op+'_ligand']))<=1e-6,
                          'matched starts and ligand')
                bands[op]=classify(x)
                for end in (t[-1]-200,t[-1]):
                    idx=(t>=end-100)&(t<=end)
                    max_span=max(max_span,float(np.max(np.ptp(x[idx],axis=0)/cell.upper_bounds)))
                    for states,f in zip(x[idx],F[idx]):
                        max_rate=max(max_rate,float(np.max(np.abs([cell.rhs(y,f) for y in states])/cell.upper_bounds)))
                    exp.check(np.all(bands[op][idx]==bands[op][-1]),'stable late labels')
            calls={}
            for j,name in enumerate(z['names'].tolist()):
                trip=''.join(bands[op][-1,j] for op in ('sham','G','N'))
                stays=bool(np.all(bands['sham'][:,j]=='C'))
                hit=stays and trip[1:]=='GN'
                times={op:sustained(t,bands[op][:,j],op) for op in ('G','N')}
                old=r['calls'][name]
                exp.check((trip,stays,hit,times)==(old['triple'],old['sham_stable'],old['both'],
                                                   old['first_sustained_sample']),'paired outcomes')
                calls[name]=dict(triplet=trip,sham_stable=stays,both=hit,first_sustained_sample=times)
            state_dist={name:float(np.max(abs(starts['post_pulse']-x)/cell.upper_bounds))
                        for name,x in starts.items() if name!='post_pulse'}
        cases.append(dict(history=key[0],spread=key[1],cell_id=key[2],calls=calls,
                          initial_distance_to_postpulse=state_dist))
    exp.check(not previous and not donors and max(max_span,max_rate)<=1e-6,'inventory and settling')
    totals={}
    for name in exp.STARTS:
        totals[name]=dict(triplets=dict(Counter(c['calls'][name]['triplet'] for c in cases)),
                          both=sum(c['calls'][name]['both'] for c in cases),
                          intact_stable=sum(c['calls'][name]['sham_stable'] for c in cases),
                          raw_G=sum(c['calls'][name]['triplet'][1]=='G' for c in cases),
                          raw_N=sum(c['calls'][name]['triplet'][2]=='N' for c in cases),
                          histories_with_both=sorted({c['history'] for c in cases if c['calls'][name]['both']}),
                          sustained_times={op:describe([r['calls'][name]['first_sustained_sample'][op] for r in cases
                                            if r['calls'][name]['first_sustained_sample'][op] is not None])
                                            for op in ('G','N')})
    differences={}
    for op in ('G','N'):
        diffs=[]
        for c in cases:
            before,after=(c['calls'][name]['first_sustained_sample'][op] for name in ('original','post_pulse'))
            if before is not None and after is not None:
                diffs.append(after-before)
        differences[op]=describe(diffs)
    paired_contrasts={}
    for name in ('original','pre_pulse','intact_late','unpulsed_late'):
        groups={}
        for c in cases:
            a,b=(c['calls'][start]['both'] for start in (name,'post_pulse'))
            change=('dual' if a else 'nondual')+'_to_'+('dual' if b else 'nondual')
            groups.setdefault(change,[]).append([c['history'],c['spread'],c['cell_id']])
        paired_contrasts[name]=groups
    write_json(folder/'recount.json',dict(cells=cases,case_count=len(cases)*len(exp.STARTS)*3,
               totals=totals,paired_comparator_to_post=paired_contrasts,
               paired_post_minus_original_time=differences,max_settling_rate=max_rate,
               max_settling_span=max_span))


if __name__=='__main__':
    main()
