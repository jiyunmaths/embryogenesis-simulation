"""Rebuild per-tag responses and pair them with the earlier depletion experiment."""
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from benchmarks.stage_response import progenitor_restored_state_rechallenge as study
from embryo.reporting import write_json

OPS = ('sham','G','N')


def classify(x):
    g,n = x[...,0]/2.202,x[...,1]/1.856
    return np.select([(g>=.8)&(n<=.1),(n>=.8)&(g<=.1),(g>=.25)&(n>=.25)],
                     ['G','N','C'], default='O')


def score(grid,bands):
    calls = {}
    for name,ops in bands.items():
        triple = ''.join(ops[k][-1] for k in OPS)
        eligible = bool(np.all(ops['sham']=='C'))
        first = {}
        for op in ('G','N'):
            if ops[op][-1]!=op:
                first[op]=None
                continue
            j=len(grid)-1
            while j and ops[op][j-1]==op:
                j-=1
            first[op]=float(grid[j])
        calls[name]=dict(triple=triple,sham_stable=eligible,G=eligible and triple[1]=='G',
                         N=eligible and triple[2]=='N',both=eligible and triple[1:]=='GN',
                         first_sustained_sample=first)
    return calls


def checksum(path):
    return sha256(path.read_bytes()).hexdigest()


def main():
    folder=Path(__file__).resolve().parent
    rows=json.loads((folder/'cells.json').read_text())
    parents=[{v['trace']:v for v in json.loads((m.REVIEW/'cells.json').read_text())}
             for m in (study.timed,study.replay)]
    groups=[]
    worst_rate=worst_span=0.
    paths=0
    for r in rows:
        name=r['trace']
        a,b=(mapping.pop(name) for mapping in parents)
        f1,f2,f3=(m.OUT/name for m in (study.timed,study.replay,study))
        assert checksum(f1)==a['sha256']==r['timed_sha256'] and checksum(f2)==b['sha256']==r['original_sha256']
        assert checksum(f3)==r['sha256'] and r['qualified']
        tag=[r['history'],r['spread'],r['cell_id']]
        cell=study.replay.parent.model.make_cell(r['gain'])
        scale=cell.upper_bounds
        with np.load(f1) as timed,np.load(f2) as old,np.load(f3) as z:
            assert timed['gain']==old['gain']==z['gain']==r['gain']
            assert timed['focal']==old['focal']==z['focal']==16*tag[0]+tag[2]
            t=z['times']
            assert t[-1] in (2600.,3400.) and np.array_equal(t,np.arange(0,t[-1]+1,5.))
            clock=old['times']
            assert np.array_equal(clock,t[:len(clock)])
            names=z['names'].tolist()
            old_names=old['names'].tolist()
            assert names==['restored_12','no_reduction','restored_22','original','intact_late']
            old_calls=score(clock,{n:{op:classify(old[op][:,i]) for op in OPS} for i,n in enumerate(old_names)})
            assert old_calls==b['calls']
            distance={n:{'start':0.,'path':0.} for n in ('original','post_pulse','intact_late')}
            observed={}
            for m in ('BDF','Radau'):
                starts=np.stack([timed[f't{tick}_{m}'][-1] for tick in (192,0,352)]+
                                [old['starts'][old_names.index(n)] for n in ('original','intact_late')])
                assert np.array_equal(starts,z['start_'+m]) and ''.join(classify(starts))=='CGNCC'
                bands={n:{} for n in names}
                for op in OPS:
                    x=z[op+'_'+m]
                    F=z['ligand_'+op]
                    assert np.array_equal(F[:len(clock)],old['ligand_'+op]) or np.max(
                        np.abs(F[:len(clock)]-old['ligand_'+op]))<=1e-6
                    assert np.isfinite(F).all() and F.min()>=0 and x.shape==(len(t),len(names),4)
                    assert np.isfinite(x).all() and np.max(np.abs(x[0]-starts)/scale)<=1e-12
                    relative=x/np.maximum(starts,scale)
                    assert relative.min()>=-1e-9 and relative.max()<=1+1e-9
                    assert np.max(abs(x-z[op+'_BDF'])/scale)<=1e-6
                    for i,n in enumerate(names):
                        bands[n][op]=classify(x[:,i])
                        for end in (t[-1]-200,t[-1]):
                            mask=(t>=end-100)&(t<=end)
                            w=x[mask,i]
                            rate=float(np.max(np.abs([cell.rhs(v,f) for v,f in zip(w,F[mask])])/scale))
                            span=float(np.max(np.ptp(w,axis=0)/scale))
                            assert max(rate,span)<=1e-6 and np.all(classify(w)==bands[n][op][-1])
                            worst_rate,worst_span=max(rate,worst_rate),max(span,worst_span)
                        if n in ('original','intact_late'):
                            assert np.max(np.abs(x[:len(clock),i]-old[op][:,old_names.index(n)])/scale)<=1e-6
                    for n,d in distance.items():
                        j=old_names.index(n)
                        d['start']=max(d['start'],float(np.max(abs(starts[0]-old['starts'][j])/scale)))
                        d['path']=max(d['path'],float(np.max(abs(x[:len(clock),0]-old[op][:,j])/scale)))
                calls=score(t,bands)
                assert calls==r['calls']
                observed=calls
            for n in ('original','intact_late'):
                assert observed[n]==old_calls[n]
            groups.append(dict(tag=tag,calls=observed,earlier_post_pulse=old_calls['post_pulse'],
                               previous_distances=distance))
            paths+=len(names)*3
    assert not any(parents) and len(groups)==23 and paths==json.loads((folder/'result.json').read_text())['paths']
    summaries={}
    for n in (*names,'earlier_post_pulse'):
        entries=[(g['tag'],g[n] if n=='earlier_post_pulse' else g['calls'][n]) for g in groups]
        both=[tag for tag,v in entries if v['both']]
        summaries[n]=dict(triplets=dict(Counter(v['triple'] for _,v in entries)),
                          sham_stable=sum(v['sham_stable'] for _,v in entries),both=len(both),
                          dual_histories=sorted({tag[0] for tag in both}),dual_tags=both,
                          G_end=sum(v['triple'][1]=='G' for _,v in entries),
                          N_end=sum(v['triple'][2]=='N' for _,v in entries))
    paired={}
    for n in ('original','earlier_post_pulse','intact_late'):
        contrasts={}
        for g in groups:
            prev=g[n] if n=='earlier_post_pulse' else g['calls'][n]
            now=g['calls']['restored_12']
            side=('both' if prev['both'] else 'other')+'_to_'+('both' if now['both'] else 'other')
            contrasts.setdefault(side,[]).append(g['tag'])
        paired[n]=contrasts
    write_json(folder/'recount.json',dict(verified_paths=paths,summary=summaries,comparisons=paired,cells=groups,
                                          max_settling_rate=worst_rate,max_settling_span=worst_span))
    print(f'Verified {paths} receiver paths in {len(groups)} tags.')


if __name__=='__main__':
    main()
