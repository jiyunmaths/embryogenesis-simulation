"""Recount focal outcomes directly from stored native IDs and continuous trajectories."""
import argparse
from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path

import numpy as np

from benchmarks.stage_response import progenitor_number as run
from embryo.reporting import write_json


def recount(folder):
    records={}
    for path in sorted(folder.glob('s*-h*/done.json')):
        manifest=json.loads(path.read_text())
        s,h=manifest['spread'],manifest['history']
        specs=defaultdict(list)
        for r in manifest['specs']:
            specs[r['tissue']].append(r)
        for j,meta in enumerate(manifest['tissues']):
            ids=list(meta['ids'])
            selected=sorted({r['focal'] for r in specs[j]})
            initial={t:True for t in selected}
            final={}
            for block in meta['blocks']:
                with np.load(path.parent/f'p{j}-t{block["end"]}.npz') as z:
                    for op in ('sham','G','N'):
                        gone=manifest['targets'].get(op,[])
                        matched=[i for i in ids if i not in gone]
                        columns=4*np.array([matched.index(t) for t in selected])
                        y=z[op]
                        g,n=y[:,columns]/2.202,y[:,columns+1]/1.856
                        if op=='sham':
                            for t,ok in zip(selected,np.all((g>=.25)&(n>=.25),axis=0)): initial[t]&=bool(ok)
                        final[op]=dict(zip(selected,np.select([(g[-1]>=.8)&(n[-1]<=.1),(g[-1]<=.1)&(n[-1]>=.8),
                                                              (g[-1]>=.25)&(n[-1]>=.25)],['G','N','C'],default='O')))
            for row in specs[j]:
                t=row['focal']
                trip=''.join(final[op][t] for op in ('sham','G','N'))
                records[s,h,t%16,row['arm'],row['choice']]=(trip,initial[t],initial[t] and trip=='CGN')
    return records


def main(final):
    records=recount(run.OUT)
    ntag=Counter((s,h) for s,h,t,a,j in records if a=='native')
    outcomes=defaultdict(Counter)
    per_cell=defaultdict(list)
    for (s,h,t,arm,j),(trip,stays,v) in records.items():
        native=records[s,h,t,'native',0][-1]
        group='singleton' if ntag[s,h]==1 else 'multiple'
        key=arm+'/'+group
        counts=outcomes[key]
        counts['n']+=1
        counts['dual']+=v
        counts['gain']+=v and not native
        counts['loss']+=native and not v
        counts['sham_exits']+=not stays
        per_cell[key,s,h,t].append(bool(v))
    exact=defaultdict(Counter)
    for (key,s,h,t),values in per_cell.items():
        native=records[s,h,t,'native',0][-1]
        exact[key]['focals']+=1
        exact[key]['preserved_in_every_choice' if native else 'gained_in_every_choice']+=all(values)
        exact[key]['preserved_in_any_choice' if native else 'gained_in_any_choice']+=any(values)
    if not final:
        print('eligible preparations',len(ntag))
        for k in ('native/singleton','add_C/singleton','remove_all/multiple','refill_C/multiple','refill_single/multiple'):
            print(k,dict(outcomes[k]))
        return
    with gzip.open(run.REVIEW/'focals.jsonl.gz','rt') as f:
        original={}
        for l in f:
            r=json.loads(l)
            original[r['spread'],r['history'],r['cell_id'],r['arm'],r['choice']]=(r['triple'],r['stable'],r['both'])
    assert original==records
    write_json(run.REVIEW/'endpoint_check.json',{'independent_matches':len(original),'counts':outcomes,'unique_focals':exact})


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--final',action='store_true')
    main(parser.parse_args().final)
