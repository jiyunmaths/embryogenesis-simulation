"""Recount saved tagged paths and describe the initial change in ligand production."""
import gzip
import json
from collections import Counter
from pathlib import Path

import numpy as np

from benchmarks.stage_response import progenitor_number as parent
from embryo.reporting import write_json


def check(condition, message):
    if not condition:
        raise ValueError(message)


def marker_trace(path):
    # Reconstruct the same normalized marker thresholds directly from their definition.
    g, n = path[:, 0]/2.202, path[:, 1]/1.856
    labels = np.full(len(g), 'O')
    labels[(g >= .25) & (n >= .25)] = 'C'
    labels[(g >= .8) & (n <= .1)] = 'G'
    labels[(n >= .8) & (g <= .1)] = 'N'
    return labels


def describe(values):
    values = np.asarray(values)
    return dict(minimum=values.min(), median=np.median(values), maximum=values.max(),
                positive=int(np.sum(values > 0)))


def main():
    review = Path(__file__).resolve().parent
    folder = parent.OUT.with_name('progenitor-peer-ligand-replay-v1')
    rows = json.loads((review/'cells.json').read_text())
    parent_rows = [json.loads(line) for line in gzip.open(parent.REVIEW/'focals.jsonl.gz', 'rt')]
    parent_calls = {(r['history'], r['spread'], r['cell_id']): r for r in parent_rows if r['arm']=='native'}
    selected = {(r['history'], r['spread'], r['cell_id']) for r in parent_rows if r['arm']=='remove_all'
                and r['both'] and not parent_calls[r['history'], r['spread'], r['cell_id']]['both']}
    check(len(rows)==len(selected)==23, 'cohort size')
    cases, populations = [], {}
    ligand_params = parent.model.ligand()
    for r in rows:
        h, s, cell_id, focal = (r[k] for k in ('history','spread','cell_id','focal'))
        selected.remove((h,s,cell_id))
        check(focal==16*h+cell_id, 'cell ID')
        name = f's{s}-h{h}'
        manifest = json.loads((parent.OUT/name/'done.json').read_text())
        path = folder/r['trace']
        check(parent.audit.digest(path)==r['sha256'], 'replay checksum')
        slopes, triples, sham = {}, {}, {}
        with np.load(path) as data:
            t=data['times']
            for source in ('native','remove_all'):
                entry, = [v for v in manifest['specs'] if v['arm']==source and v['focal']==focal]
                tissue = manifest['tissues'][entry['tissue']]
                source_file = parent.OUT/name/f"p{entry['tissue']}-t{tissue['blocks'][0]['end']}.npz"
                check(parent.audit.digest(source_file)==tissue['blocks'][0]['sha256'], 'source input')
                source_ids = [i for i in tissue['ids'] if i not in manifest['targets']['G']]
                with np.load(source_file) as archive:
                    start = archive['G'][0]
                    cells = start[:-3].reshape(len(source_ids),4)
                    q = parent.ligand_production(ligand_params,cells[:,1])
                    slopes[source] = q.mean()-ligand_params['kdf']*start[-3]
                triple = ''
                for op in ('sham','G','N'):
                    ids = list(data[op+'_ids'])
                    expected = [i for i in range(16*h,16*h+16) if i not in r['removed_peers'] and
                                i not in manifest['targets'].get(op,[])]
                    check(ids==expected and focal in ids,'receiver roster')
                    path = data[f'{source}_{op}_receiver'][:,ids.index(focal)]
                    labels = marker_trace(path)
                    if op=='sham':
                        sham[source]=bool((labels=='C').all())
                    triple += labels[-1]
                check(r['calls'][source]['triple']==triple and r['calls'][source]['sham_stable']==sham[source],
                      'tagged calls disagree')
                triples[source] = triple
            new, old = data['remove_all_G_ligand'], data['native_G_ligand']
            delta = new-old
            check(new[0]==old[0], 'initial ligand')
            i, = np.flatnonzero(t==100)
            cases.append(dict(history=h, spread=s, cell_id=cell_id, triples=triples, sham=sham,
                              initial_slope_delta=slopes['remove_all']-slopes['native'],
                              delta_at_100=delta[i], percent_change_at_100=100*delta[i]/old[i],
                              greater_at_all_saved_positive_times=bool(np.all(delta[1:]>0))))
            populations[h,s] = True
    check(not selected, 'missed responders')
    report=dict(cells=len(cases), preparations=len(populations), matched_marker_endpoints=6*len(cases),
                calls={s:dict(Counter(r['triples'][s] for r in cases)) for s in ('native','remove_all')},
                greater_throughout=sum(r['greater_at_all_saved_positive_times'] for r in cases),
                initial_slope_delta=describe([r['initial_slope_delta'] for r in cases]),
                percent_change_at_100=describe([r['percent_change_at_100'] for r in cases]),
                cases=cases)
    write_json(review/'recount.json',report)


if __name__=='__main__':
    main()
