"""Reconstruct the dose responses, thresholds and control counts from saved arrays."""
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from benchmarks.stage_response import progenitor_ligand_retention as study
from embryo.reporting import write_json

OPS = ('sham', 'G', 'N')


def classify(x):
    g, n = x[...,0]/2.202, x[...,1]/1.856
    return np.select([(g>=.8)&(n<=.1), (n>=.8)&(g<=.1), (g>=.25)&(n>=.25)],
                     ['G','N','C'], default='O')


def sha(path):
    return sha256(path.read_bytes()).hexdigest()


def main():
    review = Path(__file__).resolve().parent
    rows = json.loads((review/'cells.json').read_text())
    parents = {r['trace']:r for r in json.loads((study.prior.REVIEW/'cells.json').read_text())}
    cells = []
    worst_rate = worst_span = 0.
    path_count = 0
    for r in rows:
        p = parents.pop(r['trace'])
        src, dst = study.prior.OUT/r['trace'], study.OUT/r['trace']
        assert sha(src) == r['parent_sha256'] == p['sha256'] and sha(dst) == r['sha256']
        cell = study.prior.source.parent.model.make_cell(p['gain'])
        limits = cell.upper_bounds
        with np.load(src) as old, np.load(dst) as new:
            assert new['gain'] == p['gain'] == r['gain'] and new['focal'] == p['focal'] == 16*r['history']+r['cell_id']
            starts = np.stack([old[f'post_pulse_{op}_intact_BDF'][-1] for op in OPS])
            assert np.array_equal(starts,new['starts'])
            intact = float(new['intact'])
            assert all(p['cases'][f'post_pulse_{op}_intact']['ligand']==intact for op in OPS)
            eligible = str(classify(starts[2]))
            calls, normalized_markers = {}, {}
            ticks = sorted(int(k.split('_')[0][1:]) for k in new.files if k.endswith('_sham_BDF') and k.startswith('d'))
            assert ticks == sorted(map(int,r['doses'])) and set(range(0,257,32)).issubset(ticks)
            for tick in ticks:
                labels, endpoints = [], {}
                for i,op in enumerate(OPS):
                    pref = f'd{tick}_{op}'
                    t = new[pref+'_time']
                    rec = r['doses'][str(tick)][op]
                    ligand = tick*intact/256.
                    assert rec['ligand']==ligand and rec['qualified']
                    assert t[-1] in (2600.,3400.,6800.) and np.array_equal(
                        t, np.r_[np.arange(201)*.5, np.arange(105.,t[-1]+1.,5.)])
                    b, ref = new[pref+'_BDF'], new[pref+'_Radau']
                    assert np.max(np.abs(b-ref)/limits)<=1e-6
                    call = str(classify(b[-1]))
                    for values in (b,ref):
                        assert values.shape==(len(t),4) and np.isfinite(values).all()
                        assert np.max(np.abs(values[0]-starts[i])/limits)<=1e-12
                        relative = values/np.maximum(starts[i],limits)
                        assert relative.min()>=-1e-9 and relative.max()<=1+1e-9
                        assert str(classify(values[-1]))==call==rec['endpoint']
                        if tick==256:
                            assert np.max(np.abs(values-starts[i])/limits)<=1e-6
                        for end in (t[-1]-200,t[-1]):
                            w = values[(t>=end-100)&(t<=end)]
                            rate = float(np.max(np.abs([cell.rhs(v,ligand) for v in w])/limits))
                            span = float(np.max(np.ptp(w,axis=0)/limits))
                            assert max(rate,span)<=1e-6 and np.all(classify(w)==call)
                            worst_rate, worst_span = max(worst_rate,rate), max(worst_span,span)
                    labels.append(call)
                    endpoints[op] = b[-1,:2]/limits[:2]
                    path_count += 1
                calls[tick] = ''.join(labels)
                normalized_markers[tick] = endpoints
            assert calls[0]=='NNN' and calls[256]==''.join(classify(starts))
            brackets = [(lo,hi) for lo,hi in zip(ticks,ticks[1:]) if
                        (calls[lo][1]=='G') != (calls[hi][1]=='G')]
            assert all(hi-lo==1 for lo,hi in brackets) and [list(b) for b in brackets]==r['brackets']
            edges = []
            for lo,hi in brackets:
                f = np.array([lo,hi])*intact/256
                response = cell.erk_scale*f/(cell.parameters['Kd']+f)
                edges.append(dict(ticks=[lo,hi], ligand=f, effective=response, below=calls[lo], above=calls[hi],
                                  normalized_G_N_below=normalized_markers[lo], normalized_G_N_above=normalized_markers[hi]))
            cells.append(dict(history=r['history'], spread=r['spread'], cell_id=r['cell_id'], gain=r['gain'],
                              intact=intact, N_arm_start=eligible, edges=edges,
                              triplets={str(k):v for k,v in calls.items()},
                              screen_markers={str(t):normalized_markers[t] for t in range(0,257,32)}))
    assert not parents and path_count==json.loads((review/'result.json').read_text())['paths']
    grid = {}
    for tick in range(0,257,32):
        groups = [c['triplets'][str(tick)] for c in cells]
        grid[str(tick)] = dict(triplets=dict(Counter(groups)), G_copy=dict(Counter(v[1] for v in groups)),
                               sham_copy=dict(Counter(v[0] for v in groups)),
                               N_initial_high=dict(Counter(c['triplets'][str(tick)][2] for c in cells if c['N_arm_start']=='N')),
                               N_initial_double=dict(Counter(c['triplets'][str(tick)][2] for c in cells if c['N_arm_start']=='C')))
    single = all(len(c['edges'])==1 and c['edges'][0]['above'][1]=='G' for c in cells)
    summary = dict(single_upward_bracket_each=single, grid=grid)
    if single:
        for key in ('ticks','ligand','effective'):
            arr = np.array([c['edges'][0][key] for c in cells])
            summary[key] = dict(min=arr.min(axis=0), median=np.median(arr,axis=0), max=arr.max(axis=0),
                                max_lower=arr[:,0].max(), min_upper=arr[:,1].min())
        summary['overlap_effective'] = summary['effective']['max_lower'] < summary['effective']['min_upper']
        summary['G_just_below'] = dict(Counter(c['edges'][0]['below'][1] for c in cells))
    write_json(review/'recount.json',dict(paths=path_count, max_rate=worst_rate, max_span=worst_span,
                                          summary=summary, cells=cells))
    print(f'Verified {path_count} paths in {len(cells)} tags.')


if __name__=='__main__':
    main()
