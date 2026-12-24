"""Audit parent checkpoints and reconstruct restoration outcomes from both solvers."""
from collections import Counter, defaultdict
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from benchmarks.stage_response import progenitor_ligand_restoration as run
from embryo.reporting import write_json


def band(x):
    g, n = x[...,0]/2.202, x[...,1]/1.856
    return np.select([(g>=.8)&(n<=.1),(n>=.8)&(g<=.1),(g>=.25)&(n>=.25)],
                     ['G','N','C'],default='O')


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def audit(path, time, cell, level, start, original, hold):
    scale = cell.upper_bounds
    assert path.shape == (len(time),4) and np.isfinite(path).all()
    assert np.max(np.abs(path[0]-start)/scale) <= 1e-12
    relative = path/np.maximum(start,scale)
    assert relative.min() >= -1e-9 and relative.max() <= 1.+1e-9
    labels = band(path)
    if hold:
        assert np.max(np.abs(path-start)/scale) <= 1e-6 and labels[-1] == band(start)
    max_rate = max_span = 0.
    for end in (time[-1]-200.,time[-1]):
        window = path[(time>=end-100.)&(time<=end)]
        span = np.max(np.ptp(window,axis=0)/scale)
        rate = np.max(np.abs([cell.rhs(v,level) for v in window])/scale)
        assert max(span,rate)<=1e-6 and np.all(band(window)==labels[-1])
        max_span,max_rate = max(max_span,span),max(max_rate,rate)
    first = None
    if labels[-1] == 'G':
        idx = len(labels)-1
        while idx and labels[idx-1]=='G':
            idx -= 1
        first = float(time[idx])
    distance = float(np.linalg.norm((path[-1]-original)/scale,ord=np.inf))
    return str(labels[-1]),first,distance,max_rate,max_span


def main():
    review = Path(__file__).resolve().parent
    rows = json.loads((review/'cells.json').read_text())
    parents = {p['trace']:p for p in json.loads((run.parent.REVIEW/'cells.json').read_text())}
    points = []
    max_rate = max_span = 0.
    cells = []
    for row in rows:
        p = parents.pop(row['trace'])
        parent_file,new_file = run.parent.OUT/p['trace'],run.OUT/row['trace']
        assert digest(parent_file)==row['parent_sha256']==p['sha256'] and digest(new_file)==row['sha256']
        tag = [row['history'],row['spread'],row['cell_id']]
        assert row['focal']==16*tag[0]+tag[2]==p['focal'] and p['gain']==row['gain']
        cell = run.prior.source.parent.model.make_cell(p['gain'])
        primary = {}
        with np.load(parent_file) as before, np.load(new_file) as after:
            assert after['focal']==before['focal']==row['focal'] and after['gain']==before['gain']==row['gain']
            intact = float(before['intact'])
            assert after['intact']==intact==row['intact'] and np.array_equal(after['baseline'],before['starts'])
            for tick in (224,192,256):
                for i,op in enumerate(('sham','G','N')):
                    key = f'd{tick}_{op}'
                    start,original = before[key+'_BDF'][-1],before['starts'][i]
                    before_label = str(band(start))
                    assert np.max(abs(start-before[key+'_Radau'][-1])/cell.upper_bounds)<=1e-6
                    assert before_label==p['doses'][str(tick)][op]['endpoint']
                    for action in (('hold','restore') if tick!=256 else ('hold',)):
                        prefix = key+'_'+action
                        c = row['cases'][prefix]
                        hold = action=='hold'
                        level = intact*(tick/256 if hold else 1.)
                        t = after[prefix+'_time']
                        assert t[-1] in (2600.,3400.,6800.) and np.array_equal(
                            t,np.r_[np.arange(201)*.5,np.arange(105.,t[-1]+1.,5.)])
                        assert c['ligand']==level and c['qualified'] and c['stop']==t[-1]
                        b,r = after[prefix+'_BDF'],after[prefix+'_Radau']
                        assert np.max(abs(b-r)/cell.upper_bounds)<=1e-6
                        for path in (r,b):
                            final,first,distance,rate,span = audit(path,t,cell,level,start,original,hold)
                            assert (before_label,final,first,distance<=1e-6)==(
                                c['initial'],c['endpoint'],c['first_sustained_G'],c['baseline_recovered'])
                            max_rate,max_span = max(max_rate,rate),max(max_span,span)
                        assert abs(distance-c['baseline_distance'])<=1e-12
                        obs = dict(tag=tag,tick=tick,op=op,action=action,baseline=str(band(original)),
                                   at_switch=before_label,final=final,first_sustained_G=first,distance=distance)
                        points.append(obs)
                        if op=='G' and not hold:
                            primary[str(tick)] = obs
        cells.append(dict(tag=tag,primary=primary))
    assert not parents and len(points)==345
    groups = defaultdict(list)
    for v in points:
        label = f"{v['tick']}/{v['op']}/{v['action']}/{v['at_switch']}"
        groups[label].append(v)
    summary = {}
    for label,group in groups.items():
        times = [v['first_sustained_G'] for v in group if v['first_sustained_G'] is not None]
        summary[label] = dict(n=len(group),histories=sorted({v['tag'][0] for v in group}),
                              ends=dict(Counter(v['final'] for v in group)),
                              recovered_baseline=sum(v['distance']<=1e-6 for v in group),
                              max_baseline_distance=max(v['distance'] for v in group),
                              recovery_time_min_median_max=np.quantile(times,[0,.5,1]) if times else None)
    paired = Counter(c['primary']['224']['final']+c['primary']['192']['final'] for c in cells)
    write_json(review/'recount.json',dict(paths=len(points),cells=cells,groups=summary,
                                          paired_87_then_75=dict(paired),max_rate=max_rate,max_span=max_span))
    print(f'Verified {len(points)} paths from {len(cells)} tagged cells.')


if __name__=='__main__':
    main()
