"""Compare early and sustained reporter bias on the same terminal daughter paths."""
import argparse
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
from scipy.stats import rankdata

from benchmarks.stage_response import hour16_opposition as previous

reader, lineage = previous.reader, previous.lineage
ROOT = previous.ROOT
STUDY = '2026-11-24-four-hour-marker-prediction'
PIN = ROOT/'archive/study-launches'/STUDY/'registration.json'
REVIEW = ROOT/'archive/study-reviews'/STUDY
PROTOCOL = ROOT/'docs/four_hour_marker_prediction_protocol.md'
SCORES = ('snapshot','four_hours','hour20','including_snapshot')


def register():
    previous.verify()
    src = Path(__file__).resolve()
    files = [src,src.with_name('four_hour_marker_prediction_audit.py'),PROTOCOL,previous.PIN,
             previous.REVIEW/'result.json',previous.REVIEW/'audit.json',Path(previous.__file__)]
    assert reader.read(previous.REVIEW/'audit.json')['result_sha256']==lineage.sha(previous.REVIEW/'result.json')
    lineage.write_new(PIN,dict(frozen_utc=datetime.now(timezone.utc).isoformat(),already_open=['NG-1','NG-2'],
                      inputs={str(p):lineage.sha(p) for p in files}))


def verify():
    previous.verify()
    for p,expected in reader.read(PIN)['inputs'].items():
        if lineage.sha(Path(p))!=expected:
            raise ValueError('Registered input changed: '+p)


def score_peers(observations):
    """Compute reference ranks on unique cells with a pair of measured reporters."""
    valid = {k:v for k,v in observations.items() if v is not None and np.isfinite(v).all()}
    if not valid:
        return {}
    x = np.asarray(list(valid.values()))
    ranks = (rankdata(x,axis=0)-.5)/len(x)
    center = np.median(x,axis=0)
    return {k:dict(score=float(.5+(n-g)/2),direction=previous.direction(pair,center))
            for k,(n,g),pair in zip(valid,ranks,x)}


def credit(score,target):
    value = round(score,12)
    if value==.5:
        return .5
    return float((value>.5)==bool(target))


def performance(rows,method):
    if not rows:
        return dict(accuracy=None,brier=None,auc=None,recall={'EPI':None,'PE':None})
    w = np.array([r['weight'] for r in rows])
    y = np.array([r['target'] for r in rows])
    p = np.array([r[method] for r in rows])
    cr = np.array([credit(a,b) for a,b in zip(p,y)])
    epi,pe = y==1,y==0
    auc = None
    if epi.any() and pe.any():
        p = p.round(12)
        pairs = np.outer(w[epi],w[pe])
        diff = p[epi,None]-p[pe]
        auc = float(np.average((diff>0)+.5*(diff==0),weights=pairs))
    return dict(accuracy=float(np.average(cr,weights=w)),
                brier=float(np.average((np.array([r[method] for r in rows])-y)**2,weights=w)),auc=auc,
                recall={label:float(np.average(cr[sel],weights=w[sel])) if sel.any() else None
                        for label,sel in [('EPI',epi),('PE',pe)]})


def summation(rows):
    return dict(paths=len(rows),mothers=len({r['cell'] for r in rows}),founders=len({r['founder'] for r in rows}),
                weight=sum(r['weight'] for r in rows))


def summarize(rows):
    paired = [r for r in rows if r['exclusion'] is None]
    labels = Counter()
    exclusions = Counter()
    for r in rows:
        labels[r['label'] or 'unlabelled']+=r['weight']
        if r['exclusion']:
            exclusions[r['exclusion']]+=r['weight']
    metrics = {key:performance(paired,key) for key in SCORES}
    literal = [r for r in paired if r['single16'] is not None]
    strict = [r for r in paired if r['strict'] is not None]
    switches = defaultdict(list)
    for r in paired:
        delta = credit(r['four_hours'],r['target'])-credit(r['snapshot'],r['target'])
        switches['improved' if delta>0 else 'worsened' if delta<0 else 'unchanged'].append(r['endpoint'])
    deletion = {}
    for f in sorted({r['founder'] for r in paired}):
        subset = [r for r in paired if r['founder']!=f]
        if subset:
            deletion[f] = performance(subset,'snapshot')['brier']-performance(subset,'four_hours')['brier']
    return dict(enrolled=summation(rows), paired=summation(paired), all_label_weights=dict(labels),
                excluded_weight=dict(exclusions), metrics=metrics, switched_endpoints=dict(switches),
                founder_deleted_brier_gains=deletion, literal_single_frame=dict(cohort=summation(literal),
                   metrics={k:performance(literal,k) for k in ('single16','four_hours','hour20')}),
                strict=dict(cohort=summation(strict),metrics={k:performance(strict,k) for k in ('snapshot','strict')},
                            coverage=summation(strict)['weight']/summation(paired)['weight'] if paired else None))


def score(unit,old):
    spec = reader.read(reader.CONFIG)['recordings'][unit]
    m = reader.movie(spec)
    ids,labels = reader.annotation(spec)
    cells,_ = previous.cohort_at_landmark(m,old['entry_frame'],set(ids))
    snapshot = score_peers({i:c['raw'] for i,c in cells.items()})
    observed = {}
    for h in range(16,21):
        offset = 4*(h-16)
        nodes = {path[offset] for c in cells.values() for path,_ in c['paths'] if len(path)>offset}
        observed[h] = score_peers({i:m['xy'][i] for i in nodes})
    old_dirs = {r['cell']:r['direction'] for r in old['cells']}
    rows = []
    for i,c in cells.items():
        side = snapshot[i]['direction'] if i in snapshot else '?'
        name = m['names'][i]
        assert old_dirs[name]==side
        for path,w in c['paths']:
            end = m['names'][path[-1]]
            target_side = previous.class_side(labels.get(end))
            readings = {}
            for h in range(16,21):
                off = 4*(h-16)
                if off<len(path) and path[off] in observed[h]:
                    readings[h] = dict(node=m['names'][path[off]],**observed[h][path[off]])
            raw = [readings[h] for h in range(17,21) if h in readings]
            scores = [r['score'] for r in raw]
            directions = {r['direction'] for r in raw}
            base = snapshot[i]['score'] if i in snapshot else None
            strict = None
            if len(raw)==4 and len(directions)==1:
                strict = {'N':1.,'G':0.}.get(raw[0]['direction'])
            reasons = []
            if target_side not in ('N','G'):
                reasons.append('nonbinary_or_unknown_label')
            if base is None:
                reasons.append('no_snapshot')
            if len(raw)!=4:
                reasons.append('incomplete_four_hours')
            rows.append(dict(cell=name,founder=c['founder'],endpoint=end,weight=w,side=side,label=labels.get(end),
                       target=int(target_side=='N') if target_side in ('N','G') else None, readings=readings,
                       snapshot=base, single16=readings[16]['score'] if 16 in readings else None, strict=strict,
                       hour20=readings[20]['score'] if 20 in readings else None,
                       four_hours=sum(scores)/4 if len(scores)==4 else None,
                       including_snapshot=(base+sum(scores))/5 if len(scores)==4 and base is not None else None,
                       exclusion='+'.join(reasons) or None))
    selected = [r for r in rows if r['side'] in ('N','G')]
    assert {(r['cell'],r['endpoint'],r['weight']) for r in selected}=={
           (r['cell'],r['endpoint'],r['weight']) for r in old['paths']}
    assert all(sum(r['weight'] for r in rows if r['cell']==name)==1 for name in old_dirs)
    return dict(entry_frame=old['entry_frame'],final_hour=old['end_hour'], eligible=summation(rows),
                primary=summarize(selected),all_measured=summarize([r for r in rows if r['snapshot'] is not None]),
                peer_counts={'snapshot':len(snapshot),**{str(h):len(rs) for h,rs in observed.items()}},rows=rows)


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action',choices=['register','run'])
    if parser.parse_args().action=='register':
        register()
    else:
        verify()
        old = reader.read(previous.REVIEW/'result.json')['movies']
        lineage.write_new(REVIEW/'result.json',dict(registration_sha256=lineage.sha(PIN),
                          scored_utc=datetime.now(timezone.utc).isoformat(),
                          movies={u:score(u,old[u]) for u in ('NG-1','NG-2')}))
