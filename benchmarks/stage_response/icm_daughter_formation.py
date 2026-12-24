"""Independent marker calibration, fixed-ICM entry reference and birth-aligned daughter paths."""
import csv
import json
import re
from collections import Counter
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from benchmarks.stage_response.double_positive_formation import (
    MOVIES, REVIEW as PREVIOUS, ROOT, classify, movie_inputs, sha,
)

REVIEW = ROOT / 'archive/study-reviews/2026-11-23-icm-daughter-formation'
PROTOCOL = ROOT / 'docs/icm_daughter_formation_protocol.md'
AUTHOR = MOVIES / 'live-reporter-qualification-v1/source/data/load_dataset.m'
HORIZONS = (4, 8, 12)


@dataclass
class Movie:
    spec: dict
    names: np.ndarray
    frames: np.ndarray
    children: list
    markers: np.ndarray
    flags: np.ndarray
    final_icm: np.ndarray

    def __post_init__(self):
        first = int(np.flatnonzero(np.bincount(self.frames)>=32)[0])
        stride = self.spec['stride']
        self.entry = first + (-first) % stride
        self.final_frame = int(self.frames.max())
        self.baseline = (self.frames==self.entry) & ~self.flags & np.isfinite(self.markers).all(axis=1)
        self.center = self.iqr = None
        if np.any(self.baseline):
            quartiles = np.quantile(self.markers[self.baseline], [.25,.5,.75], axis=0)
            self.center = quartiles[1]
            self.iqr = quartiles[2]-quartiles[0]
            if self.baseline.sum()<8 or np.any(self.iqr<=0):
                raise ValueError('Invalid baseline reference')


def terminal_calibration(m):
    section = AUTHOR.read_text().split("Tree = load('NG-2_graph_signal_t1_t202.mat');")
    if len(section)!=2:
        raise ValueError('Unexpected NG-2 long annotation')
    section = section[1].split('Tree = load(')[0]
    def field(key):
        chunk = re.search(r'Tree\.'+key+r'\s*=\s*\{([^}]*)\};',section).group(1)
        return re.findall(r"'([^']+)'",chunk)
    ids, labels = field('final_ICM_names'), field('final_ICM_fates')
    if len(set(ids))!=len(ids) or set(labels)!={'PE','EPI-1','EPI-2','DP'}:
        raise ValueError('Unexpected calibration annotations')
    lookup = {v:i for i,v in enumerate(m.names)}
    info = []
    for node, label in zip(ids,labels,strict=True):
        i = lookup[node]
        if m.frames[i]!=max(m.frames) or m.flags[i] or not np.isfinite(m.markers[i]).all():
            raise ValueError('Calibration requires an observed terminal node')
        info.append(dict(node=node, label=label, raw=m.markers[i].tolist()))
    train = [r for r in info if r['label']!='DP']
    epi = np.array([r['label'].startswith('EPI') for r in train])
    x = np.array([r['raw'] for r in train])
    if min(epi.sum(),(~epi).sum())<3:
        raise ValueError('Insufficient reference group')
    cutoffs, checks = [], {}
    for j, channel in enumerate(('NANOG','GATA6')):
        positive = epi if j==0 else ~epi
        v = x[:,j]
        pos, neg = np.median(v[positive]), np.median(v[~positive])
        if pos<=neg:
            raise ValueError('Unexpected reference ordering')
        cutoffs.append((pos+neg)/2)
        pred = []
        for i in range(len(v)):
            keep = np.arange(len(v))!=i
            cut = (np.median(v[keep & positive])+np.median(v[keep & ~positive]))/2
            pred.append(v[i]>=cut)
        pred=np.asarray(pred)
        sens, spec = np.mean(pred[positive]), np.mean(~pred[~positive])
        checks[channel] = dict(positive_median=pos, negative_median=neg, sensitivity=sens,
                               specificity=spec, inside_reference_gate=bool(min(sens,spec)>=.8))
    raw = np.array(cutoffs)
    std = (raw-m.center)/m.iqr
    if not np.allclose(m.center+std*m.iqr,raw,atol=1e-12,rtol=0):
        raise ValueError('Failed reference mapping')
    return dict(reference_movie='NG-2',marker_order=['NANOG','GATA6'],labels=dict(Counter(labels)),
                reference_cells=info,raw_cutoffs=raw.tolist(),standardized_cutoffs=std.tolist(),
                baseline_median=m.center.tolist(),baseline_iqr=m.iqr.tolist(),diagnostics=checks)


def channel_classes(values, cuts):
    n, g = (values >= cuts).T
    labels = np.select([n & g,n,g],['D','N','G'],default='L')
    labels[~np.isfinite(values).all(axis=1)]='?'
    return labels


def same_cell(m, i, states, anchor):
    """Follow one cell on the original hourly grid, stopping before a daughter."""
    birth = int(m.frames[i])
    first = birth+(anchor-birth)%4
    codes=[]
    while True:
        frame = int(m.frames[i])
        if m.flags[i]:
            return first,codes,'flag',[]
        if (frame-anchor)%4==0:
            if states[i]=='?':
                return first,codes,'missing',[]
            codes.append(str(states[i]))
        kids=m.children[i]
        if len(kids)!=1:
            reason = 'division' if kids else ('movie_end' if frame==m.final_frame else 'track_end')
            return first,codes,reason,kids
        i=kids[0]


def read_at(codes, h, why, offset):
    if len(codes)<=h:
        return dict(outcome=why)
    state = codes[h]
    if any(v!=state for v in codes[h-4:h+1]):
        return dict(outcome='changed')
    start=h
    while start>0 and codes[start-1]==state:
        start-=1
    # Already single-positive on the first post-birth sample is left-censored.
    return dict(outcome=state, first_seen_age_h=offset+start,
                onset_after_age_h=offset+start-1 if start else None,
                left_censored=(start==0))


def families(m, states, founder_ids):
    rows=[]
    for i in founder_ids:
        _,mother,reason,kids=same_cell(m,i,states,m.entry)
        row=dict(founder=str(m.names[i]),mother_end=reason,mother_hourly=''.join(mother),daughters=[])
        for k in kids:
            birth=int(m.frames[k])
            first,codes,stop,_=same_cell(m,k,states,m.entry)
            offset=(first-birth)/4
            row['daughters'].append(dict(birth_id=str(m.names[k]),birth_h=(birth-m.entry)/4,
                sampling_offset_h=offset, hourly=''.join(codes),stop=stop,
                scores={str(h):read_at(codes,h,stop,offset) for h in HORIZONS}))
        rows.append(row)
    return rows


def digest(families_by_unit):
    result={}
    for u,rows in families_by_unit.items():
        ds=[d for r in rows for d in r['daughters']]
        report=dict(founders=len(rows), divisions=sum(len(r['daughters'])==2 for r in rows),
                    founder_stops=dict(Counter(r['mother_end'] for r in rows)), daughters=len(ds), horizons={})
        for h in HORIZONS:
            key=str(h)
            scores=Counter(d['scores'][key]['outcome'] for d in ds)
            observed=len(ds)-sum(scores[s] for s in ('division','movie_end','track_end','flag','missing'))
            pairs=Counter('/'.join(sorted(d['scores'][key]['outcome'] for d in r['daughters']))
                          for r in rows if r['daughters'])
            report['horizons'][key]=dict(counts=dict(scores),observed=observed,sister_pairs=dict(pairs))
        result[u]=report
    return result


def fixed_embryos():
    path=MOVIES/'source/FGF_all_pooled_trans.csv'
    if sha(path)!='79f133909665b259573dfa2188f98cc54aafd742c9e384bce14e83c4967e63e0':
        raise ValueError('Fixed-cell dataset changed')
    cells={}
    with path.open(newline='') as f:
        for r in csv.DictReader(f):
            if (r['Treatment']!='Littermate' or int(r['Cellcount']) not in (32,33)
                    or r['Markers']!='C2G6NG' or r['Embryo_ID'].startswith('082015')):
                continue
            key=r['Embryo_ID'],r['Cell_ID']
            val=int(r['Cellcount']),r['TE_ICM'],r['Identity.km']
            if key in cells and cells[key]!=val:
                raise ValueError('Conflicting fixed cell IDs')
            cells[key]=val
    by={}
    for (u,_),(size,which,profile) in cells.items():
        item=by.setdefault(u,dict(size=size,profiles=Counter(),tracked=0))
        item['tracked']+=1
        if which=='ICM':
            if profile not in ('DP','DN','PRE','EPI'):
                raise ValueError('Missing ICM phenotype')
            item['profiles'][profile]+=1
    for item in by.values():
        if item['tracked']!=item['size']:
            raise ValueError('Incomplete fixed embryo')
    return by


def main():
    movies={u:Movie(*args) for u,args in movie_inputs()}
    cal=terminal_calibration(movies['NG-2'])
    original=json.loads((PREVIOUS/'founders.json').read_text())['movie_32_0.25_12']
    cohort={}
    marker_names={}
    paths_by_rule={}
    summary={}
    worklist=[]
    for u,m in movies.items():
        tracked=np.flatnonzero(m.frames==m.entry)
        cohort[u]=dict(entry_frame=m.entry,tracked=len(tracked),joint_usable=int(m.baseline.sum()),
                       baseline_icm_verified=0,all_terminal_icm=int(sum(m.baseline & m.final_icm)))
        worklist += [dict(movie=u,recording=m.spec['file'],frame=m.entry,node=str(m.names[i]),
                          icm_at_entry='unknown') for i in tracked if m.baseline[i]]
    for rule in ('transported','raw','previous'):
        units={}
        marker_names[rule]={}
        for u,m in movies.items():
            if not m.baseline.any() or (rule!='previous' and u=='NG-2'):
                continue
            if rule=='previous':
                states,cuts=classify(m.markers,m.markers[m.baseline],.25)
            else:
                cuts=m.center+m.iqr*np.array(cal['standardized_cutoffs']) if rule=='transported' else np.array(cal['raw_cutoffs'])
                states=channel_classes(m.markers,cuts)
                cuts=cuts.tolist()
            initial=m.baseline & (states=='D')
            founders=np.flatnonzero(initial & m.final_icm)
            if rule=='previous':
                assert {m.names[i] for i in founders}=={r['cell'] for r in original if r['unit']==u and r['final_icm_subtree']}
            marker_names[rule][u]=dict(raw_cutoffs=cuts,all_start_dp=int(initial.sum()),
                                       subtree_dp=len(founders),subtree_start_profiles=dict(Counter(states[m.baseline & m.final_icm])))
            units[u]=families(m,states,founders)
        paths_by_rule[rule]=units
        summary[rule]=digest(units)
    result=dict(primary_icm_formation_rate=None,primary_status='Entry-frame ICM labels and assay-matched negative controls unavailable',independent_negative_controls_verified=False,
                cohort=cohort,thresholds=cal,eligibility=marker_names,results=summary,
                fixed_snapshots=fixed_embryos(),protocol_sha256=sha(PROTOCOL))
    REVIEW.mkdir(parents=True,exist_ok=True)
    for name,obj in [('result',result),('families',paths_by_rule),('entry_annotation_worklist',worklist)]:
        (REVIEW/f'{name}.json').write_text(json.dumps(obj,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
