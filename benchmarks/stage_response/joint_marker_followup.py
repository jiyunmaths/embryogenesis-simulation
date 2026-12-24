"""Test transfer of a two-marker readout and follow its 16-hour calls through division."""
import argparse
import json
import re
from collections import Counter, defaultdict
from itertools import product
from pathlib import Path

import numpy as np

from benchmarks.stage_response import calibrated_formation as previous
from benchmarks.stage_response.raw_division import topology

ROOT = previous.ROOT
CONFIG = Path(__file__).with_name('raw_division_config.json')
PROTOCOL = ROOT / 'docs/joint_marker_followup_protocol.md'
LAUNCH = ROOT / 'archive/study-launches/2026-11-24-joint-marker-followup'
REVIEW = ROOT / 'archive/study-reviews/2026-11-24-joint-marker-followup'
NATIVE = previous.MOVIES / 'live-reporter-python-reader-v1/extraction-v2'
RECOUNT = ROOT / 'archive/study-reviews/2026-11-24-calibrated-formation-check/result.json'
UNITS = ('NG-2','NG-4','NG-5','NG-7')
SINGLES = ('N','G')
WINDOWS = {'prior_12_16':(12,16),'future_17_20':(17,20),'future_17_23':(17,23)}


def read(path):
    return json.loads(path.read_text())


def raw_path(spec):
    return NATIVE/'plain'/spec['file']


def register():
    config = read(CONFIG)['recordings']
    manifest = NATIVE/'result.json'
    assert previous.sha(manifest) == '8841759d271168dc5c8718f59aba630d3eaa50c61fc6b3abec12b9b14f82c0ee'
    expected = read(manifest)['artifacts']
    for u in UNITS:
        p = raw_path(config[u])
        assert config[u]['role']=='development' and previous.sha(p)==expected[str(p)]
    files = [Path(__file__),Path(__file__).with_name('raw_division.py'),Path(previous.__file__),CONFIG,
             PROTOCOL,manifest,RECOUNT,previous.AUTHOR,previous.OUT/'summary.json',previous.OUT/'lineages.json',
             previous.LAUNCH/'registration.json',*(raw_path(config[u]) for u in UNITS)]
    LAUNCH.mkdir(parents=True,exist_ok=True)
    with (LAUNCH/'registration.json').open('x') as stream:
        json.dump({'study':'joint-marker-followup-v1','inputs':{str(p):previous.sha(p) for p in files},
                   'units':list(UNITS),'test':list(previous.TEST)},stream,indent=2)
        stream.write('\n')


def profile(pair):
    n,g = pair
    if not np.isfinite(pair).all():
        return '?'
    if n>=.6 and g<=.4:
        return 'N'
    if g>=.6 and n<=.4:
        return 'G'
    if min(n,g)>=.6:
        return 'both_high'
    if max(n,g)<=.4:
        return 'both_low'
    return 'intermediate'


def scaled(values, anchors, gain=(1.,1.)):
    return (120.5+(values-120.5)*gain-anchors[0])/(anchors[1]-anchors[0])


def pair_mean(values):
    good = np.isfinite(values).all(axis=1)
    return values[good].mean(axis=0) if good.sum()>=2 else np.full(2,np.nan)


def annotation(spec):
    tag = "Tree = load('" + Path(spec['file']).with_suffix('.mat').name + "');"
    text = previous.AUTHOR.read_text()
    assert text.count(tag)==1
    section = text.split(tag)[1].split('Tree = load(')[0]
    def field(name):
        match = re.search(r'Tree\.'+name+r'\s*=\s*\{([^}]*)\}',section)
        return re.findall(r"'([^']+)'",match[1]) if match else []
    ids, fates, epi = (field(k) for k in ('final_ICM_names','final_ICM_fates','final_EPI1_names'))
    labels = dict(zip(ids,fates,strict=True)) if fates else {k:'EPI-1' for k in epi}
    assert ids and len(ids)==len(set(ids)) and set(labels)<=set(ids)
    return ids,labels


def movie(spec):
    with np.load(raw_path(spec)) as data:
        names = data['Name'].tolist()
        xy = np.column_stack((data['Nanog_raw'],data['Gata6_raw']))
        edges = data['edge_index']
    frames,_,children = topology(names,edges)
    for a,b in spec['quality_intervals']:
        xy[(frames>=a)&(frames<=b)] = np.nan
    xy[~np.isfinite(xy).all(axis=1)] = np.nan
    return dict(names=names,index={k:i for i,k in enumerate(names)},xy=xy,frame=frames,
                children=children,edges=edges)


def label_test(specs,anchors):
    inventories,reference = {},{}
    for u in UNITS:
        m = movie(specs[u])
        ids, labels = annotation(specs[u])
        assert all(m['frame'][m['index'][k]]==m['frame'].max() for k in ids)
        known = {}
        for name,lab in labels.items():
            xy = m['xy'][m['index'][name]]
            assert np.isfinite(xy).all()
            known[name] = dict(label=lab,raw=xy.tolist(),scale=scaled(xy,anchors).tolist(),
                               call=profile(scaled(xy,anchors)))
        inventories[u] = dict(terminal_icm=len(ids),unlabelled=len(ids)-len(labels),
                              labels=dict(Counter(labels.values())),nodes=known)
        if u=='NG-2':
            reference=known
        n=sum(v['label'].startswith('EPI') for v in known.values())
        g=sum(v['label']=='PE' for v in known.values())
        inventories[u]['enough_references'] = min(n,g)>=3
        inventories[u]['eligible_accuracy'] = None
        if min(n,g)>=3:
            inventories[u]['eligible_accuracy'] = dict(N=sum(v['label'].startswith('EPI') and v['call']=='N' for v in known.values())/n,
                                                        G=sum(v['label']=='PE' and v['call']=='G' for v in known.values())/g)
    loo = defaultdict(Counter)
    for key,r in reference.items():
        keep = [x for k,x in reference.items() if k!=key]
        e,g = [np.median([x['raw'] for x in keep if x['label'].startswith(s)],axis=0) for s in ('EPI','PE')]
        ab = np.array([[g[0],e[1]],[e[0],g[1]]])
        cat = 'EPI' if r['label'].startswith('EPI') else r['label']
        loo[cat][profile(scaled(np.asarray(r['raw']),ab))]+=1
    return {'movies':inventories,'NG2_leave_one_out':dict(loo)}


def future_paths(m,start,entry,weight):
    """One trajectory per observed descendant, including tracks lost before the horizon."""
    end = min(entry+4*23,int(m['frame'].max()))
    live = [(start,weight,{})]
    done = []
    while live:
        i,w,hours = live.pop()
        fr = int(m['frame'][i])
        if fr>entry+4*16 and (fr-entry)%4==0:
            hours = dict(hours)
            hours[(fr-entry)//4] = i
        kids = m['children'][i]
        if fr>=end or not kids:
            done.append((i,w,hours))
        else:
            live.extend((k,w/len(kids),hours) for k in kids)
    return done


def window(calls,target,a,b):
    seen = [(h,calls.get(h,'?')) for h in range(a,b+1)]
    for hour,call in seen:
        if call not in (target,'?'):
            return 'interrupted',hour,call
    if any(c=='?' for _,c in seen):
        return 'censored',None,None
    return 'persistent',None,None


def verify_future(m,entry,starts,forward):
    """Backtrack directly through native edges and identify every contributing hourly node."""
    frames = [int(n.split('_')[0]) for n in m['names']]
    parents,degree = {},Counter()
    for i,j in m['edges']:
        if frames[j]<frames[i]:
            i,j=j,i
        parents[j]=i
        degree[i]+=1
    last = min(max(frames),entry+4*23)
    backward = {}
    for i,f in enumerate(frames):
        if not entry+64<=f<=last or (f<last and degree[i]):
            continue
        j,frac,h = i,1.,{}
        while frames[j]>entry+64 and j in parents:
            if (frames[j]-entry)%4==0:
                h[(frames[j]-entry)//4]=int(j)
            j=parents[j]
            frac/=degree[j]
        if j in starts:
            backward[(j,i)] = (starts[j]*frac,h)
    assert backward==forward


def score_branches(u,spec,records,old,anchors,entry):
    m = movie(spec)
    branches = []
    endpoints = {}
    forward = {}
    for r in records:
        if not r['icm']:
            continue
        nodes = [m['index'][n] for n in r['nodes']]
        start = nodes[-1]
        assert start not in endpoints and np.array_equal(m['frame'][nodes],entry+4*np.arange(17))
        native = m['xy'][nodes]
        ref = np.array([v if v is not None else [np.nan,np.nan] for v in r['raw']])
        np.testing.assert_allclose(native,ref,rtol=0,atol=0,equal_nan=True)
        w = r['weight']
        endpoints[start] = w
        paths = future_paths(m,start,entry,w)
        assert sum(wt for _,wt,_ in paths)==w
        for i,wt,hours in paths:
            forward[start,i]=wt,hours
        branches.append((r,native,paths))
    verify_future(m,entry,endpoints,forward)
    grid,nominal={},[]
    for n,g in product(previous.GAINS,repeat=2):
        gain=(n,g)
        key=f'L_{n:g}_{g:g}'
        counts=Counter()
        totals={k:Counter() for k in WINDOWS}
        for r,trace,paths in branches:
            p=scaled(trace,anchors,gain)
            before,after=profile(pair_mean(p[:3])),profile(pair_mean(p[-3:]))
            assert '?' not in (before,after)
            w=r['weight']
            if before in SINGLES:
                continue
            counts['eligible']+=w
            if before=='both_high':
                counts['starting_both_high']+=w
            if after not in SINGLES:
                continue
            counts['branches']+=1
            counts[after]+=w
            if before=='both_high':
                counts['from_both_high_'+after]+=w
            for i,weight,follow in paths:
                calls={h:profile(p[h]) for h in range(12,17)}
                calls.update({h:profile(scaled(m['xy'][node],anchors,gain)) for h,node in follow.items()})
                outcome={}
                for label,(a,b) in WINDOWS.items():
                    status,first,at_first=window(calls,after,a,b)
                    totals[label][status]+=weight
                    outcome[label]=dict(status=status,first_contrary_hour=first,first_contrary_profile=at_first)
                if gain==(1.,1.):
                    nominal.append(dict(founder=r['founder'],landmark_node=r['end'],last_descendant=m['names'][i],
                       entry_profile=before,landmark_profile=after,weight=weight,calls=calls,windows=outcome))
        for side in SINGLES:
            np.testing.assert_allclose(counts[side]/counts['eligible'],old[key]['two_channel_exit_'+side],rtol=0,atol=1e-14)
        for result in totals.values():
            assert sum(result.values())==counts['N']+counts['G']
        grid[key] = dict(landmark={k:counts[k] for k in ('eligible','starting_both_high','branches','N','G','from_both_high_N','from_both_high_G')},
                         windows={k:{status:t[status] for status in ('persistent','interrupted','censored')} for k,t in totals.items()})
    return dict(entry_frame=entry,last_available_hour=(int(m['frame'].max())-entry)//4,
                primary_founders=len(set(r['founder'] for r,_,_ in branches)),hour16_branches_verified=len(branches),
                future_paths_verified=len(forward),grid=grid,nominal_traces=nominal)


def run():
    pin=LAUNCH/'registration.json'
    for p,h in read(pin)['inputs'].items():
        if previous.sha(Path(p))!=h:
            raise ValueError('Changed registered file: '+p)
    parent=read(previous.LAUNCH/'registration.json')
    anchors=np.array(parent['movie_anchors'])
    cfg=read(CONFIG)['recordings']
    saved=read(previous.OUT/'lineages.json')['branches']
    prior=read(previous.OUT/'summary.json')['embryos']
    out=dict(registration_sha256=previous.sha(pin),calibration=label_test(cfg,anchors),followup={})
    for u in previous.TEST:
        out['followup'][u]=score_branches(u,cfg[u],saved[u],prior[u],anchors,parent['entry_frames'][u])
        reference=read(RECOUNT)['reported']['embryos'][u]['two_channel']
        landmark=out['followup'][u]['grid']['L_1_1']['landmark']
        assert landmark['eligible']==reference['unresolved']
        for side in SINGLES:
            assert np.isclose(landmark[side],reference['exit'+side]*reference['unresolved'],rtol=0,atol=1e-14)
    REVIEW.mkdir(parents=True,exist_ok=True)
    with (REVIEW/'result.json').open('x') as stream:
        json.dump(out,stream,allow_nan=False,indent=2)
        stream.write('\n')


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('action',choices=('register','run'))
    (register if ap.parse_args().action=='register' else run)()
