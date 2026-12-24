"""Registered 16-hour comparison of founder-weighted marker movement in movies and circuit."""
import argparse
import json
from itertools import product
from pathlib import Path

import numpy as np

from benchmarks.stage_response.double_positive_formation import ROOT, MOVIES, DATA, movie_inputs, sha
from benchmarks.stage_response.icm_daughter_formation import Movie, terminal_calibration, AUTHOR

LAUNCH = ROOT/'archive/study-launches/2026-11-24-calibrated-formation'
OUT = ROOT/'archive/study-reviews/2026-11-24-calibrated-formation'
PROTOCOL = ROOT/'docs/formation_and_erk_registration.md'
DRAFT = ROOT/'docs/calibrated_formation_protocol_DRAFT.md'
CIRCUIT = DATA/'hourly.npz'
TEST = ('NG-5','NG-7')
AGES = (10,50)
CLOCKS = (2.3,.5,6.)
GAINS = (.8,1.,1.25)
METRICS = ('entry_sum','entry_contrast','unresolved','exit_N','exit_G','exit','movement','end_spread',
           'two_channel_exit_N','two_channel_exit_G','centered_movement')
ANCHORS = np.array([[.1042,.0037],[1.8436,1.9252]])
JITTER = np.array([[6.47,3.26],[4.72,3.14]])/[49.4,23.6]


def write(path,obj):
    path.write_text(json.dumps(obj,indent=2,allow_nan=False)+'\n')


def movies():
    return {u:Movie(*args) for u,args in movie_inputs() if u in ('NG-2',*TEST)}


def anchors(m):
    cal=terminal_calibration(m)
    arr=np.array([[cal['diagnostics'][c][s+'_median'] for c in ('NANOG','GATA6')]
                  for s in ('negative','positive')])
    labels=cal['reference_cells']
    d=np.array([(r['raw']-arr[0])/(arr[1]-arr[0]) for r in labels]) @ [1.,-1.]
    correct=[sum(k>=.5 and r['label'].startswith('EPI') for k,r in zip(d,labels)),
             sum(k<=-.5 and r['label']=='PE' for k,r in zip(d,labels))]
    np.testing.assert_allclose(arr,[[137.5,130.1],[186.9,153.7]],rtol=0,atol=.051)
    assert correct==[11,6]
    return arr


def channel(p):
    n,g=p[...,0],p[...,1]
    return np.where((n>=.6)&(g<=.4),1,np.where((g>=.6)&(n<=.4),-1,0))


def simulate(pos,age,clock,level=0,seed=5,mode='absolute',draws=4000):
    """Generate the design's exact per-draw random stream; calculate metrics in batches."""
    arms=pos[level,AGES.index(age),CLOCKS.index(clock)]
    rng=np.random.default_rng([seed,age,CLOCKS.index(clock)])
    chunks=[]
    empty=0
    for start in range(0,draws,200):
        count=min(200,draws-start)
        selections=[np.empty((count,17,m,2)) for m in (11,9)]
        for i in range(count):
            for j,prep in enumerate(rng.choice(24,2,replace=False)):
                base=arms[:,prep] if mode!='stationary' else arms[:1,prep]
                p=base+rng.normal(size=(17,16,2))*JITTER[j]
                if mode=='A':
                    low,high=np.quantile(p[-1],[.1,.9],axis=0)
                    p=(p-low)/(high-low)
                selections[j][i]=p[:,rng.choice(16,selections[j].shape[2],replace=False)]
        result=[]
        for x in selections:
            a=x[:,:3].mean(1)
            b=x[:,14:].mean(1)
            d=a[...,0]-a[...,1]
            end=b[...,0]-b[...,1]
            change=end-d
            u=abs(d)<.5
            n=u.sum(1)
            empty+=int((n==0).sum())
            den=np.maximum(n,1)
            N=(u&(end>=.5)).sum(1)/den
            G=(u&(end<=-.5)).sum(1)/den
            uc=channel(a)==0
            nc=np.maximum(1,uc.sum(1))
            result.append(np.stack([a.sum(2).mean(1),d.mean(1),n,N,G,N+G,abs(change).mean(1),
                                    end.std(1),((channel(b)==1)&uc).sum(1)/nc,((channel(b)==-1)&uc).sum(1)/nc,
                                    abs(change-change.mean(1)[:,None]).mean(1)],axis=1))
        chunks.append((result[0]+result[1])/2)
    return np.concatenate(chunks),empty


def describe(draws):
    return {k:np.quantile(v,[.025,.5,.975]).tolist() for k,v in zip(METRICS,draws.T,strict=True)}


def limits(ref):
    return {k:(min(a[k][0] for a in ref) if k=='entry_sum' else max(a[k][2] for a in ref))
            for k in ('entry_sum','movement','exit','exit_G')}


def register():
    pin=LAUNCH/'registration.json'
    if pin.exists():
        raise FileExistsError(pin)
    m=movies()
    L=anchors(m['NG-2'])
    with np.load(CIRCUIT) as z:
        assert list(z['ages'])==list(AGES) and list(z['half_lives'])==list(CLOCKS)
        assert list(z['dt'])==[.00125,.0025] and np.max(z['errors'])<=1e-8
        pos=(z['markers']-ANCHORS[0])/(ANCHORS[1]-ANCHORS[0])
        replay_error=z['errors'].tolist()
    references={}
    for age in AGES:
        for clock,level,seed,mode in [*((h,0,5,'absolute') for h in CLOCKS),(2.3,1,5,'absolute'),
                                      (2.3,0,15,'absolute'),(2.3,0,5,'A'),(2.3,0,5,'stationary')]:
            values,empty=simulate(pos,age,clock,level,seed,mode)
            key=f'{age}_{clock}_{level}_{seed}_{mode}'
            references[key]=dict(intervals=describe(values),empty_unresolved_groups=empty)
    def pair(level,seed,mode='absolute'):
        return [references[f'{a}_2.3_{level}_{seed}_{mode}']['intervals'] for a in AGES]
    lim=limits(pair(0,5))
    second,coarse=limits(pair(0,15)),limits(pair(1,5))
    checks=dict(max_second_seed_limit_diff=max(abs(v-second[k]) for k,v in lim.items()),
                max_coarse_limit_diff=max(abs(v-coarse[k]) for k,v in lim.items()),
                max_coarse_interval_endpoint_diff=max(abs(a[k][j]-b[k][j]) for a,b in zip(pair(0,5),pair(1,5))
                                                     for k in lim for j in (0,2)),
                replay_error=replay_error)
    raw=MOVIES/'raw-division-v1'
    files=[DRAFT,PROTOCOL,Path(__file__),Path(__file__).with_name('double_positive_formation.py'),
           Path(__file__).with_name('icm_daughter_formation.py'),Path(__file__).with_name('raw_division_config.json'),
           LAUNCH/'design/final_design.py',CIRCUIT,AUTHOR,raw/'result.json',
           *(raw/f'{u}-observations.npz' for u in m)]
    write(pin,dict(inputs={str(p):sha(p) for p in files},movie_anchors=L.tolist(),circuit_anchors=ANCHORS.tolist(),
                   entry_frames={u:v.entry for u,v in m.items()},test_embryos=TEST,calibration='NG-2',
                   limits=lim,second_seed_limits=second,coarse_limits=coarse,circuit_references=references,
                   checks=checks))
    print('registered',lim,checks,flush=True)


def paths(m):
    """Walk each founder forward. Each division partitions its weight among children."""
    rows=[]
    for founder in np.flatnonzero(m.baseline):
        live=[(founder,1.,[])]
        for offset in range(65):
            new=[]
            for node,w,history in live:
                assert m.frames[node]==m.entry+offset
                if offset%4==0:
                    history=history+[node]
                if offset==64:
                    rows.append(dict(founder=str(m.names[founder]),end=str(m.names[node]),
                                     icm=bool(m.final_icm[founder]),weight=w,indices=history))
                else:
                    kids=m.children[node]
                    new.extend((child,w/len(kids),history) for child in kids)
            live=new
    return rows


def weighted_median(v,w):
    ok=np.isfinite(v)
    if not ok.any():
        return None
    values,wt=v[ok],w[ok]
    ix=np.argsort(values)
    cs=np.cumsum(wt[ix])
    j=np.searchsorted(cs,cs[-1]/2)
    if cs[j]==cs[-1]/2 and j+1<len(ix):
        return float((values[ix[j]]+values[ix[j+1]])/2)
    return float(values[ix[j]])


def summarize(positions,weights):
    ok=np.isfinite(positions).all(-1)
    use=(ok[:,:3].sum(1)>=2)&(ok[:,14:].sum(1)>=2)
    p,weights=positions[use],weights[use]
    a=np.nanmean(p[:,:3],axis=1)
    b=np.nanmean(p[:,14:],axis=1)
    d=a[:,0]-a[:,1]
    end=b[:,0]-b[:,1]
    change=end-d
    u=abs(d)<.5
    n=weights@u
    def avg(x):
        return float(np.average(x,weights=weights))
    en=float(weights@(u&(end>=.5)))
    eg=float(weights@(u&(end<=-.5)))
    uc=channel(a)==0
    nc=weights@uc
    return dict(coverage=float(weights.sum()),entry_sum=avg(a.sum(1)),entry_contrast=avg(d),
                unresolved=float(n),exit_N_weight=en,exit_G_weight=eg,exit_N=en/n if n else None,
                exit_G=eg/n if n else None,exit=(en+eg)/n if n else None,movement=avg(abs(change)),
                centered_movement=avg(abs(change-avg(change))),end_spread=avg((end-avg(end))**2)**.5,
                two_channel_exit_N=float(weights@(uc&(channel(b)==1))/nc) if nc else None,
                two_channel_exit_G=float(weights@(uc&(channel(b)==-1))/nc) if nc else None,
                hourly_median=[weighted_median(v,weights) for v in (p[:,:,0]-p[:,:,1]).T])


def score():
    pin=LAUNCH/'registration.json'
    reg=json.loads(pin.read_text())
    for p,digest in reg['inputs'].items():
        if sha(Path(p))!=digest:
            raise ValueError(f'Registered input changed: {p}')
    L=np.array(reg['movie_anchors'])
    scores,records,founders={},{},{}
    for u,m in movies().items():
        r=paths(m)
        ix=np.array([b['indices'] for b in r])
        raw=m.markers[ix].copy()
        raw[m.flags[ix]|~np.isfinite(raw).all(2)]=np.nan
        weights=np.array([b['weight'] for b in r])
        icm=np.array([b['icm'] for b in r])
        founder_ids=m.names[m.baseline]
        founders[u]={str(fid):bool(m.final_icm[np.flatnonzero(m.names==fid)[0]]) for fid in founder_ids}
        records[u]=[dict(founder=b['founder'],end=b['end'],weight=b['weight'],icm=b['icm'],
                         nodes=m.names[b['indices']].tolist(),
                         raw=[a.tolist() if np.isfinite(a).all() else None for a in traj])
                    for b,traj in zip(r,raw,strict=True)]
        obs=(m.frames==m.final_frame)&np.isfinite(m.markers).all(1)&~m.flags
        ti=m.markers[obs&m.final_icm]
        A=np.quantile(ti,[.1,.9],axis=0)
        B=np.stack((np.median(m.markers[obs&~m.final_icm],axis=0),A[1]))
        all_rows=np.ones(len(r),bool)
        results={}
        for key,bounds,mask,g in [('L_all',L,all_rows,(1,1)),('A',A,icm,(1,1)),('B',B,icm,(1,1)),
                                  *((f'L_{n:g}_{v:g}',L,icm,(n,v)) for n,v in product(GAINS,repeat=2))]:
            pos=(120.5+(raw[mask]-120.5)*g-bounds[0])/(bounds[1]-bounds[0])
            results[key]=summarize(pos,weights[mask])
        results['anchors_A_B']=[A.tolist(),B.tolist()]
        scores[u]=results
    grid={}
    for n,g in product(GAINS,repeat=2):
        key=f'L_{n:g}_{g:g}'
        m=[scores[u][key] for u in TEST]
        values={k:(float(np.mean([a[k] for a in m])) if all(a[k] is not None for a in m) else None)
                for k in reg['limits']}
        called={k:(None if v is None else (v<reg['limits'][k] if k=='entry_sum' else v>reg['limits'][k]))
                for k,v in values.items()}
        grid[key]=dict(statistics=values,calls=called,both_directions_in_each=all(a['exit_N_weight']>0 and a['exit_G_weight']>0 for a in m))
    results={k:dict(nominal=grid['L_1_1']['calls'][k],
                    passed_settings=sum(r['calls'][k] is True for r in grid.values()),
                    evaluable_settings=sum(r['calls'][k] is not None for r in grid.values()),
                    robust=all(r['calls'][k] is True for r in grid.values())) for k in reg['limits']}
    OUT.mkdir(exist_ok=True,parents=True)
    write(OUT/'summary.json',dict(limits=reg['limits'],decisions=results,F5=grid['L_1_1']['both_directions_in_each'],
                                  grid=grid,embryos=scores,registration_sha256=sha(pin)))
    write(OUT/'lineages.json',dict(founders=founders,branches=records))
    print(results,flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action',choices=['register','score'])
    args=parser.parse_args()
    (register if args.action=='register' else score)()
