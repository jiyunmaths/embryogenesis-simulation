"""Compare same-nucleus marker and histone changes on the 16-hour formation tracks."""
import argparse
import json
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.stats import rankdata

from benchmarks.stage_response import joint_marker_followup as joint
from benchmarks.stage_response import own_level_formation_check as own

ROOT = joint.ROOT
TEST = own.TEST
PARENT = own.C.OUTROOT/'own-level-formation-check-v1/result.json'
PROTOCOL = ROOT/'docs/histone_marker_change_protocol.md'
LAUNCH = ROOT/'archive/study-launches/2026-11-24-histone-marker-change'
REVIEW = ROOT/'archive/study-reviews/2026-11-24-histone-marker-change'
LINEAGES = joint.previous.OUT/'lineages.json'
SEED = 20261124


def save(path, obj):
    path.parent.mkdir(exist_ok=True,parents=True)
    with path.open('x') as stream:
        json.dump(obj,stream,indent=2,allow_nan=False)
        stream.write('\n')


def register():
    cfg=joint.read(joint.CONFIG)['recordings']
    raw=[joint.raw_path(cfg[u]) for u in TEST]
    obs=[own.C.OBS/f'{u}-observations.npz' for u in TEST]
    old=joint.read(own.PROTOCOL)
    for p in raw+obs:
        assert own.C.sha(p)==old['input_sha256'][str(p)]
    assert own.C.sha(LINEAGES) == joint.read(joint.LAUNCH/'registration.json')['inputs'][str(LINEAGES)]
    files=[PROTOCOL,Path(__file__),Path(joint.__file__),Path(own.__file__),Path(own.C.__file__),
           Path(__file__).with_name('raw_division.py'),joint.CONFIG,own.PROTOCOL,PARENT,LINEAGES,*raw,*obs]
    save(LAUNCH/'registration.json',dict(inputs={str(p):own.C.sha(p) for p in files},seed=SEED))


def inputs(unit, records):
    model=own.C.load_movie(unit)
    with np.load(joint.raw_path(model['spec'])) as z:
        names=z['Name'].tolist()
        lookup={n:i for i,n in enumerate(names)}
        h=z['Histone_raw']
        xy=np.column_stack([z['Nanog_raw'],z['Gata6_raw']])
    with np.load(own.C.OBS/f'{unit}-observations.npz') as z:
        by_name=dict(zip(z['Name'],z['Histone'],strict=True))
    # Align by native identifier even when two exports use different row ordering.
    hn=np.array([h[lookup[n]] for n in model['names']])
    duplicated=np.column_stack([hn,hn])
    hist_jitter=float(own.C.jitter(dict(model,markers=duplicated))[0])
    hist_offset=float(np.quantile(h[np.isfinite(h)&np.isfinite(xy).all(1)],.05))
    series=[]
    for row in records:
        ix=[lookup[n] for n in row['nodes']]
        reference=[r if r is not None else [np.nan,np.nan] for r in row['raw']]
        nx=xy[ix].copy()
        nx[~np.isfinite(nx).all(1)]=np.nan
        np.testing.assert_allclose(nx,reference,equal_nan=True,atol=0,rtol=0)
        np.testing.assert_allclose(h[ix],[by_name[n] for n in row['nodes']],equal_nan=True,atol=0,rtol=0)
        series.append(np.column_stack([nx,h[ix]]))
    return np.array(series),hist_jitter,hist_offset


def windows(series,mask):
    counts=mask.sum(axis=1)
    total=np.where(mask[:,:,None],series,0.).sum(axis=1)
    means=total/np.maximum(counts,1)[:,None]
    return means,counts


def ratios(series, floor, jitter, hist_offset, hist_jitter, match):
    means,counts=[],[]
    for window in (series[:,:3],series[:,-3:]):
        mask=np.isfinite(window[:,:,:3 if match else 2]).all(2)
        mu,n=windows(window,mask)
        means.append(mu)
        counts.append(n)
    a,b=means
    na,nb=counts
    se_a=1/np.sqrt(np.maximum(na,1))
    se_b=1/np.sqrt(np.maximum(nb,1))
    marker_a,marker_b=a[:,:2]-floor,b[:,:2]-floor
    use=(na>=2)&(nb>=2)&(marker_a>=3*se_a[:,None]*jitter).all(1)
    marker_ratio=np.maximum(marker_b,se_b[:,None]*jitter)/np.maximum(marker_a,1e-12)
    hist_a,hist_b=a[:,2]-hist_offset,b[:,2]-hist_offset
    if match:
        use &= (hist_a>=3*se_a*hist_jitter)&(hist_b>=3*se_b*hist_jitter)&(hist_a>0)&(hist_b>0)
    hr=np.divide(hist_b,hist_a,out=np.full_like(hist_a,np.nan),where=hist_a>0)
    return use,marker_ratio,hr


def founder_means(records,use,w,values):
    grouped=defaultdict(list)
    for i in np.flatnonzero(use):
        grouped[records[i]['founder']].append(i)
    return {k:np.average(values[idx],axis=0,weights=w[idx]).tolist() for k,idx in sorted(grouped.items())}


def fraction(ratios,w,factor):
    return float(np.average((ratios>=factor).all(1),weights=w)) if len(w) else None


def adjusted_folds(markers,histone,reference=1.):
    return markers*(reference/histone[:,None])


def analyze(unit,records,parent):
    series,jh,hfloor=inputs(unit,records)
    weights=np.array([r['weight'] for r in records])
    icm=np.array([r['icm'] for r in records])
    cfg=joint.read(own.PROTOCOL)['registered_values']
    floor=np.asarray(cfg['floor'][unit])
    j=np.asarray(cfg['jitter'][unit])
    by_offset={}
    for name,offset in (('raw',0.),('q05',hfloor)):
        grid={}
        for shift,factor in own.settings():
            key=own.setting_key(shift,factor)
            base,bm,_=ratios(series,floor+shift,j,0.,jh,False)
            use,m,h=ratios(series,floor+shift,j,offset,jh,True)
            comp=use&~icm
            controls=founder_means(records,comp,weights,np.log(np.where(h>0,h,np.nan)))
            common=float(np.exp(np.median(list(controls.values())))) if controls else None
            item={}
            for pop,mask in [('icm',icm),('other',~icm)]:
                orig=mask&base
                sel=mask&use
                wt=weights[sel]
                original=fraction(bm[orig],weights[orig],factor)
                if pop=='icm':
                    ref=parent['grid'][key]['embryos'][unit]
                    np.testing.assert_allclose([weights[orig].sum(),original],[ref['eligible'],ref['corise']],rtol=0,atol=1e-12)
                elif (shift,factor)==own.NOMINAL:
                    ref=parent['b5'][unit]['other']
                    np.testing.assert_allclose([weights[orig].sum(),original],[ref['eligible'],ref['corise']],rtol=0,atol=1e-12)
                logfold=np.full((len(use),3),np.nan)
                logfold[sel]=np.log(np.column_stack([m[sel],h[sel]]))
                founders=founder_means(records,sel,weights,logfold)
                group=dict(original_weight=float(weights[orig].sum()),matched_weight=float(wt.sum()),matched_founders=len(founders),
                           original_corise=original,matched_corise=fraction(m[sel],wt,factor),
                           divided_by_histone=fraction(adjusted_folds(m[sel],h[sel]),wt,factor),
                           detrended_histone=fraction(adjusted_folds(m[sel],h[sel],common),wt,factor) if common else None,
                           control_histone_trend=common)
                if (shift,factor)==own.NOMINAL:
                    group['founder_logfolds_N_G_H']=founders
                    group['median_founder_histone_fold']=float(np.exp(np.median([v[2] for v in founders.values()]))) if founders else None
                item[pop]=group
            grid[key]=item
        by_offset[name]=grid
    return dict(histone_jitter=jh,histone_fifth_percentile=hfloor,branches=len(records),grid=by_offset)


def permutations(embryos):
    rng=np.random.default_rng(SEED)
    rhos={}
    shuffled=[]
    for u in TEST:
        a=np.array(list(embryos[u]['grid']['raw'][own.setting_key(*own.NOMINAL)]['icm']['founder_logfolds_N_G_H'].values()))
        if len(a)<3:
            return dict(available=False)
        x,y=rankdata(a[:,:2].mean(1)),rankdata(a[:,2])
        x-=x.mean()
        y-=y.mean()
        scale=np.linalg.norm(x)*np.linalg.norm(y)
        if scale==0:
            return dict(available=False)
        rhos[u]=float(x@y/scale)
        draws=rng.permuted(np.tile(y,(10000,1)),axis=1)
        shuffled.append(draws@x/scale)
    avg=float(np.mean(list(rhos.values())))
    null=np.mean(shuffled,axis=0)
    return dict(available=True,by_embryo=rhos,mean=avg,draws=len(null),one_sided=(1+int((null>=avg-1e-14).sum()))/(1+len(null)))


def run():
    pin=LAUNCH/'registration.json'
    for p,digest in joint.read(pin)['inputs'].items():
        if own.C.sha(p)!=digest:
            raise ValueError('Registered input changed: '+p)
    parent=joint.read(PARENT)
    assert parent['protocol_sha256']==own.C.sha(own.PROTOCOL)
    records=joint.read(LINEAGES)['branches']
    embryos={u:analyze(u,records[u],parent) for u in TEST}
    aggregate={}
    for offset in ('raw','q05'):
        aggregate[offset]={}
        for s,f in own.settings():
            k=own.setting_key(s,f)
            rows=[embryos[u]['grid'][offset][k]['icm'] for u in TEST]
            available=all(row['matched_weight']>=3 for row in rows)
            d={'available':available}
            for metric in ('matched_corise','divided_by_histone','detrended_histone'):
                d[metric]=float(np.mean([r[metric] for r in rows])) if available and all(r[metric] is not None for r in rows) else None
            aggregate[offset][k]=d
    all_rates=[v['divided_by_histone'] for settings in aggregate.values() for v in settings.values()]
    robust=all(v is not None and v>.25 for v in all_rates)
    return dict(registration_sha256=own.C.sha(pin),parent_qualified=parent['qualified'],embryos=embryos,aggregate=aggregate,
                all_settings_above_quarter=robust,founder_association=permutations(embryos))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('action',choices=['register','run'])
    if p.parse_args().action=='register':
        register()
    else:
        save(REVIEW/'result.json',run())
