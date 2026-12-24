"""Test whether a sister's initial proximity to NANOG-high nuclei predicts her GATA6 change."""
import json
from collections import Counter
from dataclasses import dataclass

import numpy as np

from benchmarks.stage_response.double_positive_formation import ROOT, sha
from benchmarks.stage_response.raw_division import topology
from benchmarks.stage_response.sister_distance_match import PARENT, PINS, PLAIN

REVIEW = ROOT/'archive/study-reviews/2026-11-23-sister-nanog-neighbor'
PROTOCOL = ROOT/'docs/sister_nanog_neighbor_protocol.md'
DRAWS = 4999
SEED = 2026112312


@dataclass
class Pair:
    embryo: str
    mother: str
    daughters: list
    frame: int
    icm: bool
    trace: np.ndarray
    iqr: np.ndarray
    focal_xyz: np.ndarray
    neighbor_ids: np.ndarray
    neighbor_xyz: np.ndarray
    neighbor_nanog: np.ndarray
    segments: list
    z_iqr: float
    tracked_others: int


def segments_for_movie(names, edges):
    frames, parents, children = topology(names, edges)
    segments = np.arange(len(names))
    for i in np.argsort(frames):
        p = parents[i]
        if p >= 0 and len(children[p]) == 1:
            segments[i] = segments[p]
    return frames, segments


def load_pairs():
    for file in ('families.json','summary.json'):
        if sha(PARENT/file) != PINS[file]:
            raise ValueError('Changed parent roster or reference values')
    manifest = PLAIN/'result.json'
    if sha(manifest) != '8841759d271168dc5c8718f59aba630d3eaa50c61fc6b3abec12b9b14f82c0ee':
        raise ValueError('Changed native input manifest')
    hashes = json.loads(manifest.read_text())['artifacts']
    parent = json.loads((PARENT/'summary.json').read_text())['movie_flow']
    cfg = json.loads((ROOT/'benchmarks/stage_response/raw_division_config.json').read_text())['recordings']
    pairs, excluded = [], []
    for unit, families in json.loads((PARENT/'families.json').read_text()).items():
        path = PLAIN/'plain'/cfg[unit]['file']
        if sha(path) != hashes[str(path)] or cfg[unit]['role']!='development':
            raise ValueError('Unexpected source')
        with np.load(path) as z:
            names = z['Name']
            marker = np.stack((z['Nanog_raw'],z['Gata6_raw']),axis=-1)
            xyz = np.stack([z['Centroid_'+c] for c in 'XYZ'],axis=-1)
            frames, segments = segments_for_movie(names,z['edge_index'])
        lookup = {n:i for i,n in enumerate(names)}
        entry = (frames==parent[unit]['entry_frame']) & np.isfinite(marker).all(axis=1)
        q1,q3 = np.quantile(marker[entry],[.25,.75],axis=0)
        iqr = q3-q1
        if np.any(iqr<=0) or not np.allclose(iqr,parent[unit]['entry_iqr_N_G']):
            raise ValueError('Unexpected starting marker scales')
        for f in families:
            nodes = np.array([[lookup[n] for n in row] for row in f['sampled_nodes']])
            first = f['first_sample']
            if (not np.all(frames[nodes]==first+4*np.arange(9))
                    or not np.array_equal(marker[nodes],f['raw_nanog_gata6'])
                    or any(a<=first<=b for a,b in cfg[unit]['quality_intervals'])):
                raise ValueError('Starting frame or native marker mismatch')
            focal = nodes[:,0]
            frame = frames==first
            usable = frame & np.isfinite(marker[:,0]) & np.isfinite(xyz).all(axis=1)
            z_iqr = float(np.diff(np.quantile(xyz[usable,2],[.25,.75]))[0])
            if not usable[focal].all() or z_iqr<=0:
                raise ValueError('Invalid focal positions or depth scale')
            usable[focal] = False
            n = int(frame.sum())-2
            if usable.sum()<8 or usable.sum()<.8*n:
                excluded.append(dict(embryo=unit,mother=f['mother'],usable=int(usable.sum()),tracked=n))
                continue
            track_keys = [(unit,str(names[s])) for s in segments[usable]]
            if len(set(track_keys))!=len(track_keys):
                raise ValueError('Segment appears twice at same time')
            pairs.append(Pair(unit,f['mother'],f['daughters'],first,f['final_icm_subtree'],marker[nodes],
                              iqr,xyz[focal],names[usable],xyz[usable],marker[usable,0],track_keys,z_iqr,n))
    return pairs,excluded


def distances(p, z_scale):
    return np.linalg.norm((p.focal_xyz[:,None,:]-p.neighbor_xyz[None,:,:])*[1.,1.,z_scale],axis=-1)


def observation(p, quantile=.75, k=1, z_scale=1., hours=(8,)):
    xyz_dist = distances(p,z_scale)
    if np.any(xyz_dist<=0):
        raise ValueError('Coincident tracked nuclei')
    threshold = float(np.quantile(p.neighbor_nanog,quantile,method='linear'))
    ids = np.flatnonzero(p.neighbor_nanog >= threshold)
    if len(ids)<k:
        raise ValueError('Too few high neighbors for this exposure')
    choice = ids[np.argsort(xyz_dist[:,ids],axis=1,kind='stable')[:,:k]]
    d = np.take_along_axis(xyz_dist,choice,axis=1).mean(axis=1)
    contrast = 0. if np.isclose(d[0],d[1],rtol=1e-12,atol=0) else float(np.log2(d[1]/d[0]))
    start = p.trace[:,0]
    later = p.trace[:,list(hours),1].mean(axis=1)
    change = later-start[:,1]
    g_iqr = p.iqr[1]
    near_any = xyz_dist.min(axis=1)
    return dict(embryo=p.embryo,mother=p.mother,icm=p.icm,frame=p.frame,daughters=p.daughters,
                candidate_count=len(p.neighbor_ids),tracked_others=p.tracked_others,threshold=threshold,
                high_count=len(ids),selected_sources=p.neighbor_ids[choice].tolist(),distance=d.tolist(),
                distance_log2_ratio=contrast,initial_raw_N_G=start.tolist(),later_G=later.tolist(),
                change_raw_G=change.tolist(),iqr_N_G=p.iqr.tolist(),
                delta_start=((start[0]-start[1])/p.iqr).tolist(),delta_change=float((change[0]-change[1])/g_iqr),
                delta_later=float((later[0]-later[1])/g_iqr),depth_difference=float((p.focal_xyz[0,2]-p.focal_xyz[1,2])/p.z_iqr),
                density_contrast=float(np.log2(near_any[1]/near_any[0])))


def weights(units):
    count=Counter(units)
    return np.array([1./(len(count)*count[u]) for u in units])


def linear_fit(design, y, w):
    root=np.sqrt(w)
    coef,_,rank,_=np.linalg.lstsq(design*root[:,None],y*root,rcond=None)
    if rank!=design.shape[1]:
        raise ValueError('Singular paired regression design')
    return coef


def summarize(records, extra=False):
    use=[r for r in records if r['distance_log2_ratio']!=0]
    if not use:
        raise ValueError('No pairs with unequal source distances')
    units=[r['embryo'] for r in use]
    w=weights(units)
    exposure=np.array([r['distance_log2_ratio'] for r in use])
    sign=np.sign(exposure)
    baseline=np.array([r['delta_start'] for r in use])
    if extra:
        baseline=np.column_stack((baseline,[(r['depth_difference'],r['density_contrast']) for r in use]))
    y=np.array([r['delta_change'] for r in use])
    X=np.column_stack((sign,baseline))
    coefficients=linear_fit(X,y,w)
    later=linear_fit(X,np.array([r['delta_later'] for r in use]),w)
    expected=coefficients.copy()
    expected[2]+=1.
    if not np.allclose(later,expected,rtol=0,atol=1e-10):
        raise ValueError('Change and endpoint regressions disagree')
    gradient=linear_fit(np.column_stack((exposure,baseline)),y,w)[0]
    raw=np.array([r['change_raw_G'] for r in use])
    near=np.where(sign>0,raw[:,0],raw[:,1])
    win=sign*y>0
    return dict(n=len(use),distance_ties=len(records)-len(use),wins=int(win.sum()),losses=int((sign*y<0).sum()),
                outcome_ties=int((y==0).sum()),near_absolute_rise=int((near>0).sum()),
                near_rise_and_win=int((win & (near>0)).sum()),weighted_win_fraction=float(w@win),
                crude_near_minus_far=float(w@(sign*y)),adjusted_near_minus_far=float(coefficients[0]),
                baseline_and_optional_coefficients=coefficients[1:].tolist(),gradient_per_halving=float(gradient),
                median_far_over_near=float(np.median(2**abs(exposure))),
                same_nearest_source=sum(r['selected_sources'][0][0]==r['selected_sources'][1][0] for r in use))


def null_test(pairs,records):
    # One random rank per unbranched cell and draw, reused in every scene containing it.
    keys={key:j for j,key in enumerate(sorted({s for p in pairs for s in p.segments}))}
    rng=np.random.Generator(np.random.PCG64(SEED))
    priority=rng.random((DRAWS,len(keys)))
    sign=np.empty((DRAWS,len(pairs)),dtype=float)
    for j,(p,r) in enumerate(zip(pairs,records,strict=True)):
        q=priority[:,[keys[s] for s in p.segments]]
        k=r['high_count']
        subset=np.argpartition(q,k-1,axis=1)[:,:k]
        da,db=distances(p,1.)
        a,b=da[subset].min(axis=1),db[subset].min(axis=1)
        sign[:,j]=np.where(np.isclose(a,b,rtol=1e-12,atol=0),0.,np.sign(b-a))
    units=np.asarray([r['embryo'] for r in records])
    baseline=np.asarray([r['delta_start'] for r in records])
    y=np.asarray([r['delta_change'] for r in records])
    values=[]
    for s in sign:
        keep=s!=0
        values.append(linear_fit(np.column_stack((s[keep],baseline[keep])),y[keep],weights(units[keep]))[0])
    obs=summarize(records)['adjusted_near_minus_far']
    null=np.asarray(values)
    return dict(draws=DRAWS,seed=SEED,tracks=len(keys),mean=float(null.mean()),
                central_95=np.quantile(null,[.025,.975]).tolist(),upper_tail=float((1+sum(null>=obs))/(1+DRAWS)),
                draws_with_distance_ties=int(np.any(sign==0,axis=1).sum()),observed=obs),null


def main():
    pairs,excluded=load_pairs()
    studies={}
    observations=None
    for name,kw in [('primary',{}),('high_two_thirds',dict(quantile=2/3)),('high_top_tenth',dict(quantile=.9)),
                    ('nearest_three',dict(k=3)),('hours_6_to_8',dict(hours=(6,7,8))),('hour_4',dict(hours=(4,))),
                    ('half_z',dict(z_scale=.5)),('double_z',dict(z_scale=2.))]:
        rows=[observation(p,**kw) for p in pairs]
        studies[name]=summarize(rows)
        if name=='primary':
            observations=rows
    studies['additional_depth_density']=summarize(observations,extra=True)
    studies['eventual_icm']=summarize([r for r in observations if r['icm']])
    units=sorted({r['embryo'] for r in observations})
    by_unit={u:summarize([r for r in observations if r['embryo']==u]) for u in units}
    omit={u:summarize([r for r in observations if r['embryo']!=u]) for u in units}
    null,distribution=null_test(pairs,observations)
    REVIEW.mkdir(parents=True,exist_ok=True)
    for file,data in [('summary',dict(protocol_sha256=sha(PROTOCOL),excluded=excluded,analyses=studies,by_movie=by_unit,
                                      omit_movie=omit,spatial_null=null)),
                      ('paired_observations',observations)]:
        (REVIEW/f'{file}.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
    np.save(REVIEW/'shuffled_effects.npy',distribution,allow_pickle=False)


if __name__=='__main__':
    main()
