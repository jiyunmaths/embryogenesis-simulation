"""Evaluate fixed, initially seeded pair tracking on distinct real frames. No rank relabeling."""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import csv,sys,json,os
from functools import lru_cache
import numpy as np
from prepare import SP,SITE,put,sha
from stage import IDS
from observe import window,local_seeds,segment,track,brackets,lead
from phantoms import positions,lens,amplitudes,GEOMS,GAPS,AXES,volume
HERE=Path(__file__).resolve().parent
@lru_cache(maxsize=8)
def movie(s,mode,emb):return [np.load(Path(s)/f'{mode}__{emb}__{k}.npy',mmap_mode='r') for k in range(6)]
def geom(site,r,d,g,ax,shape,blur):
    seeds=np.rint(positions(site,r,d,g,ax,0)/2)*2
    w=window(shape,seeds);org=np.array([i.start for i in w])*SP;sz=[i.stop-i.start for i in w];seeds=local_seeds(seeds,w)
    clean={}
    for k in range(6):
        c=positions(site,r,d,g,ax,k)-org
        forsgn=abs(amplitudes(site,k,'cross',1))
        for sign in (1,-1):
            s=(1+np.array([1,-1])*sign*forsgn)**(1/3)
            clean[k,sign]=([lens(sz,ci,r*si,d*si,blur) for ci,si in zip(c,s)],c)
    return w,seeds,clean
def inject(im,tw,contrast,which=(0,1)):
    # Apply the local intensity deficit linearly before the detection smoothing.
    absorb=np.zeros(im.shape,'f4')
    for i in which:
        b,p,_=tw[i];absorb[b]+=p
    return im-contrast*np.maximum(im,0)*np.minimum(absorb,1)
def measure(series,seeds,truth,r,site,arm,sign):
    tr,vol,cen,why=track(series,seeds); ev=brackets(vol);hits=0;min_iou=1.;worst=0.;volerr=[]
    for k,ids in enumerate(tr):
        tw,c,vt=truth[k];good=True
        for i,j in enumerate(ids):
            b,_,mask=tw[i]; inter=np.count_nonzero((series[k][0][b]==j)&mask);den=series[k][1][j][0]+np.count_nonzero(mask)-inter
            iou=inter/max(1,den);min_iou=min(min_iou,iou)
            err=np.linalg.norm(cen[k][i]-c[i]);worst=max(worst,err)
            good&=(iou>=.20 and err<=max(2,.4*r) and err<np.linalg.norm(cen[k][i]-c[1-i]))
            volerr.append(abs(vol[k][i]/vt[i]-1))
        hits+=int(good)
    complete=hits==6;first_correct=bool(vol and lead(vol[0])==sign)
    tgt=(1+site%3,2+site%3,-sign);yes=(ev==[tgt]) if arm=='cross' else (len(ev)==0)
    return dict(frames=len(tr),correct_frames=hits,complete=int(complete),reason=why,first_correct=int(first_correct),reported=len(ev),bracket='|'.join(f'{a}-{b}:{c}' for a,b,c in ev),truth_bracket=f'{tgt[0]}-{tgt[1]}' if arm=='cross' else '',joint=int(complete and first_correct and yes),max_centroid_error=round(worst,5) if tr else '',min_iou=round(min_iou,5) if tr else '',median_volume_rel_error=round(float(np.median(volerr)),5) if tr else '')
def group(task):
    S,mode,r,d,g,ax,site,optic=task;blur,contrast=(.95,.75) if optic=='primary' else (1.30,.60);rows=[];null=[]
    m=movie(S,mode,next(iter(IDS)));w,seeds,cache=geom(site,r,d,g,ax,m[0].shape,blur);V=volume(r,d)
    for emb in IDS:
        native=[im[w] for im in movie(S,mode,emb)];an={}
        for k in range(6):
            for sign in (1,-1):
                tw,c=cache[k,sign];an[k,sign]=segment(inject(native[k],tw,contrast))
        for arm in ['cross','no_cross']:
            for sign in [-1,1]:
                vals=[amplitudes(site,k,arm,sign) for k in range(6)];ss=[(k,int(np.sign(a))) for k,a in enumerate(vals)]
                truth=[(*cache[key],V*(1+np.array([a,-a]))) for key,a in zip(ss,vals)]
                row=dict(mode=mode,embryo=emb,site=site,r=r,d=d,g=g,axis=ax,optic=optic,arm=arm,sign=sign)
                rows.append(dict(**row,**measure([an[key] for key in ss],seeds,truth,r,site,arm,sign)))
        if optic=='primary' and r==4 and d==4:
            for typ in ['blank','single']:
                frames=[segment(im if typ=='blank' else inject(im,cache[k,1][0],contrast,(0,))) for k,im in enumerate(native)]
                tr,v,c,why=track(frames,seeds)
                null.append(dict(mode=mode,embryo=emb,site=site,g=g,axis=ax,kind=typ,frames=len(tr),reason=why,reported=len(brackets(v))))
    return rows,null
def writing(path,rows):
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
def run(S,mode,optic,nworkers):
    assert (S/f'{mode}_inputs.json').exists()
    chk=json.loads((HERE/'registration.json').read_text());assert all(sha(HERE/name)==h for name,h in chk['code_and_protocol'].items())
    bins=[(r,d,g,a) for r,d in GEOMS for g in GAPS for a in AXES]
    if optic!='primary':
        from summarize import counts
        vv=counts(S/f'{mode}_primary.csv');bins=[key for key,rec in vv.items() if rec['passes']]
        if not bins:put(S/f'{mode}_stress_skipped.json',{'reason':'no primary passing bins'});return
    tasks=[(str(S),mode,*b,i,optic) for b in bins for i in range(6)]
    allrows=[];null=[];base=S/f'{mode}_{optic}.csv'
    if base.exists():raise FileExistsError(base)
    with ProcessPoolExecutor(max_workers=nworkers) as pool:
        for k,(rows,nul) in enumerate(pool.map(group,tasks,chunksize=2)):
            allrows.extend(rows);null.extend(nul)
            if (k+1)%36==0:print(f'{mode} {optic} {k+1}/{len(tasks)}',flush=True)
    writing(base,allrows)
    if null:writing(S/f'{mode}_negative.csv',null)
if __name__=='__main__':run(Path(sys.argv[1]),sys.argv[2],sys.argv[3],int(sys.argv[4]))
