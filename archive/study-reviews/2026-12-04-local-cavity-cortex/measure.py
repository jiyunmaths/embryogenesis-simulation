"""Local 3D cavity-to-cortex measurements on the three allowlisted e1 stacks."""
import csv
import hashlib
import importlib.util
import json
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi

H=Path(__file__).resolve().parent
P=H.parent/"2026-12-04-enclosed-cavity-growth"
E=H.parent/"2026-12-04-moving-cavity-edge"
LOCK="4d5cf770d4efd5052acc1a33a9bebe7132b626373e6c82a3cc7fadf62efee60e"
FRAMES=("20200910_032448_30_blebend","20200910_035448_30","20200910_042448_29")


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def store(name,data):
    (H/name).write_text(json.dumps(data,indent=2,allow_nan=False)+"\n")


def shell(sig,threshold):
    labs,n=ndi.label(sig>threshold,structure=np.ones((3,3,3),bool))
    cnt=np.bincount(labs.ravel());cnt[0]=0
    if not n: raise ValueError("No signal")
    main=labs==cnt.argmax()
    filled=ndi.binary_fill_holes(main)
    clear=not any(filled.take(j,axis=i).any() for i in range(3) for j in (0,-1))
    return filled.astype("f"),clear


def cap(mask,sp,ctr,axis,q):
    pts=np.argwhere(mask)*sp-ctr
    depth=pts@axis
    b=float(np.quantile(depth,q))
    sel=depth>=b
    offsets=pts[sel]-depth[sel,None]*axis
    return b,offsets


def crossings(masks,sp,ctr,axis,offsets,R,step):
    # Ray coordinate is physical distance from the plane through the tissue center.
    s=np.arange(0,2*R+step,step)
    coord=(ctr+offsets[:,None,:]+s[None,:,None]*axis)/sp
    coords=coord.transpose(2,0,1)
    out=[]
    for mask in masks:
        v=ndi.map_coordinates(mask,coords,order=1,mode="constant",cval=0.,prefilter=False)
        inside=v>=.5
        assert not np.any(inside[:,-1]), "ray interval does not contain the whole surface"
        ok=inside.any(axis=1)
        i=s.size-1-inside[:,::-1].argmax(axis=1)
        a=np.flatnonzero(ok)
        x=np.full(len(i),np.nan)
        lo=v[a,i[a]].astype(float);hi=v[a,i[a]+1].astype(float)
        x[a]=s[i[a]]+step*(lo-.5)/(lo-hi)
        out.append(x)
    return out


def native(mask,env,sp,c,d,R,q,step=.1):
    b,offs=cap(mask,sp,c,d,q)
    fluid,cortex=crossings((mask,env),sp,c,d,offs,R,step)
    good=np.isfinite(fluid)&np.isfinite(cortex)
    okc=bool(np.isfinite(cortex).all())
    outer=float(np.median(cortex)) if okc else None
    gaps=cortex[good]-fluid[good]
    return (dict(cap_rays=len(offs),paired_rays=int(good.sum()),all_cortex=okc,
                 paired_coverage=float(good.mean()),B_um=b,C_um=outer,
                 gap_um=None if outer is None else outer-b,
                 B_R=b/R,C_R=None if outer is None else outer/R,
                 gap_R=None if outer is None else (outer-b)/R,
                 surface_gap_um=float(np.median(gaps)) if good.any() else None,
                 surface_gap_R=float(np.median(gaps))/R if good.any() else None,
                 min_surface_gap_um=float(min(gaps)) if good.any() else None),offs)


def contrast(start,end):
    if not(start["ok"] and end["ok"]): return {"ok":False}
    out={"ok":True}
    for unit in ("um","R"):
        b=start["B_"+unit]-end["B_"+unit];c=start["C_"+unit]-end["C_"+unit]
        g=end["gap_"+unit]-start["gap_"+unit]
        assert abs(b-c-g)<1e-12
        out.update({"cavity_inward_"+unit:b,"cortex_inward_"+unit:c,"widening_"+unit:g,
                    "surface_widening_"+unit:end["surface_gap_"+unit]-start["surface_gap_"+unit]})
    return out


def load():
    assert sha(H/"protocol.md")==LOCK
    assert sha(P/"results.json")=="47455cba18a0323ec7fb5a1dba7e985952a0bcbbe49dd521eecd1b430f0071a1"
    assert sha(E/"results.json")=="78252d0128f7ec2c9cdc7a934f0d15c863c74643b44e87e43a7906071d2781b3"
    assert sha(P/"run.py")=="3385296ed5c62f91b51ca02f4275b30cafe7d67c82dc24e034eef8a70313cf71"
    ref=json.loads((P/"results.json").read_text())
    spec=importlib.util.spec_from_file_location("source_e1",P/"run.py")
    m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
    assert m.FRAMES==FRAMES and str(m.SOURCE).endswith("/blastocyst-september-screen-v1")
    assert sha(Path(m.tracker.__file__))==ref["tracker_sha256"] and sha(m.ROOT/"benchmarks/blastocyst_september_screen.py")==ref["preprocessing_sha256"]
    assert sha(m.SOURCE/"september_measurements.csv")==ref["manifest_sha256"]
    frames,labels,signals=m.images()
    assert frames==ref["frames"] and all(r["covered"] for r in frames)
    for key,arr in labels.items():
        for n,reg in [("tissue",True),("camera",False)]:
            tr=m.tracker.track(arr,frames,np.array(frames[0]["spacing_zyx_um"]),(0,2),reg)
            want=ref["tracking"][key]["registrations"][n]["path"]
            assert json.loads(json.dumps(tr["from_onset"]))==want==[[0,1],[1,1],[2,1]]
    return frames,labels,signals


def figure(frames,panels):
    import matplotlib.pyplot as plt
    fig,axs=plt.subplots(1,3,figsize=(9,3.3),layout="constrained",sharex=True,sharey=True)
    for i,(sig,fluid,env,sp,c,d,off,rec) in enumerate(panels):
        vert=np.array([1.,0.,0.]);vert-=vert.dot(d)*d;vert/=np.linalg.norm(vert)
        x=np.linspace(5,58,330);y=np.linspace(-19,19,250)
        xx,yy=np.meshgrid(x,y)
        off=off.mean(axis=0)
        coord=((c+off+xx[...,None]*d+yy[...,None]*vert)/sp).transpose(2,0,1)
        def sample(arr): return ndi.map_coordinates(arr,coord,order=1,mode="constant",prefilter=False)
        ax=axs[i];v=sample(sig)
        ax.imshow(v,cmap="gray",vmin=0,vmax=np.percentile(v,97),origin="lower",extent=(x[0],x[-1],y[0],y[-1]),aspect="equal")
        ax.contour(xx,yy,sample(fluid),[.5],colors=["#26e5c8"],linewidths=1.)
        ax.contour(xx,yy,sample(env),[.5],colors=["#ffae52"],linewidths=1.)
        ax.set_title(f'{frames[i]["t_h"]:g} h')
        ax.set_xlabel("Outward position (µm)")
    axs[0].set_ylabel("Transverse position (µm)")
    fig.suptitle("Cavity (teal) and local outer cortex (orange) in radial sections")
    fig.savefig(H/"local_cortex.png",dpi=155)
    plt.close(fig)


def main():
    frames,labels,signals=load()
    old=json.loads((E/"results.json").read_text())
    combos=[(f,k,a,.99) for f in (1.5,1.8,2.1) for k in (1.75,2.,2.25)
            for a in ("current","onset")]+[(1.8,2.,"current",q) for q in (.95,.995)]
    envs=[[shell(sig,t) for t in (1.75,2.,2.25)] for sig in signals]
    panels=[]; measurements=[]; totals=[]; fixed=[]; step_errors=[]
    for f,k,a,q in combos:
        series=[];off0=None;d0=None;fixed_rays=[]
        for i,row in enumerate(frames):
            R=row["R"];sp=np.array(row["spacing_zyx_um"]);c=np.array(row["tissue_center_um"])
            mask=(labels[str(f)][i]==1).astype("f")
            v=np.array(row["pockets"][str(f)][0]["centroid_zyx_um"])-c;v/=np.linalg.norm(v)
            if i==0:d0=v.copy()
            d=v if a=="current" else d0
            env,clear=envs[i][(1.75,2.,2.25).index(k)]
            containment=float(env[mask.astype(bool)].mean())
            r,offs=native(mask,env,sp,c,d,R,q)
            if i==0: off0=offs.copy()
            meta=dict(fluid_threshold=f,cortex_threshold=k,axis=a,cap_q=q)
            ok=clear and containment>=.99 and r["all_cortex"] and r["paired_coverage"]>=.9 and r["min_surface_gap_um"] is not None and r["min_surface_gap_um"]>=-1e-8
            rec=dict(**meta,time_h=row["t_h"],clear_faces=clear,containment=containment,ok=ok,**r)
            if q==.99:
                past=next(x for x in old["readings"] if x["q"]==q and x["threshold"]==f and x["time_h"]==row["t_h"] and x["axis"]==a.replace("onset","onset_radial").replace("current","current_radial"))
                assert abs(r["B_R"]-past["edge"])<1e-12
            if (f,k,a,q)==(1.8,2.,"current",.99):
                finer,_=native(mask,env,sp,c,d,R,q,step=.05)
                step_errors.append({s:finer[s]-r[s] for s in ("C_um","surface_gap_um")})
                panels.append((signals[i],mask,env,sp,c,d,offs,rec))
            if a=="onset" and q==.99:
                b,h=crossings((mask,env),sp,c,d0,off0*(R/frames[0]["R"]),R,.1)
                fixed_rays.append((b,h))
            series.append(rec);measurements.append(rec)
        for l,r in ((0,1),(1,2),(0,2)):
            totals.append(dict(**meta,start=frames[l]["t_h"],end=frames[r]["t_h"],**contrast(series[l],series[r])))
        if fixed_rays:
            valid=np.array([np.isfinite(b)&np.isfinite(h)&(h>=b) for b,h in fixed_rays])
            common=valid.all(axis=0)
            gaps=[float(np.median((h-b)[common])) for b,h in fixed_rays] if common.any() else []
            fixed.append(dict(**meta,rays=len(common),by_frame=valid.sum(axis=1).tolist(),common=int(common.sum()),
                ok=all(s["clear_faces"] and s["containment"]>=.99 for s in series) and bool(common.mean()>=.9),gaps_um=gaps,
                widening_um=gaps[-1]-gaps[0] if gaps else None,paired_median_change_um=float(np.median(
                ((fixed_rays[-1][1]-fixed_rays[-1][0])-(fixed_rays[0][1]-fixed_rays[0][0]))[common])) if gaps else None))
    store("results.json",dict(protocol_sha256=LOCK,producer_sha256=sha(Path(__file__)),
         inputs=[{key:r[key] for key in ("burst","t_h","sha256","ome_sha256","R","spacing_zyx_um")} for r in frames],
         measurements=measurements,intervals=totals,fixed_region=fixed,half_step_differences_um=step_errors))
    for name,rows in (("measurements.csv",measurements),("intervals.csv",totals)):
        with (H/name).open("w",newline="") as ff:
            fields=list(dict.fromkeys(j for r in rows for j in r));w=csv.DictWriter(ff,fieldnames=fields);w.writeheader();w.writerows(rows)
    figure(frames,panels)

if __name__=="__main__": main()
