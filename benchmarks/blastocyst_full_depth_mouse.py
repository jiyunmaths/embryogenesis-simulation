"""Full-field cavity measurement for the two calibrated ImageJ series in Zenodo 7525851."""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import tempfile
import zipfile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import ndimage as ndi
from scipy.spatial import ConvexHull
from skimage.filters import threshold_otsu
import tifffile


REPO = Path(__file__).resolve().parents[1]
PROTOCOL = REPO/"archive/study-reviews/2026-12-02-full-depth-mouse/protocol.md"
PROTOCOL_HASH = "34fa951d31efad745fdb2ceff854fd02a5a8c449bfc2c1f321dca683ae2defc5"
DATA = Path("/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-full-depth-mouse-v1")
MEMBERS = ["SI fig8b/first 26h.tif", "SI fig8b/last 20h.tif"]
MD5 = "601b2f08946bdcdb9bf4d1fdcfa7385b"
NEIGHBORS = np.ones((3,3,3),dtype=bool)


def digest(p,algo="sha256"):
    with p.open("rb") as f:
        return hashlib.file_digest(f,algo).hexdigest()


def box(a):
    _, y, x = a.shape
    if y%2 or x%2:
        a=np.pad(a,((0,0),(0,y%2),(0,x%2)),mode="edge")
    return a.reshape(a.shape[0],(y+1)//2,2,(x+1)//2,2).mean(axis=(2,4))


def smooth_channels(m,n):
    good=np.isfinite(m)&np.isfinite(n)&((m!=0)|(n!=0))
    fraction=box(good.astype(np.float32))
    blurred=ndi.gaussian_filter(fraction,(0,1.2,1.2))
    valid=fraction>.5
    signal=[]
    for channel in (m,n):
        a=ndi.gaussian_filter(box(np.where(good,channel,0)),(0,1.2,1.2))/np.maximum(blurred,1.e-6)
        ny,nx=a.shape[1:]
        sy,sx=max(1,ny//8),max(1,nx//8)
        corners=np.zeros((ny,nx),bool)
        corners[:sy,:sx]=corners[:sy,-sx:]=corners[-sy:,:sx]=corners[-sy:,-sx:]=True
        parts=[]
        all_corners=a[valid&corners]
        if all_corners.size==0:
            raise ValueError("No acquired pixels in any background corner")
        fallback=float(np.median(all_corners))
        for z in range(len(a)):
            at=valid[z]&corners
            baseline=np.median(a[z][at]) if at.any() else fallback
            a[z]-=baseline
            parts.append(a[z][at])
        pool=np.concatenate(parts)
        sigma=float(1.4826*np.median(abs(pool-np.median(pool))))
        if sigma<=0 or not np.isfinite(sigma):
            raise ValueError("Degenerate corner noise estimate")
        a[~valid]=0
        signal.append((a/sigma,sigma))
    return *signal,valid


def border(mask):
    return [int(np.count_nonzero(np.take(mask,i,axis=axis))) for axis in range(3) for i in (0,-1)]


def at_border(labels):
    return np.unique(np.concatenate([np.take(labels,i,axis=k).ravel() for k in range(3) for i in (0,-1)]))


def hull_geometry(mask,spacing):
    rows=mask.any(axis=2)
    z,y=np.nonzero(rows)
    xlo=mask.argmax(axis=2)[rows]
    xhi=mask.shape[2]-1-mask[:,:,::-1].argmax(axis=2)[rows]
    points=np.r_[np.c_[z,y,xlo],np.c_[z,y,xhi]]*spacing
    hull=ConvexHull(points)
    tris=points[hull.simplices]
    mid=points[hull.vertices].mean(axis=0)
    vol=np.abs(np.einsum("ij,ij->i",tris[:,0]-mid,np.cross(tris[:,1]-mid,tris[:,2]-mid)))/6
    return np.average((tris.sum(axis=1)+mid)/4,weights=vol,axis=0),float(np.cbrt(3*hull.volume/(4*np.pi)))


def analyze(m,n,spacing):
    (mem,sm),(nuc,sn),valid=smooth_channels(m,n)
    vox=float(np.prod(spacing))
    labels,count=ndi.label((mem>4)&valid,NEIGHBORS)
    if not count:
        raise ValueError("No tissue")
    tissue=labels==(np.bincount(labels.ravel())[1:].argmax()+1)
    rr=np.ceil(1.5/spacing).astype(int)
    dist=sum((g*s)**2 for g,s in zip(np.ogrid[tuple(slice(-i,i+1) for i in rr)],spacing))
    ball=dist<=1.5**2
    padded=np.pad(tissue,tuple((i,i) for i in rr))
    closed=ndi.binary_closing(padded,structure=ball)
    closed=closed[tuple(slice(i,-i) for i in rr)]|tissue
    envelope=ndi.binary_fill_holes(closed)
    faces=border(envelope)
    # Retain only missing support connected to the outside of the recorded volume.
    ext_lbl,n_ext=ndi.label(~valid,NEIGHBORS)
    boundary_ids=at_border(ext_lbl)
    ext=np.isin(ext_lbl,boundary_ids[boundary_ids>0]) if n_ext else None
    missing=bool(ext is not None and np.any(ndi.binary_dilation(tissue,structure=NEIGHBORS)&ext))
    center=np.array(ndi.center_of_mass(envelope))*spacing
    radius=float(np.cbrt(3*envelope.sum()*vox/(4*np.pi)))
    hc,hr=hull_geometry(envelope,spacing)
    n_thresh=float(threshold_otsu(nuc[envelope&valid]))
    nl,nn=ndi.label((nuc>n_thresh)&envelope&valid,NEIGHBORS)
    sizes=np.bincount(nl.ravel())
    keep=np.flatnonzero(sizes*vox>=15)
    keep=keep[keep!=0]
    nuclei=np.isin(nl,keep)
    centers=np.rint(ndi.center_of_mass(nuclei,nl,keep)).astype(int).reshape(-1,3)
    base=dict(full=not any(faces) and not missing, face_voxels=faces,missing_boundary=missing,
              tissue_um3=float(envelope.sum()*vox),radius=radius,center_zyx=center.tolist(),
              hull_radius=hr,hull_center_zyx=hc.tolist(),center_diff_R=float(np.linalg.norm(hc-center)/radius),
              n_nuclei=len(keep),nuclear_threshold=n_thresh,mem_noise=sm,nuc_noise=sn)
    top={}
    primary=np.zeros_like(tissue)
    for threshold in (2,3,4):
        dl,nd=ndi.label((mem<threshold)|~valid,NEIGHBORS)
        size=np.bincount(dl.ravel(),minlength=nd+1)
        ok=size*vox>=250
        ok[0]=False
        ok[at_border(dl)]=False
        if not valid.all():
            ok[np.unique(dl[~valid])]=False
        ok &= np.bincount(dl[envelope], minlength=nd+1)>=.99*size
        if len(centers):
            ok[dl[tuple(centers.T)]]=False
        ok &= np.bincount(dl[nuclei],minlength=nd+1)<.05*size
        ids=np.flatnonzero(ok)
        if len(ids):
            idx=ids[np.argmax(size[ids])]
            mask=dl==idx
            pc=np.array(ndi.center_of_mass(mask))*spacing
            vol=float(size[idx]*vox)
            ecc=float(np.linalg.norm(pc-center)/radius)
            ecc_h=float(np.linalg.norm(pc-hc)/hr)
            if threshold==3:
                primary=mask
        else:
            vol,ecc,ecc_h=0.,None,None
        top[str(threshold)]=dict(vol=vol,ecc=ecc,ecc_h=ecc_h,n=len(ids))
    return dict(**base,pockets=top), (mem,nuc,envelope,primary,nuclei)


def draw_frame(axes,images,key):
    mem,nuc,env,pocket,nuclei=images
    target=pocket if pocket.any() else env
    idx=np.rint(ndi.center_of_mass(target)).astype(int)
    for k,ax in enumerate(axes):
        def plane(mask):
            return np.take(mask,idx[k],axis=k)
        m,n=plane(mem),plane(nuc)
        rgb=np.zeros((*m.shape,3))
        rgb[:,:,0]=np.clip(m/max(1,float(np.percentile(mem[env],98))),0,1)
        rgb[:,:,2]=np.clip(n/max(1,float(np.percentile(nuc[env],98))),0,1)
        ax.imshow(rgb,aspect="auto")
        for mask,color in ((env,"white"),(pocket,"#2decbc")):
            v=plane(mask)
            if v.any() and not v.all():
                ax.contour(v.astype(float),[.5],colors=[color],linewidths=.6)
        ax.set_axis_off()
        ax.set_title(key+" "+("XY","XZ","YZ")[k],fontsize=8)


def decide(rows,t,full,hull=False):
    chosen=[r for r in rows if r["full"] or not full]
    field="ecc_h" if hull else "ecc"
    measured=[r for r in chosen if r["pockets"][t]["vol"]>=1000]
    big=[r for r in chosen if r["pockets"][t]["vol"]>=2000]
    def event(r):
        p=r["pockets"][t]
        return dict(frame=r["frame"],segment=r["segment"],local_h=r["local_h"],vol=p["vol"],ecc=p[field],full=r["full"])
    first=event(measured[0]) if measured else None
    peak=event(max(measured,key=lambda r:r["pockets"][t]["vol"])) if measured else None
    change=peak["ecc"]-first["ecc"] if first else None
    eligible=bool(peak and peak["vol"]>=15000 and len(big)>=3)
    return dict(frames=len(chosen),n_ge_1pl=len(measured),n_ge_2pl=len(big),first=first,peak=peak,change=change,
                passed=bool(change<=-.10 and .15<=peak["ecc"]<=.55) if eligible else None)


def extract(zf,name,temp):
    path=temp/Path(name).name
    with zf.open(name) as src,path.open("wb") as out:
        shutil.copyfileobj(src,out,8*1024**2)
    return path


def run(out):
    if digest(PROTOCOL)!=PROTOCOL_HASH:
        raise ValueError("Protocol checksum differs")
    archive=out/"ext_data fig8.zip"
    if digest(archive,"md5")!=MD5:
        raise ValueError("Zenodo MD5 differs")
    if (out/"score.json").exists():
        raise FileExistsError(out/"score.json")
    (out/"protocol.md").write_bytes(PROTOCOL.read_bytes())
    rows=[];meta=[]
    with tempfile.TemporaryDirectory(prefix="mouse-full-depth-") as tmp, zipfile.ZipFile(archive) as zf:
        files=[extract(zf,name,Path(tmp)) for name in MEMBERS]
        for seg,path in enumerate(files):
            with tifffile.TiffFile(path) as tf:
                ij=tf.imagej_metadata; series=tf.series[0]
                if series.axes!="TZCYX" or ij["unit"]!="micron" or ij["tunit"]!="min" or ij["channels"]!=3:
                    raise ValueError((series.axes,ij))
                if [v[:,-1].tolist() for v in ij["LUTs"][:2]]!=[[255,0,0],[0,0,255]]:
                    raise ValueError("Channel color mismatch")
                dx,dy=(np.divide(*tf.pages[0].tags[tag].value[::-1]) for tag in ("XResolution","YResolution"))
                spacing=np.array([ij["spacing"],2*dy,2*dx])
                meta.append(dict(member=MEMBERS[seg],axes=series.axes,shape=list(series.shape),spacing_zyx=spacing.tolist(),
                                 interval_min=ij["finterval"]))
            arr=tifffile.memmap(path)
            for i,frame in enumerate(arr):
                row,_=analyze(frame[:,0],frame[:,1],spacing)
                row.update(frame=len(rows),segment=seg+1,local_index=i,local_h=i*ij["finterval"]/60.)
                rows.append(row)
                print(row["frame"],row["full"],round(row["pockets"]["3"]["vol"]),row["n_nuclei"],flush=True)
        scores={f"{t}_{'full' if full else 'all'}_{'hull' if hull else 'filled'}":decide(rows,t,full,hull)
                for t in ("2","3","4") for full in (False,True) for hull in (False,True)}
        inspect={0,1,2,20,21,len(rows)-1}
        for t in scores.values():
            for k in ("first","peak"):
                if t[k]:inspect.add(t[k]["frame"])
        for start in range(0,len(inspect),5):
            subset=sorted(inspect)[start:start+5]
            fig,axes=plt.subplots(len(subset),3,figsize=(8,2.3*len(subset)),squeeze=False)
            for ix,fid in enumerate(subset):
                row=rows[fid]; seg=row["segment"]-1
                arr=tifffile.memmap(files[seg]);frame=arr[row["local_index"]]
                _,imgs=analyze(frame[:,0],frame[:,1],np.asarray(meta[seg]["spacing_zyx"]))
                draw_frame(axes[ix],imgs,f"Frame {fid}")
            fig.tight_layout();fig.savefig(out/f"review_{start}.png",dpi=120);plt.close(fig)
    (out/"score.json").write_text(json.dumps(dict(protocol=PROTOCOL_HASH,source_md5=MD5,code_sha256=digest(Path(__file__)),
        metadata=meta,n_embryos=1,rows=rows,scores=scores),indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,default=DATA)
    run(p.parse_args().out)
