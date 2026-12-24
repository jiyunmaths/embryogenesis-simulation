"""Track two known pockets through every frame. Preserve ambiguous and missing links."""
import sys
import xml.etree.ElementTree as ET

import numpy as np
import tifffile
from forecast import HERE, PRIOR, LOCK, digest, endpoints, load, save
from download import BASE, BURST, EMBRYO, RAW, WEB, check
import track

FIRST = track.STAGE5 / "evaluation_raw/november_lightsheet" / EMBRYO
LAST = BASE / "blastocyst-e2-drainage-v1/raw"

def match(old,new,shift):
    # Same contingency table and mutual uniqueness as track.matching. No distances needed.
    # Preserve the counts outside the overlap of the registered fields in the denominators.
    src, dst = [], []
    for n,s in zip(old.shape,shift):
        assert abs(s)<n
        src.append(slice(max(0,-s),min(n,n-s)))
        dst.append(slice(max(0,s),min(n,n+s)))
    u,v=map(lambda x:np.bincount(x.ravel()),(old,new))
    joint=np.bincount(old[tuple(src)].ravel().astype(np.int32)*len(v)+new[tuple(dst)].ravel(),
                      minlength=len(u)*len(v)).reshape(len(u),len(v))[1:,1:]
    cover=joint/np.minimum(u[1:,None],v[None,1:])
    iou=joint/(u[1:,None]+v[None,1:]-joint)
    valid=(cover>=.30)&(iou>=.10)
    unique=valid&(valid.sum(axis=0)==1)&(valid.sum(axis=1)[:,None]==1)
    by_rank={i+1:dict(rank=int(j+1),intersection=int(joint[i,j]),iou=float(iou[i,j]),
                      coverage=float(cover[i,j])) for i,j in zip(*np.where(unique))}
    return by_rank

def main():
    receipt=(HERE/"forecasts.sha256").read_text().strip()
    assert digest(HERE/"forecasts.json")==receipt
    xml=ET.parse(FIRST/(BURST+"__companion.ome")).getroot()
    pix=xml.find(".//{*}Pixels")
    assert (int(pix.get("SizeT")),int(pix.get("SizeZ")),pix.get("TimeIncrementUnit"),
            float(pix.get("TimeIncrement")))==(31,41,"s",10.)
    assert all(pix.get("PhysicalSize"+s+"Unit")=="µm" for s in "ZYX")
    spacing=np.array([float(pix.get("PhysicalSize"+s)) for s in "ZYX"])*[1,track.BLOCK,track.BLOCK]
    frames=[]; origins={}; preceding={}; prev_ids={}
    for index in range(1,32):
        container=FIRST if index==1 else LAST if index==31 else RAW
        name=f"t{index:04d}_Channel_1.tif"
        p=container/(BURST+"__"+name)
        uid=pix.find(f"{{*}}TiffData[@FirstT='{index-1}']/{{*}}UUID")
        assert uid is not None and uid.get("FileName").replace(" ","_")==name
        with tifffile.TiffFile(p) as tf:
            embedded=ET.fromstring(tf.pages[0].description)
            assert uid.text.strip()==embedded.get("UUID") and embedded.find("{*}BinaryOnly").get("UUID")==xml.get("UUID")
            assert len(tf.pages)==41 and all(page.shape==(1024,1024) for page in tf.pages)
            signal=np.stack([track.preprocess_plane(page.asarray()).astype("float32") for page in tf.pages])
        center,radius=track.cortex_geometry_um(signal,*spacing[::-1])
        ctr=np.array(center[::-1])
        info={}
        for cutoff in track.THRESHOLDS:
            key=str(cutoff)
            labels=track.ranked_components(signal,cutoff,spacing.prod())
            vols=np.bincount(labels.ravel())[1:]*spacing.prod()/1000
            group={}
            if index==1:
                start_ids=[]
                for v in endpoints[key]["before"]:
                    ids=np.flatnonzero(np.isclose(vols,v,rtol=0,atol=1e-8))
                    assert len(ids)==1
                    start_ids.append(int(ids[0]+1))
                origins[key]=(labels,start_ids)
                first_ctr=ctr
            for link in ("adjacent","from_first"):
                old,ids0=origins[key] if link=="from_first" or index==1 else (preceding[key],None)
                ref=first_ctr if link=="from_first" or index==1 else prev_ctr
                cache={}
                for frame in ("tissue","camera"):
                    ids=ids0 if ids0 is not None else prev_ids[key,frame]
                    shift=tuple(np.rint((ctr-ref)/spacing).astype(int) if frame=="tissue" else (0,0,0))
                    if index==1:
                        new=list(ids); scores=[]
                    else:
                        if shift not in cache:
                            cache[shift]=match(old,labels,shift)
                        links=[cache[shift].get(i) for i in ids]
                        new=[x["rank"] if x is not None else None for x in links]
                        scores=links
                    group[link+"_"+frame]=dict(ids=new,volumes=[float(vols[i-1]) if i else None for i in new],
                                               links=scores,shift_voxels=list(map(int,shift)))
                    if link=="adjacent":
                        prev_ids[key,frame]=new
            group["all_volumes_pL"]=vols.tolist()
            info[key]=group
            preceding[key]=labels
        row=dict(index=index,minute=60+(index-1)/6,sha256=digest(p),uuid=uid.text.strip(),
                 source=f"{WEB}/{EMBRYO}/{BURST}/{name}",center_zyx_um=ctr.tolist(),radius_um=radius,thresholds=info)
        if index in (1,31):
            refs=load(PRIOR/"extra_images.json")["images"][-1]
            assert row["sha256"]==refs["ref_sha256" if index==1 else "raw_sha256"]
            for key,group in info.items():
                for frame in ("tissue","camera"):
                    desired=endpoints[key]["before"] if index==1 else endpoints[key][frame]["volumes"]
                    np.testing.assert_allclose(group["from_first_"+frame]["volumes"],desired,rtol=0,atol=1e-8)
        frames.append(row)
        prev_ctr=ctr
        print("Verified frame",index,flush=True)
    save(HERE/"measurements.json",dict(protocol=LOCK,forecast=receipt,companion_sha256=digest(FIRST/(BURST+"__companion.ome")),
         producer=digest(HERE/"measure.py"),thresholds=list(track.THRESHOLDS),spacing_zyx_um=spacing.tolist(),frames=frames))

if __name__=="__main__":
    main()
