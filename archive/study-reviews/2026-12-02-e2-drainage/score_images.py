"""Open the two additional stacks only after verifying the frozen prediction receipt."""
import json
import sys
import xml.etree.ElementTree as ET

import numpy as np
import tifffile

from study import HERE, OUT, BASE, RAW, BURSTS, TRACK, LOCK, digest, lock, write

sys.path.insert(0,str(TRACK))
from fetch import check
import track

def read(path):
    with tifffile.TiffFile(path) as tf:
        return np.stack([track.preprocess_plane(p.asarray()).astype("float32") for p in tf.pages])

def read_pair(burst,after,forecast,sources):
    base=track.STAGE5/"evaluation_raw/november_lightsheet"/track.EMBRYO
    first=base/(burst+"__t0001_Channel_1.tif")
    archive=json.loads((TRACK/"results.json").read_text())
    ref=next(r for r in archive["frames"] if r["burst"]==burst)
    assert digest(first)==ref["sha256"]
    added=RAW/sources[burst]["file"]
    assert digest(added)==sources[burst]["sha256"]
    check(added,burst,31)
    pix=ET.parse(base/(burst+"__companion.ome")).find(".//{*}Pixels")
    assert pix.get("TimeIncrementUnit")=="s" and float(pix.get("TimeIncrement"))*30==300
    spacing=np.array([float(pix.get("PhysicalSize"+k)) for k in "ZYX"])*[1,track.BLOCK,track.BLOCK]
    a,b=read(first),read(added)
    ca,ra=track.cortex_geometry_um(a,*spacing[::-1])
    cb,rb=track.cortex_geometry_um(b,*spacing[::-1])
    shift=np.rint((cb[::-1]-ca[::-1])/spacing).astype(int)
    results={}
    for t in track.THRESHOLDS:
        key=str(t)
        old=track.ranked_components(a,t,spacing.prod())
        new=track.ranked_components(b,t,spacing.prod())
        before=np.bincount(old.ravel())[1:]*spacing.prod()/1000
        latest=np.bincount(new.ravel())[1:]*spacing.prod()/1000
        ordered=forecast["measurements"][key][3 if after==35 else 4]
        ranks=[np.flatnonzero(np.isclose(before,v,atol=1e-8,rtol=0)) for v in ordered]
        assert all(len(rr)==1 for rr in ranks)
        ranks=[int(rr[0]+1) for rr in ranks]
        group={}
        for frame,dv in (("tissue",shift),("camera",np.zeros(3,int))):
            match=track.matching(old,new,dv,spacing)
            if frame=="tissue" and t==1.8:
                # Count old-mask coordinates landing inside each new label independently.
                for p in match["pairs"]:
                    pts=np.argwhere(old==p["i"])+dv
                    pts=pts[np.all((pts>=0)&(pts<new.shape),axis=1)]
                    assert np.count_nonzero(new[tuple(pts.T)]==p["j"])==p["intersection"]
            dest={p["i"]:p["j"] for p in match["pairs"] if p["unique"]}
            volumes=[latest[dest[r]-1] if r in dest else None for r in ranks]
            group[frame]=dict(volumes=volumes,change=[v-u if v is not None else None for v,u in zip(volumes,ordered)],
                              matches=match)
        results[key]=dict(**group,all_pockets=latest.tolist(),before=ordered,start_ranks=ranks)
    return dict(burst=burst,time=after,raw_sha256=digest(added),ref_sha256=ref["sha256"], readouts=results)

def compare(pred,delta,images):
    result={}
    for name,modeled,measure in (("volume",pred,"volumes"),("five_minute_change",delta,"change")):
        comparisons=[]
        for i,img in enumerate(images):
            for cell in range(2):
                values=[r["tissue"][measure][cell] for r in img["readouts"].values()]
                primary=img["readouts"]["1.8"]["tissue"][measure][cell]
                low=high=inside=None
                if all(x is not None for x in values):
                    low,high=min(values),max(values)
                    inside=bool(low<=modeled[i][cell]<=high)
                comparisons.append(dict(time=img["time"],pocket="AB"[cell],measured=primary,low=low,high=high,
                                        predicted=modeled[i][cell],inside=inside,
                                        error=modeled[i][cell]-primary if primary is not None else None))
        errors=[abs(c["error"]) for c in comparisons if c["error"] is not None]
        result[name]=dict(inside=sum(c["inside"] is True for c in comparisons),
                          scored=sum(c["inside"] is not None for c in comparisons),
                          mae=float(np.mean(errors)) if errors else None,points=comparisons)
    return result

def main():
    lock()
    receipt=(OUT/"predictions.sha256").read_text().strip()
    assert digest(OUT/"predictions.json")==receipt
    f=json.loads((OUT/"predictions.json").read_text());assert f["protocol"]==LOCK
    src=json.loads((RAW/"sources.json").read_text())
    images=[read_pair(b,t,f,src) for b,t in zip(BURSTS,(35,65))]
    results={}
    for r in f["records"]:
        results[f"{r['arm']}_{r['cap']}"]=compare(r["primary"]["prediction35_65"],r["primary"]["change35_65"],images)
    for name,p in f["baselines"].items():
        results[name]=compare(p,(np.array(p)-np.array(f["measurements"]["1.8"])[[3,4]]).tolist(),images)
    write(OUT/"extra_images.json",dict(protocol=LOCK,forecast=receipt,producer=digest(HERE/"score_images.py"),
                                       images=images,comparison=results))

if __name__=="__main__":
    main()
