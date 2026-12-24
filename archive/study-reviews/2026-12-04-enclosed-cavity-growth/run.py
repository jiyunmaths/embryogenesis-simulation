"""Retrospective same-cavity measurement from three explicitly allowed stacks."""
import csv
import hashlib
import json
import sys
import xml.etree.ElementTree as ET
from datetime import datetime
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import brentq
import tifffile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path[:0] = [str(ROOT), str(HERE.parent / "2026-12-02-e2-pocket-tracking")]
import track as tracker

LOCK = "ec7b004befa68de1c74fbca46a435679283f84c5be3c8ab0c64a5ce6a92236a6"
SOURCE = Path("/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-september-screen-v1")
FRAMES = ("20200910_032448_30_blebend", "20200910_035448_30", "20200910_042448_29")
THRESHOLDS = (1.5, 1.8, 2.1)
ANGLES = (45, 60, 90)
RADII = np.linspace(1.5, 2.4, 91)


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def store(filename, value):
    (HERE / filename).write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")


def lens(a, angle):
    theta = np.deg2rad(angle)
    h = a*np.tan(theta/2)
    C = (a*a+h*h)/(2*h)
    V = np.pi*h*(3*a*a+h*h)/3
    S = 2*np.pi*(a*a+h*h)
    M = 4*np.pi*h + np.pi*a*(np.pi-2*theta)
    return theta,h,C,V,S,M


def expansion(volume, a, angle):
    _,_,_,v,s,m = lens(a, angle)
    if volume < v:
        raise ValueError("The seed exceeds this frame's measured volume")
    return brentq(lambda u: v+u*(s+u*(m+u*4*np.pi/3))-volume,
                  0., np.cbrt(3*volume/(4*np.pi)), xtol=1e-13)


def support(a, angle, alpha):
    theta,h,C,*_ = lens(a,angle)
    return (C-(C-h)*np.cos(alpha)) if alpha<=theta else a*np.sin(alpha)


def images():
    refpath = SOURCE / "september_measurements.csv"
    with refpath.open() as f:
        rr = {r["burst"]:r for r in csv.DictReader(f)
              if r["embryo"] == "200909_e1" and r["burst"] in FRAMES}
    rows, pictures = [], []
    masks = {str(t):[] for t in THRESHOLDS}
    for n,b in enumerate(FRAMES):
        base = SOURCE/"raw/200909_e1"
        path = base/(b+"__t0001_Channel_1.tif")
        meta = base/(b+"__companion.ome")
        ref = rr[b]
        assert sha(path) == ref["sha256"] and float(ref["time_h"]) == 3+n/2
        ome = ET.parse(meta).find(".//{*}Image")
        assert ome.get("Name") == "e1_Single plane"
        pix = ome.find("{*}Pixels")
        ent = pix.find("{*}TiffData[@FirstT='0']")
        assert all(ent.get(k)==v for k,v in dict(FirstC="0",FirstZ="0",IFD="0",PlaneCount="41").items())
        spacing = np.array([float(pix.get("PhysicalSize"+c)) for c in "ZYX"])
        assert all(pix.get("PhysicalSize"+c+"Unit")=="µm" for c in "ZYX")
        assert np.array_equal(spacing, [float(ref["d"+c+"_um"]) for c in "zyx"])
        spacing *= [1,tracker.BLOCK,tracker.BLOCK]
        with tifffile.TiffFile(path) as f:
            assert len(f.pages)==int(pix.get("SizeZ"))==41
            assert ET.fromstring(f.pages[0].description).get("UUID")==ent.find("{*}UUID").text.strip()
            sig = np.stack([tracker.preprocess_plane(p.asarray()).astype("float32") for p in f.pages])
        if rows:
            assert np.array_equal(spacing, rows[-1]["spacing_zyx_um"])
        faces = [float(sig.take(j,axis=i).max()) for i in range(3) for j in (0,-1)]
        center,R = tracker.cortex_geometry_um(sig,*spacing[::-1])
        assert abs(R-float(ref["cortex_equiv_radius_um"]))<1e-8
        row = dict(burst=b,t_h=3+n/2,sha256=ref["sha256"],ome_sha256=sha(meta),face_maxima=faces,
                   covered=max(faces)<=2.,tissue_center_um=center[::-1].tolist(),R=R,
                   tissue_volume_pL=4*np.pi*R**3/3000,spacing_zyx_um=spacing.tolist(),pockets={})
        for t in THRESHOLDS:
            k = str(t)
            lab = tracker.ranked_components(sig,t,spacing.prod())
            masks[k].append(lab)
            pref = "t"+k.replace(".","p")
            assert lab.max() == int(ref[pref+"_n_enclosed"])
            props=[]
            for rank in range(1,int(lab.max())+1):
                xyz = np.argwhere(lab==rank)*spacing
                p = tracker.per_pocket(xyz,center[::-1],R,None)
                v = len(xyz)*spacing.prod()
                if rank==1:
                    assert abs(v-float(ref[pref+"_largest_um3"]))<1e-6
                    if t==1.8:
                        assert abs(p["eccentricity"]-float(ref["t1p8_eccentricity"]))<1e-7
                props.append(dict(volume_um3=v,e=p["eccentricity"],centroid_zyx_um=p["center_um"],
                                  inner=p["radial"]["inner_R"],outer=p["radial"]["outer_R"]))
            row["pockets"][k] = props
        rows.append(row)
        pictures.append(sig)
    return rows,masks,pictures


def measure(frame0, frame, p0, p):
    R0, R = frame0["R"],frame["R"]
    e0, e = p0["e"],p["e"]
    V0,V = p0["volume_um3"],p["volume_um3"]
    r0,r = (np.cbrt(3*v/(4*np.pi)) for v in (V0,V))
    sphere = abs(e0 + r0/R0-r/R)
    grid = []
    for angle in ANGLES:
        for a in RADII:
            u0,u = (expansion(v,a,angle) for v in (V0,V))
            extremes=[]
            for alpha in (0.,np.pi/2):
                H=support(a,angle,alpha)
                pred=e0+(H+u0)/R0-(H+u)/R
                assert pred>0
                extremes.append(pred-e)
            grid.append(dict(angle_deg=angle,seed_radius_um=float(a),axial_excess=extremes[0],
                             transverse_excess=extremes[1]))
    low=min(min(g["axial_excess"],g["transverse_excess"]) for g in grid)
    high=max(max(g["axial_excess"],g["transverse_excess"]) for g in grid)
    pad=0.005*(1/R0+1/R)
    assert e+low-pad>0
    return dict(t_h=frame["t_h"],volume_pL=V/1000,e=e,shift=e-e0,sphere_shift=sphere-e0,
                sphere_excess=sphere-e,lens_excess_sampled=[low,high],
                lens_excess_bounded=[low-pad,high+pad],gap_bound=pad,
                outer_shift=p["outer"]-p0["outer"],inner_shift=p["inner"]-p0["inner"]),grid


def run():
    assert sha(HERE/"protocol.md")==LOCK
    rows,masks,pictures=images()
    out = dict(protocol_sha256=LOCK,reads=list(FRAMES),manifest_sha256=sha(SOURCE/"september_measurements.csv"),
               tracker_sha256=sha(Path(tracker.__file__)),preprocessing_sha256=sha(ROOT/"benchmarks/blastocyst_september_screen.py"),
               frames=rows,tracking={},scores={})
    grids=[]
    for k, labs in masks.items():
        paths={}
        for scheme, reg in (("camera",False),("tissue",True)):
            tr=tracker.track(labs,rows,np.array(rows[0]["spacing_zyx_um"]),(0,2),reg)
            paths[scheme]=dict(path=tr["from_onset"],edges=tr["edges"])
        path=paths["camera"]["path"]
        passed=(all(r["covered"] for r in rows) and bool(rows[0]["pockets"][k]) and
                rows[0]["pockets"][k][0]["volume_um3"]>=1000 and len(path)==3 and path==paths["tissue"]["path"])
        out["tracking"][k]=dict(passed=passed,registrations=paths)
        if not passed: continue
        obs=[]
        for i,rank in path[1:]:
            sc,gg=measure(rows[0],rows[i],rows[0]["pockets"][k][0],rows[i]["pockets"][k][rank-1])
            obs.append(sc)
            grids.extend(dict(threshold=k,t_h=rows[i]["t_h"],**g) for g in gg)
        out["scores"][k]=obs
    store("results.json",out)
    if grids:
        with (HERE/"sensitivity.csv").open("w",newline="") as f:
            w=csv.DictWriter(f,fieldnames=grids[0]);w.writeheader();w.writerows(grids)
    if "1.8" in out["scores"]:
        fig,axs=plt.subplots(1,4,figsize=(12,3.25),layout="constrained",gridspec_kw={"width_ratios":[1,1,1,1.4]})
        path=out["tracking"]["1.8"]["registrations"]["tissue"]["path"]
        for (i,rank),ax in zip(path,axs):
            lab=masks["1.8"][i]; mask=(lab==rank)
            z=int(np.argmax(mask.sum(axis=(1,2))))
            img=pictures[i][z]
            ax.imshow(img,cmap="gray",vmin=0,vmax=np.percentile(img,99))
            ax.contour(mask[z],[.5],colors=["#22d3a2"],linewidths=1.1)
            ax.set_title(f'{rows[i]["t_h"]:g} h');ax.axis("off")
        ax=axs[-1]
        e0=rows[0]["pockets"]["1.8"][0]["e"]
        sc=out["scores"]["1.8"]
        time=[3,3.5,4]
        ax.plot(time,[e0]+[s["e"] for s in sc],"o-",label="Measured",color="#236b88")
        ax.plot(time,[e0]+[e0+s["sphere_shift"] for s in sc],"s--",label="Growth alone",color="#a0532d")
        ax.set(xlabel="Elapsed time (h)",ylabel="Distance from center / tissue radius",xticks=time)
        ax.legend(frameon=False,fontsize=9)
        fig.savefig(HERE/"tracked_cavity.png",dpi=145)
        plt.close(fig)
    for k,v in out["tracking"].items():
        print(k,v["passed"],v["registrations"]["tissue"]["path"],out["scores"].get(k,[]))

if __name__=="__main__":
    run()
