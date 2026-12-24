"""Replay measured lower-field clipping on known cavity trajectories and complete September stacks."""
import argparse
import csv
import hashlib
import importlib.util
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from xml.etree import ElementTree as ET

import numpy as np
from scipy import ndimage
import tifffile

from benchmarks import blastocyst_september_screen as screen


REPO = Path(__file__).resolve().parents[1]
DATA = Path("/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks")
AUDIT = REPO / "archive/study-reviews/2026-12-01-november-continuity"
PROTOCOL = REPO / "archive/study-reviews/2026-12-02-cavity-clipping/protocol.md"
EXPECTED_PROTOCOL = "6fe932af8cf6ba53961b81ba0e76023a2271d6661f3a353ae5fe4c771013e36d"
AREA_AXES = np.array([52., 52., 36.])
R_EQ = float(np.cbrt(AREA_AXES.prod()))
COSINES = np.linspace(-1, 1, 9)
POLICIES = ("uncropped", "shared_cut", "individual_cut")


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def read_csv(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def save(path, obj):
    path.write_text(json.dumps(obj, indent=2, allow_nan=False) + "\n")


def inputs(data):
    nov = data / "blastocyst-stage5-prediction-v1"
    sept = data / "blastocyst-september-screen-v1"
    files = dict(protocol=PROTOCOL, code=Path(__file__), segmenter=Path(screen.__file__),
                 scorer=AUDIT/"audit.py", prediction=nov/"locked_predictions.json",
                 receipt=nov/"evaluation/prediction_lock_receipt.json",
                 november=nov/"evaluation/november_measurements.csv",
                 assignment=AUDIT/"assignment.json", prior_scores=AUDIT/"coverage_scores.json",
                 september=sept/"september_measurements.csv")
    hashes = {k:digest(v) for k,v in files.items()}
    prior = json.loads(files["prior_scores"].read_text())
    locked = json.loads(files["prediction"].read_text())
    receipt = json.loads(files["receipt"].read_text())
    if (hashes["protocol"] != EXPECTED_PROTOCOL or hashes["prediction"] != receipt["locked_predictions_sha256"]
            or hashes["segmenter"] != locked["september_screen_sha256"]
            or hashes["november"] != prior["inputs"]["november_measurements.csv"]):
        raise ValueError("A locked input changed")
    reassigned = json.loads(files["assignment"].read_text())["reassignments"]
    profiles = {}
    for e, result in prior["scores"]["audited_all"]["embryos"].items():
        if result["migration_passed"] is not True:
            continue
        start, end = result["onset"]["burst"], result["peak"]["burst"]
        rows = sorted((r for r in read_csv(files["november"]) if
                       reassigned.get(r["burst"], r["embryo"]) == e and start <= r["burst"] <= end),
                      key=lambda r:r["burst"])
        profiles[e] = dict(bursts=[r["burst"] for r in rows], areas=[float(r["first_z_bright_um2"]) for r in rows],
                           volumes=[result["onset"]["um3"], result["peak"]["um3"]], shift=result["shift"],
                           spacing=[float(rows[0][k])*m for k,m in
                                    (("dx_um",screen.BLOCK),("dy_um",screen.BLOCK),("dz_um",1))])
    return profiles, locked["predictions"]["november_lightsheet_holdout"], hashes


def face_area(plane, xy_area):
    labels, n = ndimage.label(plane > 2.0)
    return float(np.bincount(labels.ravel())[1:].max() * xy_area) if n else 0.


def best_cut(areas, target):
    return int(np.argmin(abs(np.asarray(areas) - target)))


def apply_cut(stack, cut):
    if cut == 0:
        return stack
    cropped = np.zeros_like(stack)
    cropped[:-cut] = stack[cut:]
    return cropped


def observe(stack, spacing):
    dx, dy, dz = spacing
    volumes, mask = screen.enclosed_cavities(stack, 1.8, dx*dy*dz)
    center, radius = screen.cortex_geometry_um(stack, dx, dy, dz)
    largest = volumes[0] if volumes else 0.
    e = None
    if largest >= 1000 and center is not None and radius > 0:
        z,y,x = np.nonzero(mask)
        pc = np.array([x.mean()*dx,y.mean()*dy,z.mean()*dz])
        e = float(np.linalg.norm(pc-center) / screen.r_eq_guard(radius))
    return dict(vol=largest, ecc=e, share=largest/sum(volumes) if volumes else None,
                full=not bool(np.any(stack[[0,-1]]>2)), cortex_radius=radius,
                center_z_um=float(center[2]) if center is not None else None)


def sample_cuts(stack, spacing, targets, mid, shared=None):
    areas = [face_area(plane, spacing[0]*spacing[1]) for plane in stack[:mid+1]]
    cuts = {name:best_cut(areas, target) for name,target in targets.items()}
    if shared is not None:
        cuts["shared_cut"] = shared
    cuts["uncropped"] = 0
    measurements = {cut:observe(apply_cut(stack, cut), spacing) for cut in set(cuts.values())}
    rows = {}
    for name,cut in cuts.items():
        target = targets.get(name, targets.get("individual_cut")) if name!="uncropped" else None
        error = areas[cut]-target if target is not None else None
        rows[name] = dict(**measurements[cut], cut_planes=cut, achieved_area=areas[cut], target_area=target,
                          matched=(abs(error)<=max(350.,.1*target)) if error is not None else True)
    return rows


def phantom_coordinates(spacing):
    dx,dy,dz = spacing
    x = (np.arange(256)-128.)[None,None,:]*dx/AREA_AXES[0]
    y = (np.arange(256)-128.)[None,:,None]*dy/AREA_AXES[1]
    z = (np.arange(41)-20.)[:,None,None]*dz/AREA_AXES[2]
    r2 = x*x+y*y+z*z
    tissue = np.where(r2<=.95**2,110,np.where(r2<=1.,114,100)).astype(np.uint16)
    return x,z,r2,tissue


def preprocess_phantom(binned, verify=False):
    # Every synthetic 4x4 raw block is constant. Lateral margins contain bath.
    if np.any(binned[:,:,:30] != 100) or np.any(binned[:,:,-30:] != 100):
        raise ValueError("Synthetic tissue overlaps the background margins")
    roi = binned[:,screen.Y_SLICE,screen.X_SLICE].astype(np.float64)-100.
    image = ndimage.gaussian_filter(roi, sigma=(0,1.2,1.2)).astype(np.float32)
    if verify:
        raw_result = np.stack([screen.preprocess_plane(p.repeat(screen.BLOCK,0).repeat(screen.BLOCK,1))
                               for p in binned]).astype(np.float32)
        np.testing.assert_array_equal(image,raw_result)
    return image


def synthetic_job(params):
    embryo, profile, cosine = params
    spacing = profile["spacing"]
    x,z,r2,tissue = phantom_coordinates(spacing)
    sine = np.sqrt(1.-cosine**2)
    projection = x*sine+z*cosine
    perp2 = np.maximum(r2-projection**2,0.)
    base = preprocess_phantom(tissue)
    base_areas = [face_area(p,spacing[0]*spacing[1]) for p in base[:21]]
    records = []
    for k,(burst,target) in enumerate(zip(profile["bursts"],profile["areas"])):
        progress = k/(len(profile["bursts"])-1)
        vol = np.interp(progress,[0,1],profile["volumes"])
        a = np.cbrt(3*vol/(4*np.pi))/R_EQ
        radial,tangent = .55*a,a/np.sqrt(.55)
        cut = best_cut(base_areas,target)
        for arm,c in (("stationary",.65),("moving",.65-.35*progress)):
            u = min(1.,c*radial/(tangent**2-radial**2))
            max_norm = np.sqrt((c+radial*u)**2+tangent**2*(1-u*u))
            if max_norm >= 1.:
                raise ValueError(f"Lumen crosses tissue boundary: {embryo} {arm} {vol}")
            inside = ((projection-c)/radial)**2+perp2/tangent**2 <= 1.
            frame = np.where(inside,100,tissue).astype(np.uint16)
            stack = preprocess_phantom(frame,verify=(k==0 and cosine==0 and arm=="stationary"))
            true_ecc = float(c*np.hypot(AREA_AXES[0]*sine, AREA_AXES[2]*cosine)/R_EQ)
            for policy,row in sample_cuts(stack,spacing,{"individual_cut":target},20,cut).items():
                records.append(dict(embryo=embryo,burst=burst,cosine=float(cosine),arm=arm,policy=policy,
                                    true_vol=float(vol),true_ecc=true_ecc,max_scaled_radius=float(max_norm),**row))
    return records


def september_frames(data,profiles):
    root = data/"blastocyst-september-screen-v1"
    frames = [r for r in read_csv(root/"september_measurements.csv") if r["axially_untruncated"]=="True"]
    measured = [r for r in frames if r["t1p8_eccentricity"]]
    t0 = min(float(r["time_h"]) for r in measured)
    tp = float(max(measured,key=lambda r:float(r["t1p8_largest_um3"]))["time_h"])
    if len({r["embryo"] for r in frames})!=1 or tp<=t0:
        raise ValueError("Review fully imaged September series")
    records = []
    for r in frames:
        t = float(r["time_h"])
        folder = screen.locate_embryo_dir(r["embryo"],data/"blastocyst-first-tests-v1",root)
        file = folder/(r["burst"]+"__t0001_Channel_1.tif")
        if digest(file)!=r["sha256"]:
            raise ValueError(f"September stack changed: {file}")
        with tifffile.TiffFile(file) as f:
            stack = np.stack([screen.preprocess_plane(p.asarray()) for p in f.pages]).astype(np.float32)
        dx,dy,dz = float(r["dx_um"])*screen.BLOCK,float(r["dy_um"])*screen.BLOCK,float(r["dz_um"])
        orig = observe(stack,(dx,dy,dz))
        np.testing.assert_allclose(orig["vol"],float(r["t1p8_largest_um3"]),rtol=1e-12)
        if r["t1p8_eccentricity"]:
            np.testing.assert_allclose(orig["ecc"],float(r["t1p8_eccentricity"]),rtol=1e-12)
        elif orig["ecc"] is not None:
            raise ValueError("September reference detection mismatch")
        if not orig["full"]:
            raise ValueError("Expected a complete stack")
        targets = {}
        for e,profile in profiles.items():
            area = profile["areas"]
            progress = np.clip((t-t0)/(tp-t0),0.,1.)
            targets[e+"_schedule"] = float(np.interp(progress,np.linspace(0,1,len(area)),area))
            targets[e+"_onset"] = area[0]
            targets[e+"_peak"] = area[-1]
        for name,row in sample_cuts(stack,(dx,dy,dz),targets,int(np.floor(orig["center_z_um"]/dz))).items():
            records.append(dict(source_embryo=r["embryo"],burst=r["burst"],hour=t,policy=name,**row))
    return records


def score_sets(series,targets):
    # Invoke the frozen, four-embryo November audit. Padding for e5 only
    # satisfies its input layout. Its output is never part of this experiment.
    spec = importlib.util.spec_from_file_location("continuity_audit",AUDIT/"audit.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    rows = [dict(r,embryo=e) for e,records in series.items() for r in records]
    rows.append(dict(embryo=module.E5,burst="20201124_000000_placeholder",vol=0.,ecc=None,share=None,full=True))
    scored = module.evaluate(rows,{},"all",targets)["embryos"]
    return {e:scored[e] for e in series}


def run(data,out,workers):
    profiles, targets, hashes = inputs(data)
    out.mkdir(parents=True,exist_ok=True)
    if (out/"summary.json").exists():
        raise FileExistsError(out/"summary.json")
    (out/"protocol.md").write_bytes(PROTOCOL.read_bytes())
    jobs = [(e,p,c) for e,p in profiles.items() for c in COSINES]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        synthetic = [r for rows in pool.map(synthetic_job,jobs) for r in rows]
    september = september_frames(data,profiles)
    runs = []
    for c in COSINES:
        for arm in ("stationary","moving"):
            for policy in POLICIES:
                groups = {e:[r for r in synthetic if (r["cosine"],r["arm"],r["policy"],r["embryo"])==(c,arm,policy,e)]
                          for e in profiles}
                for e,score in score_sets(groups,targets).items():
                    group = groups[e]
                    observed = [group[0]["ecc"],group[-1]["ecc"]]
                    true_shift = group[-1]["true_ecc"]-group[0]["true_ecc"]
                    runs.append(dict(embryo=e,cosine=float(c),arm=arm,policy=policy,matched=all(r["matched"] for r in group),
                                     n_frames=len(group),n_area_misses=sum(not r["matched"] for r in group),
                                     true_shift=true_shift, matched_time_shift=(observed[1]-observed[0]
                                     if None not in observed else None),**score))
    empirical = {}
    for condition in ("uncropped","schedule","onset","peak"):
        groups = {e:[r for r in september if r["policy"]==("uncropped" if condition=="uncropped" else e+"_"+condition)]
                  for e in profiles}
        empirical[condition]=score_sets(groups,targets)
    save(out/"synthetic_frames.json",synthetic)
    save(out/"september_frames.json",september)
    save(out/"summary.json",dict(hashes=hashes,profiles=profiles,synthetic=runs,september=empirical,
                                 n_uncropped_september=sum(r["policy"]=="uncropped" for r in september)))
    print(f"Wrote {len(runs)} synthetic trajectory scores and {len(september)} September frame readouts to {out}",flush=True)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data",type=Path,default=DATA)
    parser.add_argument("--out",type=Path,default=DATA/"blastocyst-clipping-control-v1")
    parser.add_argument("--workers",type=int,default=4)
    args = parser.parse_args()
    run(args.data,args.out,args.workers)
