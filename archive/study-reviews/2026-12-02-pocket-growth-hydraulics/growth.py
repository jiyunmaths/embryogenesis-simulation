"""Apply the original e2 tracker to the corrected e1 and e4 sequences."""
import csv
from datetime import datetime
import json
import sys
import xml.etree.ElementTree as ET

import numpy as np
import tifffile

from shared import BENCH, HERE, LOCK, PREVIOUS, digest, save, verify_lock

sys.path.insert(0, str(PREVIOUS))
import track as original

STAGE = BENCH / "blastocyst-stage5-prediction-v1"
SOURCE = STAGE / "evaluation/november_measurements.csv"
ASSIGN = HERE.parent / "2026-12-01-november-continuity/assignment.json"
BASELINE = HERE.parent / "2026-12-02-cavity-observability/results.json"


def read_frame(ref, position):
    folder = STAGE / "evaluation_raw/november_lightsheet" / ref["embryo"]
    burst = ref["burst"]
    image = folder / (burst + "__t0001_Channel_1.tif")
    ome = ET.parse(folder / (burst+"__companion.ome")).find(".//{*}Image")
    assert ome.get("Name") == position
    pixels = ome.find("{*}Pixels")
    spacing = np.array([float(pixels.get("PhysicalSize"+k)) for k in "ZYX"]) * [1, original.BLOCK, original.BLOCK]
    assert all(pixels.get("PhysicalSize"+k+"Unit") == "µm" for k in "ZYX")
    assert digest(image) == ref["sha256"]
    with tifffile.TiffFile(image) as tif:
        assert len(tif.pages) == int(pixels.get("SizeZ")) == 41
        assert (ET.fromstring(tif.pages[0].description).get("UUID") ==
                pixels.find("{*}TiffData[@FirstT='0']/{*}UUID").text.strip())
        signal = np.stack([original.preprocess_plane(p.asarray()).astype("float32") for p in tif.pages])
    center, radius = original.cortex_geometry_um(signal, *spacing[::-1])
    assert abs(radius-float(ref["cortex_equiv_radius_um"])) < 1e-8
    row = dict(burst=burst, clock=datetime.strptime(burst[:15],"%Y%m%d_%H%M%S").strftime("%H:%M:%S"),
               sha256=ref["sha256"], radius=radius, tissue_center_um=center[::-1].tolist(), pockets={})
    labels = {}
    for t in original.THRESHOLDS:
        key = str(t)
        prefix = "t"+key.replace(".", "p")
        lab = original.ranked_components(signal, t, spacing.prod())
        count = int(lab.max())
        assert count == int(ref[prefix+"_n_enclosed"])
        props = []
        for rank in range(1, count+1):
            pts = np.argwhere(lab==rank)*spacing
            p = original.per_pocket(pts, center[::-1], radius, None)
            vol = len(pts)*spacing.prod()
            props.append(dict(volume_pL=vol/1000, ecc=p["eccentricity"], outer=p["radial"]["outer_R"],
                              inner=p["radial"]["inner_R"]))
            if rank <= 2:
                assert abs(vol-float(ref[prefix+("_largest_um3" if rank==1 else "_second_um3")])) < 1e-6
            if t == 1.8 and rank == 1 and ref["t1p8_eccentricity"]:
                assert abs(p["eccentricity"] - float(ref["t1p8_eccentricity"])) < 1e-7
        row["pockets"][key] = props
        labels[key] = lab
    return spacing, row, labels


def measure(rows, key, path):
    readings = []
    for i,rank in path:
        p = rows[i]["pockets"][key][rank-1]
        relative_r = np.cbrt(3000*p["volume_pL"]/(4*np.pi))/rows[i]["radius"]
        if not readings:
            tip = p["ecc"]+relative_r
            start_e, start_outer = p["ecc"], p["outer"]
        pred = abs(tip-relative_r)
        readings.append(dict(frame=i, rank=rank, clock=rows[i]["clock"], volume_pL=p["volume_pL"],
                             observed=p["ecc"], predicted=pred, observed_shift=p["ecc"]-start_e,
                             predicted_shift=pred-start_e, residual=p["ecc"]-pred, outer_shift=p["outer"]-start_outer))
    return readings


def bridge_path(edges, bridges, start, stop):
    path = [(start, 1)]
    gaps = []
    while path[-1][0] < stop:
        i, rank = path[-1]
        candidates = [p for p in edges[i]["pairs"] if p["unique"] and p["i"]==rank]
        if candidates:
            path.append((i+1, candidates[0]["j"]))
            continue
        edge = next((e for e in bridges if e["before"]==i and e["after"]<=stop), None)
        options = [p for p in edge["pairs"] if p["unique"] and p["i"]==rank] if edge else []
        if not options:
            break
        gaps.append(i+1)
        path.append((i+2,options[0]["j"]))
    return path,gaps


def run():
    verify_lock()
    old_hash = json.loads((PREVIOUS/"audit.json").read_text())["artifacts"]["track.py"]
    assert digest(PREVIOUS/"track.py")==old_hash
    with SOURCE.open() as f:
        refs=list(csv.DictReader(f))
    assignment=json.loads(ASSIGN.read_text())["reassignments"]
    baseline=json.loads(BASELINE.read_text())["trajectories"]
    groups={}
    for embryo in ("201123_e1", "201123_e4"):
        selected=sorted((r for r in refs if assignment.get(r["burst"],r["embryo"])==embryo), key=lambda r:r["burst"])
        names=[r["burst"] for r in selected]
        dates=[datetime.strptime(n[:15],"%Y%m%d_%H%M%S") for n in names]
        assert len(names)==16 and all((b-a).total_seconds()==1800 for a,b in zip(dates,dates[1:]))
        original_frames=baseline[embryo]["frames"]
        start,stop=(names.index(r["frame"]) for r in (original_frames[0],original_frames[-1]))
        rows=[]; masks={str(t):[] for t in original.THRESHOLDS}
        # Verify the single microscope position across each corrected acquisition series.
        position=ET.parse(STAGE/"evaluation_raw/november_lightsheet"/selected[0]["embryo"]/
                          (names[0]+"__companion.ome")).find(".//{*}Image").get("Name")
        for ref in selected:
            spacing,row,labels=read_frame(ref,position)
            if rows:
                assert np.array_equal(spacing,old_spacing)
            old_spacing=spacing
            rows.append(row)
            for k,v in labels.items():
                masks[k].append(v)
        results={}
        for key,labels in masks.items():
            results[key]={}
            for scheme,aligned in (("tissue",True),("camera",False)):
                tr=original.track(labels,rows,spacing,(start,stop),aligned)
                forward=tr["from_onset"] if labels[start].any() else []
                tail=list(reversed(tr["from_peak"])) if labels[stop].any() else []
                bridge,gaps=bridge_path(tr["edges"],tr["gap_checks"],start,stop) if forward else ([],[])
                endpoint_pair=[(start,1),(stop,1)] if forward and tail else []
                results[key][scheme]=dict(links=tr,forward=measure(rows,key,forward),
                                          peak_segment=measure(rows,key,tail),
                                          bridged=measure(rows,key,bridge), skipped=gaps,
                                          endpoint_rank1_only=measure(rows,key,endpoint_pair))
        r=results["1.8"]["tissue"]["endpoint_rank1_only"][-1]
        assert abs(r["residual"]-baseline[embryo]["peak_residual"])<1e-7
        groups[embryo]=dict(position=position,window=[start,stop],frames=rows,results=results)
    save("growth.json",dict(protocol_sha256=LOCK, producer=digest(HERE/"growth.py"), tracker=old_hash,
                            manifest=digest(SOURCE), assignment=digest(ASSIGN), embryos=groups))


if __name__=="__main__":
    run()
