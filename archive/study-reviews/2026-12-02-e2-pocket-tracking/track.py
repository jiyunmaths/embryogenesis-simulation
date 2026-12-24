"""Trace every detectable lumen through the 16 November e2 acquisitions."""

import argparse
from collections import Counter
import csv
from datetime import datetime
import hashlib
import json
from pathlib import Path
import shutil
import xml.etree.ElementTree as ET

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import ndimage as ndi
import tifffile

from benchmarks.blastocyst_september_screen import (
    BLOCK, MIN_LUMEN_UM3, THRESHOLDS, cortex_geometry_um, preprocess_plane,
)


HERE = Path(__file__).resolve().parent
BASE = Path("/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks")
STAGE5 = BASE / "blastocyst-stage5-prediction-v1"
EMBRYO = "201123_e2"
LOCK = "95efe1fcbf34f2e4ec1a45edbdfe4ac9d6fcafc1fa9579f1519dd689ab760b38"
ONSET, PEAK = "050513", "093513"


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def ranked_components(signal, threshold, voxel_volume):
    labels, n = ndi.label(signal < threshold, structure=np.ones((3, 3, 3), bool))
    counts = np.bincount(labels.ravel(), minlength=n+1)
    keep = counts * voxel_volume >= MIN_LUMEN_UM3
    keep[0] = False
    for axis in range(3):
        for plane in (0, -1):
            keep[np.unique(labels.take(plane, axis=axis))] = False
    ids = sorted(np.flatnonzero(keep), key=lambda label: (counts[label], label), reverse=True)
    ranks = np.zeros(n + 1, dtype=np.int32)
    ranks[ids] = np.arange(1, len(ids)+1)
    return ranks[labels].astype(np.min_scalar_type(len(ids)), copy=False)


def per_pocket(points, center, radius, onset_axis):
    offset = points.mean(axis=0) - center
    direction = offset / np.linalg.norm(offset)
    result = dict(voxels=len(points), center_um=points.mean(axis=0).tolist(),
                  eccentricity=float(np.linalg.norm(offset) / radius))
    for name, axis in (("radial", direction), ("onset_axis", onset_axis)):
        if axis is None:
            continue
        quantiles = np.quantile(points @ axis, [.01, .99])
        ref = float(center @ axis)
        relative = quantiles - ref
        result[name] = dict(inner_R=relative[0]/radius, outer_R=relative[1]/radius,
                            inner_um=relative[0], outer_um=relative[1], outer_camera_um=quantiles[1],
                            center_camera_um=ref)
    return result


def matching(early, late, shift, spacing):
    # Copy only corresponding slices. The denominator retains the complete original volumes.
    src, dst = [], []
    for n, delta in zip(early.shape, shift):
        if abs(delta) >= n:
            raise ValueError("Registration exceeds field")
        src.append(slice(max(0, -delta), min(n, n-delta)))
        dst.append(slice(max(0, delta), min(n, n+delta)))
    before, after = np.bincount(early.ravel()), np.bincount(late.ravel())
    a = early[tuple(src)].ravel().astype(np.int32)
    b = late[tuple(dst)].ravel().astype(np.int32)
    joint = np.bincount(a * len(after) + b, minlength=len(before)*len(after)).reshape(len(before), len(after))
    pairs = []
    for i in range(1, len(before)):
        for j in range(1, len(after)):
            overlap = int(joint[i, j])
            covered = overlap / min(before[i], after[j])
            iou = overlap / (before[i]+after[j]-overlap)
            ci = np.array(ndi.center_of_mass(early == i)) + shift
            cj = np.array(ndi.center_of_mass(late == j))
            pairs.append(dict(i=i, j=j, intersection=overlap, prev_vox=int(before[i]),
                              next_vox=int(after[j]), overlap_smaller=covered, iou=iou,
                              separation_um=float(np.linalg.norm((ci-cj)*spacing)),
                              qualifies=bool(covered >= .30 and iou >= .10)))
    left = Counter(p["i"] for p in pairs if p["qualifies"])
    right = Counter(p["j"] for p in pairs if p["qualifies"])
    for p in pairs:
        p["unique"] = p["qualifies"] and left[p["i"]] == right[p["j"]] == 1
    return dict(shift_voxels=shift.tolist(), pairs=pairs)


def walk(edges, start, stop):
    step = 1 if start < stop else -1
    path = [(start, 1)]
    for frame in range(start, stop, step):
        links = edges[min(frame, frame+step)]["pairs"]
        source, target = ("i", "j") if step == 1 else ("j", "i")
        matches = [p[target] for p in links if p["unique"] and p[source] == path[-1][1]]
        if not matches:
            break
        path.append((frame+step, matches[0]))
    return path


def track(labels, rows, spacing, window, registered):
    start, stop = window

    def compare(i, j):
        drift = (np.array(rows[j]["tissue_center_um"]) - rows[i]["tissue_center_um"]) / spacing
        shift = np.rint(drift).astype(int) if registered else np.zeros(3, int)
        return dict(before=i, after=j, **matching(labels[i], labels[j], shift, spacing))

    edges = [compare(i, i+1) for i in range(len(rows)-1)]
    forward, backward = walk(edges, start, stop), walk(edges, stop, start)
    swaps, unresolved, bridges = [], [], []
    for i in range(start, stop):
        links = {p["i"]: p["j"] for p in edges[i]["pairs"] if p["unique"]}
        if links.get(1, 0) > 1 and any(src > 1 and dest == 1 for src, dest in links.items()):
            swaps.append(i)
        if links.get(1) != 1:
            unresolved.append(i)
    for i in range(start, stop-1):
        if i in unresolved or i+1 in unresolved:
            bridges.append(compare(i, i+2))
    return dict(edges=edges, from_onset=forward, from_peak=backward, rank_swaps=swaps,
                leader_without_adjacent_rank1_link=unresolved, gap_checks=bridges,
                onset_uniquely_reaches_peak=forward[-1] == (stop, 1))


def plot(out, rows, labels, signals, window, spacing):
    start, stop = window
    centers = [np.argwhere(labels[i] == 1).mean(axis=0) for i in range(start, stop+1) if labels[i].any()]
    z, y, _ = np.rint(np.median(centers, axis=0)).astype(int)
    fig, axes = plt.subplots(4, 5, figsize=(12, 8.4), layout="constrained")
    high = np.percentile(np.concatenate([signal[z, ::4, ::4].ravel() for signal in signals]), 98.8)
    for k, index in enumerate(range(start, stop+1)):
        col = k % 5
        for plane, name in enumerate(("XY", "XZ")):
            ax = axes[2*(k//5)+plane, col]
            view = (z, slice(None), slice(None)) if plane == 0 else (slice(None), y, slice(None))
            img = signals[index][view]
            ranks = labels[index][view]
            aspect = 1 if plane == 0 else spacing[0]/spacing[2]
            ax.imshow(img, cmap="gray", vmin=0, vmax=high, aspect=aspect)
            if not plane:
                ax.set_title(rows[index]["clock"][:5])
            for rank, color in ((1,"#34e6bf"), (2,"#ffac4f"), (3,"#ee7caf")):
                mask = ranks == rank
                if mask.any() and not mask.all():
                    ax.contour(mask, [.5], colors=[color], linewidths=1.1)
            ax.set_xticks([])
            ax.set_yticks([])
            if col == 0:
                ax.set_ylabel(name)
    fig.suptitle("November e2 · primary segmentation on fixed acquisition sections")
    fig.savefig(out/"pocket_sections.png", dpi=145)
    plt.close(fig)
    return dict(z=int(z), y=int(y))


def run(out):
    protocol = HERE / "protocol.md"
    if digest(protocol) != LOCK:
        raise ValueError("Registration mismatch")
    out.mkdir(parents=True, exist_ok=True)
    table = STAGE5 / "evaluation/november_measurements.csv"
    with table.open() as stream:
        archived = sorted((r for r in csv.DictReader(stream) if r["embryo"] == EMBRYO),
                          key=lambda r: r["burst"])
    assert len(archived) == 16
    stamps = [datetime.strptime(r["burst"][:15], "%Y%m%d_%H%M%S") for r in archived]
    assert all((b-a).total_seconds() == 1800 for a,b in zip(stamps, stamps[1:]))
    start, stop = [next(i for i,s in enumerate(stamps) if s.strftime("%H%M%S") == t) for t in (ONSET, PEAK)]
    rows, signals = [], []
    masks = {str(t): [] for t in THRESHOLDS}
    base = STAGE5 / "evaluation_raw/november_lightsheet" / EMBRYO
    for i, (ref, stamp) in enumerate(zip(archived, stamps)):
        name = ref["burst"]
        path = base / (name + "__t0001_Channel_1.tif")
        assert digest(path) == ref["sha256"]
        ome = ET.parse(base / (name+"__companion.ome")).getroot()
        pixels = ome.find(".//{*}Pixels")
        spacing = np.array([float(pixels.get("PhysicalSize"+a)) for a in "ZYX"]) * [1,BLOCK,BLOCK]
        assert all(pixels.get("PhysicalSize"+a+"Unit") == "µm" for a in "ZYX")
        if i:
            assert np.array_equal(spacing, previous_spacing)
        previous_spacing = spacing
        with tifffile.TiffFile(path) as tif:
            assert len(tif.pages) == int(pixels.get("SizeZ")) == 41
            assert ET.fromstring(tif.pages[0].description).get("UUID") == pixels.find(
                "{*}TiffData[@FirstT='0']/{*}UUID").text.strip()
            signal = np.stack([preprocess_plane(p.asarray()).astype("float32") for p in tif.pages])
        center, radius = cortex_geometry_um(signal, *spacing[::-1])
        center = center[::-1]
        assert abs(radius-float(ref["cortex_equiv_radius_um"])) < 1e-8
        signals.append(signal)
        row = dict(burst=name, clock=stamp.strftime("%H:%M:%S"), sha256=ref["sha256"],
                   radius=radius, tissue_center_um=center.tolist(), pockets={})
        for t in THRESHOLDS:
            key = str(t)
            labels = ranked_components(signal, t, spacing.prod())
            masks[key].append(labels)
            sizes = np.bincount(labels.ravel())[1:]
            prefix = "t"+key.replace(".", "p")
            assert len(sizes) == int(ref[prefix+"_n_enclosed"])
            for rank, field in enumerate(("largest_um3", "second_um3")):
                vol = sizes[rank]*spacing.prod() if rank < len(sizes) else 0.
                assert abs(vol-float(ref[prefix+"_"+field])) < 1e-6
            row["pockets"][key] = []
        rows.append(row)
    results = {}
    for key, labels in masks.items():
        center = rows[start]["tissue_center_um"]
        first = np.argwhere(labels[start] == 1)
        axis = first.mean(axis=0)*spacing-center if first.size else None
        if axis is not None:
            axis /= np.linalg.norm(axis)
        for i, mask in enumerate(labels):
            for rank in range(1, int(mask.max())+1):
                p = per_pocket(np.argwhere(mask == rank)*spacing, rows[i]["tissue_center_um"], rows[i]["radius"], axis)
                p.update(rank=rank, volume_pL=p["voxels"]*spacing.prod()/1000)
                rows[i]["pockets"][key].append(p)
            expected = archived[i]["t1p8_eccentricity"]
            if expected and key == "1.8":
                assert abs(rows[i]["pockets"][key][0]["eccentricity"]-float(expected)) < 1e-7
        # A threshold lacking a pocket at either registered endpoint has no onset-to-peak track.
        if labels[start].any() and labels[stop].any():
            results[key] = {scheme:track(labels, rows, spacing, (start,stop), align)
                            for scheme, align in (("tissue",True), ("camera",False))}
        else:
            results[key] = None
    section = plot(out, rows, masks["1.8"], signals, (start,stop), spacing)
    receipt = dict(embryo=EMBRYO, window=[start,stop], protocol_sha256=LOCK, producer_sha256=digest(Path(__file__)),
                   measurements_sha256=digest(table), spacing_zyx_um=spacing.tolist(), sections=section,
                   frames=rows, tracking=results)
    (out/"results.json").write_text(json.dumps(receipt, indent=2, allow_nan=False)+"\n")
    shutil.copyfile(protocol,out/"protocol.md")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=BASE / "blastocyst-e2-pocket-tracking-v1")
    run(parser.parse_args().out)
