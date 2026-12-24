"""Inspect the segmentation gap and narrow the observed time of the leader reversal."""

from datetime import datetime, timedelta
import json
from pathlib import Path
import xml.etree.ElementTree as ET

import numpy as np
from scipy import ndimage as ndi
import tifffile

from fetch import BURSTS, ROOT, check
from track import (
    BLOCK, EMBRYO, HERE, STAGE5, THRESHOLDS, cortex_geometry_um, digest,
    matching, preprocess_plane, ranked_components, track,
)

SUPPLEMENT = "23c6edeafd9270faa05ca2937192b750ac8d489dcca7670407c9058e4a8b0ba9"


def shift_between(centers, i, j, spacing):
    return np.rint((np.asarray(centers[j]) - centers[i])/spacing).astype(int)


def gap_readout(signal, masks, centers, row, before, after, spacing):
    mapped = []
    for i in (before, after):
        shift = shift_between(centers, i, row, spacing)
        mapped.append(ndi.shift((masks[i] == 1).astype(np.uint8), shift, order=0,
                                mode="constant", cval=0, prefilter=False).astype(bool))
    target = mapped[0] & mapped[1]
    if not np.any(target):
        raise ValueError("Empty interpolated site")
    components, _ = ndi.label(signal < 1.8, structure=np.ones((3,3,3),bool))
    borders = [np.unique(np.take(components, k, axis=axis))
               for axis in range(3) for k in (0,-1)]
    at_border = set(np.concatenate(borders).tolist()) - {0}
    ids, counts = np.unique(components[target], return_counts=True)
    n = int(target.sum())
    opened = [(int(i),int(c)) for i,c in zip(ids,counts) if i in at_border]
    largest = max(opened, key=lambda item:item[1])[0] if opened else None
    faces = [name for name, ids in zip(("z−","z+","y−","y+","x−","x+"),borders) if largest in ids]
    return dict(site_voxels=n, dark_fraction=float((signal[target]<1.8).mean()),
                exterior_fraction=sum(c for _,c in opened)/n, exterior_faces=faces,
                exterior_component_volume_pL=float((components==largest).sum()*spacing.prod()/1000) if largest else 0)


def main():
    assert digest(HERE/"within_burst_protocol.md") == SUPPLEMENT
    out = ROOT.parent
    primary = json.loads((out/"results.json").read_text())
    assert primary["producer_sha256"] == digest(HERE/"track.py")
    first, last = primary["window"]
    spacing = np.array(primary["spacing_zyx_um"])
    base = STAGE5/"evaluation_raw/november_lightsheet"/EMBRYO
    rows, masks, gap_images = [], {str(t):[] for t in THRESHOLDS}, {}
    for ref in primary["frames"][first:last+1]:
        burst = ref["burst"]
        pixels = ET.parse(base/(burst+"__companion.ome")).find(".//{*}Pixels")
        assert int(pixels.get("SizeT"))==31 and pixels.get("TimeIncrementUnit")=="s"
        for idx in ([1,16,31] if burst in BURSTS else [1]):
            path = (base if idx==1 else ROOT) / (burst+f"__t{idx:04d}_Channel_1.tif")
            if idx > 1:
                check(path, burst, idx)
            elif digest(path)!=ref["sha256"]:
                raise ValueError(f"Source changed {path}")
            stamp = datetime.strptime(burst[:15],"%Y%m%d_%H%M%S")
            stamp += timedelta(seconds=float(pixels.get("TimeIncrement"))*(idx-1))
            key = stamp.strftime("%H:%M:%S")
            with tifffile.TiffFile(path) as tf:
                signal = np.stack([preprocess_plane(p.asarray()).astype("float32") for p in tf.pages])
            center, radius = cortex_geometry_um(signal, *spacing[::-1])
            if burst == BURSTS[0]:
                gap_images[key] = signal
            row = dict(clock=key, burst=burst, index=idx, sha256=digest(path), tissue_center_um=center[::-1].tolist(),
                       radius=radius, volumes_pL={})
            for t in THRESHOLDS:
                label = ranked_components(signal, t, spacing.prod())
                sizes = (np.bincount(label.ravel())[1:] * spacing.prod()/1000).tolist()
                if idx==1:
                    np.testing.assert_allclose(sizes,[p["volume_pL"] for p in ref["pockets"][str(t)]])
                masks[str(t)].append(label)
                row["volumes_pL"][str(t)] = sizes
            rows.append(row)
    clock = [r["clock"] for r in rows]
    centers = [r["tissue_center_um"] for r in rows]
    before, after = map(clock.index, ("06:05:13","07:05:13"))
    gap, supplemental_paths = {}, {}
    for key, image in gap_images.items():
        j=clock.index(key)
        gap[key] = gap_readout(image, masks["1.8"], centers, j, before, after, spacing)
        supplemental_paths[key] = {}
        for threshold, labels in masks.items():
            links = []
            for a,b in ((before,j),(j,after)):
                links.append(matching(labels[a],labels[b],shift_between(centers,a,b,spacing),spacing))
            supplemental_paths[key][threshold] = links
    tracks = {t:{s:track(ms, rows, spacing, (0,len(rows)-1), aligned)
                 for s,aligned in (("tissue",True),("camera",False))} for t,ms in masks.items()}
    result = dict(registration=SUPPLEMENT, primary_sha256=digest(out/"results.json"),
                  producer=digest(Path(__file__)), frames=rows, gap=gap, links_through_gap=supplemental_paths,
                  tracking=tracks)
    (out/"within_burst.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
