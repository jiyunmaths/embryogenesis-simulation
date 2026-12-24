"""Reconstruct the tracking decisions and re-count the crossover using coordinate intersections."""
import argparse
import json
from pathlib import Path
import shutil

import numpy as np
import tifffile

from track import BASE, EMBRYO, STAGE5, HERE, digest, matching, preprocess_plane, ranked_components


def check_synthetic_links():
    early = np.zeros((8, 8, 14), np.uint8)
    early[2:5, 2:5, 1:4] = 1
    early[2:4, 2:4, 8:10] = 2
    late = np.zeros_like(early)
    late[3:5, 2:4, 1:3] = 2
    late[3:6, 2:5, 8:11] = 1
    step = np.array([1, 0, 0])
    pairs = matching(early, late, step, np.ones(3))["pairs"]
    assert {(p["i"], p["j"]) for p in pairs if p["unique"]} == {(1, 2), (2, 1)}

    # An overlapping third-party component must prevent a unique identity call.
    merged = (early > 0).astype(np.uint8)
    merged[2:4, 2:4, 4:8] = 1
    pairs = matching(early, merged, step*0, np.ones(3))["pairs"]
    assert len(pairs) == 2 and all(p["qualifies"] and not p["unique"] for p in pairs)

    # A voxel pushed through the image face must never reappear on the other side.
    early.fill(0)
    late.fill(0)
    early[-1, 0, 0] = late[0, 0, 0] = 1
    assert matching(early, late, step, np.ones(3))["pairs"][0]["intersection"] == 0


def verify_links(result):
    totals = 0
    for setting in result["tracking"].values():
        if setting is None:
            continue
        for analysis in setting.values():
            for edge in analysis["edges"] + analysis["gap_checks"]:
                matches = set()
                for pair in edge["pairs"]:
                    both = pair["intersection"]
                    small = min(pair["prev_vox"], pair["next_vox"])
                    union = pair["prev_vox"] + pair["next_vox"] - both
                    accepted = 10*both >= 3*small and 10*both >= union
                    assert pair["qualifies"] == accepted
                    if accepted:
                        matches.add((pair["i"], pair["j"]))
                    totals += 1
                for pair in edge["pairs"]:
                    i, j = pair["i"], pair["j"]
                    expected = (i, j) in matches and sum(a==i or b==j for a,b in matches) == 1
                    assert pair["unique"] == expected
    return totals


def independent_overlap(result, frame, spacing, raw):
    p, q = result["frames"][frame:frame+2]
    ranks = []
    for row in (p,q):
        index = row.get("index", 1)
        data = STAGE5 / "evaluation_raw/november_lightsheet" / EMBRYO if index == 1 else raw
        filename = f"{row['burst']}__t{index:04d}_Channel_1.tif"
        with tifffile.TiffFile(data/filename) as tif:
            signal = np.stack([preprocess_plane(page.asarray()).astype("float32") for page in tif.pages])
        ranks.append(ranked_components(signal, 1.8, spacing.prod()))
    shift = np.rint((np.array(q["tissue_center_um"])-p["tissue_center_um"])/spacing).astype(int)
    for pair in result["tracking"]["1.8"]["tissue"]["edges"][frame]["pairs"]:
        early = np.argwhere(ranks[0]==pair["i"]) + shift
        late = np.argwhere(ranks[1]==pair["j"])
        old = set(map(tuple, early))
        assert len(old.intersection(map(tuple,late))) == pair["intersection"]


def main(out):
    check_synthetic_links()
    primary = json.loads((out/"results.json").read_text())
    supplement = json.loads((out/"within_burst.json").read_text())
    assert primary["protocol_sha256"] == digest(HERE/"protocol.md")
    assert primary["producer_sha256"] == digest(HERE/"track.py")
    assert supplement["registration"] == digest(HERE/"within_burst_protocol.md")
    assert supplement["primary_sha256"] == digest(out/"results.json")
    assert supplement["producer"] == digest(HERE/"within_burst.py")
    rows = primary["frames"]
    n = sum(verify_links(r) for r in (primary,supplement))
    recounted = {}
    for name, result in (("half_hour", primary), ("within_burst", supplement)):
        edges = result["tracking"]["1.8"]["tissue"]["edges"]
        # Infer changes of leader directly from distinct mutually unique matches.
        swaps = [i for i, edge in enumerate(edges)
                 if any(p["unique"] and p["i"] == 1 and p["j"] > 1 for p in edge["pairs"])
                 and any(p["unique"] and p["i"] > 1 and p["j"] == 1 for p in edge["pairs"])]
        first, last = result.get("window", (0, len(result["frames"])-1))
        swaps = [i for i in swaps if first <= i < last]
        assert swaps == result["tracking"]["1.8"]["tissue"]["rank_swaps"]
        recounted[name] = []
        for frame in swaps:
            independent_overlap(result, frame, np.array(primary["spacing_zyx_um"]), out/"raw")
            recounted[name].append([r["clock"] for r in result["frames"][frame:frame+2]])
    first,last = primary["window"]
    old = json.loads((HERE.parent/"2026-12-02-cavity-observability/results.json").read_text())
    pocket = lambda frame: rows[frame]["pockets"]["1.8"][0]["radial"]
    for k, measurement in (("q01","inner_R"),("q99","outer_R")):
        change = pocket(last)[measurement]-pocket(first)[measurement]
        assert abs(change-old["trajectories"][EMBRYO]["edges"]["change"][k])<1e-9
    for name in ("results.json", "within_burst.json", "pocket_sections.png"):
        shutil.copyfile(out/name, HERE/name)
    for name in ("within_burst_protocol.md",):
        shutil.copyfile(HERE/name,out/name)
    receipt = dict(synthetic_controls=["rank exchange after translation", "ambiguous merger", "nonwrapping image edge"],
                   verified_overlap_decisions=n, coordinate_intersections_recounted_at=recounted,
                   earlier_endpoint_edges_reproduced=2, artifacts={name:digest(HERE/name) for name in
                   ("results.json","within_burst.json","protocol.md","within_burst_protocol.md","track.py","within_burst.py","fetch.py","verify.py")})
    (HERE/"audit.json").write_text(json.dumps(receipt,indent=2)+"\n")
    print(json.dumps(receipt,indent=2))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,default=BASE/"blastocyst-e2-pocket-tracking-v1")
    main(p.parse_args().out)
