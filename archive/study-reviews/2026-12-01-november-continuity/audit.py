"""Audit November burst provenance and axial coverage without modifying Stage 5 files."""
import argparse
import csv
from datetime import datetime
from functools import lru_cache
import hashlib
import json
from pathlib import Path
import xml.etree.ElementTree as ET

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import ndimage, signal
import tifffile

from benchmarks.blastocyst_september_screen import BLOCK, cortex_geometry_um, enclosed_cavities, preprocess_plane
from benchmarks.blastocyst_stage5_prediction import EXPECTED_NOV_BURSTS, NOVEMBER_EMBRYOS

HERE = Path(__file__).resolve().parent
ROOT = Path("/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-stage5-prediction-v1")
E4, E5 = "201123_e4", "201123_e5"
SUSPECTS = ("20201124_071533_05", "20201124_074533_03")


def timestamp(burst):
    return datetime.strptime(burst[:15], "%Y%m%d_%H%M%S")


def inventory(raw, embryos=NOVEMBER_EMBRYOS):
    rows = {}
    for embryo in embryos:
        paths = sorted((raw / embryo).glob("*__companion.ome"))
        if len(paths) != EXPECTED_NOV_BURSTS[embryo]:
            raise ValueError(f"Incomplete {embryo} companion inventory: {len(paths)}")
        for path in paths:
            burst = path.name.split("__")[0]
            companion = ET.parse(path).getroot()
            image = companion.find("{*}Image")
            pixels = image.find("{*}Pixels")
            dims = [int(pixels.get("Size" + a)) for a in "XYZC"]
            scale = [float(pixels.get("PhysicalSize" + a)) for a in "XYZ"]
            tif = path.with_name(burst + "__t0001_Channel_1.tif")
            with tifffile.TiffFile(tif) as f:
                embedded = ET.fromstring(f.pages[0].description)
                pages_ok = len(f.pages) == dims[2] and all(
                    page.shape == tuple(dims[1::-1]) and page.dtype == np.uint16 for page in f.pages)
                stack = np.stack([preprocess_plane(page.asarray()).astype(np.float32)
                                  for page in f.pages])
            lateral_max = max(float(stack[:, [0, -1], :].max()), float(stack[:, :, [0, -1]].max()))
            axial_max = float(stack[[0, -1]].max())
            dx, dy, dz = scale[0]*BLOCK, scale[1]*BLOCK, scale[2]
            volumes, mask = enclosed_cavities(stack, 1.8, dx*dy*dz)
            v = volumes[0] if volumes else 0.0
            ecc = None
            if v >= 1000:
                ctr, radius = cortex_geometry_um(stack, dx, dy, dz)
                if ctr is not None and radius > 0:
                    z, y, x = np.nonzero(mask)
                    offset = np.array([x.mean()*dx, y.mean()*dy, z.mean()*dz]) - ctr
                    ecc = float(np.linalg.norm(offset) / radius)
            raw_measurements = dict(vol=v, ecc=ecc, share=v/sum(volumes) if volumes else None,
                                    full=axial_max<=2)
            first = pixels.find("{*}TiffData[@FirstT='0']/{*}UUID")
            companion_link = embedded.find("{*}BinaryOnly").get("UUID")
            if first.text.strip() != embedded.get("UUID") or companion.get("UUID") != companion_link:
                raise ValueError(f"OME linkage failed at {burst}")
            if not pages_ok or dims != [1024, 1024, 41, 1] or burst in rows:
                raise ValueError(f"Invalid stack at {burst}")
            with tif.open("rb") as fp:
                digest = hashlib.file_digest(fp, "sha256").hexdigest()
            rows[burst] = dict(sha256=digest, deposited=embryo, position=image.get("Name"), dimensions=dims,
                               voxel_size_um=scale, lateral_face_max=lateral_max, stack_uuid=embedded.get("UUID"),
                               companion_uuid=companion_link, file=tif, raw_measurements=raw_measurements)
    return rows


def volume_texture(path):
    with tifffile.TiffFile(path) as f:
        small = np.stack([preprocess_plane(f.pages[z].asarray())[::2, ::2]
                          for z in range(0, len(f.pages), 2)]).astype(np.float32)
    # Remove broad illumination and emphasize membrane texture; both stacks
    # use identical detector coordinates and a single normalization per stack.
    texture = small - ndimage.gaussian_filter(small, (1.5, 3, 3))
    texture -= texture.mean()
    norm = np.linalg.norm(texture.ravel())
    if norm == 0:
        raise ValueError(f"No texture in {path.name}")
    return texture / norm, small[10]


def pair_correlation(a, c):
    cc = signal.correlate(a, c, mode="full", method="fft")
    z, y, x = np.array(a.shape) - 1
    near = cc[z-1:z+2, y-3:y+4, x-3:x+4]
    return float(cc[z, y, x]), float(near.max())


def audit_assignments(rows, out):
    series = {e: sorted(b for b, r in rows.items() if r["deposited"] == e and b not in SUSPECTS)
              for e in (E4, E5)}
    positions = {e: {rows[b]["position"] for b in refs} for e, refs in series.items()}
    volumes, planes = {}, {}
    for burst in sorted((*series[E4], *series[E5], *SUSPECTS)):
        volumes[burst], planes[burst] = volume_texture(rows[burst]["file"])

    @lru_cache(maxsize=None)
    def correlation(b, ref):
        return pair_correlation(volumes[b], volumes[ref])

    results = {}
    for b in sorted(volumes):
        matches = {}
        for embryo, refs in series.items():
            past = [r for r in refs if timestamp(r) < timestamp(b)]
            future = [r for r in refs if timestamp(r) > timestamp(b)]
            if not past or not future:
                break
            pair = [past[-1], future[0]]
            scores = [correlation(b, ref) for ref in pair]
            matches[embryo] = dict(refs=pair, correlations=scores,
                                   mean_fixed=float(np.mean([x[0] for x in scores])),
                                   mean_shifted=float(np.mean([x[1] for x in scores])))
        if len(matches) == 2:
            results[b] = dict(matches=matches, fixed=max(matches, key=lambda e: matches[e]["mean_fixed"]),
                              shifted=max(matches, key=lambda e: matches[e]["mean_shifted"]))
    switches = {}
    for b in SUSPECTS:
        evidence = results[b]
        phase = {e: int((timestamp(b) - timestamp(refs[0])).total_seconds()) % 1800
                 for e, refs in series.items()}
        evidence["seconds_mod_half_hour"] = phase
        if (positions[E5] == {rows[b]["position"]} and rows[b]["position"] not in positions[E4]
                and phase[E5] == 0 and phase[E4] != 0 and evidence["fixed"] == evidence["shifted"] == E5):
            switches[b] = E5
    cadence = {}
    for label, overrides in (("deposited", {}), ("audited", switches)):
        cadence[label] = {}
        for embryo in NOVEMBER_EMBRYOS:
            times = sorted(timestamp(b) for b, r in rows.items() if overrides.get(b, r["deposited"]) == embryo)
            cadence[label][embryo] = dict(n=len(times), intervals_s=[
                int((later-earlier).total_seconds()) for earlier, later in zip(times, times[1:])])
    controls = [b for b in results if b not in SUSPECTS]
    counts = {key: sum(results[b][key] == rows[b]["deposited"] for b in controls)
              for key in ("fixed", "shifted")}
    fig, axes = plt.subplots(2, 5, figsize=(12, 5.3), layout="constrained")
    for i, b in enumerate(SUSPECTS):
        r4 = results[b]["matches"][E4]["refs"]
        r5 = results[b]["matches"][E5]["refs"]
        for ax, ref, label in zip(axes[i], [*r4, b, *r5],
                                  ["e4 before", "e4 after", "Disputed", "e5 before", "e5 after"]):
            plane = planes[ref]
            ax.imshow(plane, cmap="gray", vmin=np.percentile(plane, 10), vmax=np.percentile(plane, 99))
            ax.set_title(label + "\n" + timestamp(ref).strftime("%H:%M:%S"))
            ax.set_axis_off()
    fig.savefig(out/"central_sections.png", dpi=150)
    plt.close(fig)
    return dict(reassignments=switches, cadence=cadence, matches=results, n_controls=len(controls),
                correct_controls=counts, inventory={b: {k:v for k,v in r.items() if k!="file"}
                                                    for b,r in rows.items()})


def evaluate(rows, transfers, coverage, target):
    embryos = {}
    dom = []
    for emb in NOVEMBER_EMBRYOS:
        assigned = sorted((r for r in rows if transfers.get(r["burst"], r["embryo"]) == emb),
                          key=lambda r: timestamp(r["burst"]))
        if not assigned:
            raise ValueError(f"No measurements for {emb}")
        origin = timestamp(assigned[0]["burst"])
        eligible = [r for r in assigned if coverage == "all" or r[coverage]]
        measured = [r for r in eligible if r["vol"]>=1000 and r["ecc"] is not None]
        big = [r for r in eligible if r["vol"]>=2000]
        dom.extend(r["share"] >= target["single_cavity_dominance_share_floor"] for r in big)
        first = measured[0] if measured else None
        peak = max(eligible, key=lambda r:r["vol"]) if eligible else None
        shift = peak["ecc"]-first["ecc"] if first and peak["ecc"] is not None else None
        def event(r):
            if r is None:
                return None
            return dict(burst=r["burst"], h=(timestamp(r["burst"])-origin).total_seconds()/3600,
                        um3=r["vol"], eccentricity=r["ecc"], axially_untruncated=r["full"])
        qualifies = bool(peak and peak["vol"]>=target["min_peak_um3_for_migration_score"] and
                         len(big)>=target["min_enclosed_bursts_for_migration_score"] and shift is not None)
        lo, hi = target["predicted_peak_eccentricity_interval"]
        passed = (shift<=target["predicted_peak_minus_onset_eccentricity_max"] and lo<=peak["ecc"]<=hi) if qualifies else None
        on_lo, on_hi = target["predicted_onset_eccentricity_interval"]
        embryos[emb] = dict(assigned=len(assigned), retained=len(eligible), n_ge_2k=len(big),
                            onset=event(first), peak=event(peak), shift=shift,
                            onset_passed=(on_lo<=first["ecc"]<=on_hi) if first else None, migration_passed=passed)
    return dict(embryos=embryos, dominance_n=sum(dom), dominance_total=len(dom),
                dominance_passed=sum(dom)/len(dom)>=target["predicted_dominant_burst_fraction_min"] if dom else None)


def main(root, out):
    out.mkdir(parents=True, exist_ok=True)
    lock_path = root/"locked_predictions.json"
    receipt = json.loads((root/"evaluation/prediction_lock_receipt.json").read_text())
    if hashlib.sha256(lock_path.read_bytes()).hexdigest() != receipt["locked_predictions_sha256"]:
        raise ValueError("Prediction lock differs from receipt")
    target = json.loads(lock_path.read_text())["predictions"]["november_lightsheet_holdout"]
    rows = inventory(root/"evaluation_raw/november_lightsheet")
    audit = audit_assignments(rows, out)
    (out/"assignment.json").write_text(json.dumps(audit, indent=2)+"\n")
    print("Assignments",audit["reassignments"], "controls",audit["correct_controls"],audit["n_controls"],flush=True)
    score_measurements(root, out, audit, target, receipt)


def score_measurements(root, out, audit, target, receipt):
    rows = audit["inventory"]
    eval_dir = root/"evaluation"
    with (eval_dir/"november_measurements.csv").open() as f:
        data = list(csv.DictReader(f))
    if len(data)!=len(rows) or {r["burst"] for r in data}!=set(rows):
        raise ValueError("Incomplete November measurements")
    for r in data:
        if r["sha256"] != rows[r["burst"]]["sha256"]:
            raise ValueError(f"Stack checksum differs from measurements for {r['burst']}")
        if r["embryo"] != rows[r["burst"]]["deposited"]:
            raise ValueError("Folder assignment differs from deposited scoring")
        r["full"] = float(r["first_z_bright_um2"])==0 and float(r["last_z_bright_um2"])==0
        r["six_faces"] = r["full"] and rows[r["burst"]]["lateral_face_max"] <= 2.0
        if str(r["full"]) != r["axially_untruncated"]:
            raise ValueError("Saved coverage flag differs from measurements")
        r.update(vol=float(r["t1p8_largest_um3"]), ecc=float(r["t1p8_eccentricity"]) if r["t1p8_eccentricity"] else None,
                 share=float(r["t1p8_largest_share"]) if r["t1p8_largest_share"] else None)
        for key, recomputed in rows[r["burst"]]["raw_measurements"].items():
            saved = r[key]
            if recomputed is None or saved is None:
                equal = recomputed is saved
            else:
                equal = np.isclose(recomputed, saved, rtol=1e-12, atol=1e-12)
            if not equal:
                raise ValueError(f"Raw {key} differs in {r['burst']}: {recomputed} versus {saved}")
    scores = {assignment+"_"+coverage:evaluate(data, mapping, coverage, target)
              for assignment,mapping in (("deposited",{}),("audited",audit["reassignments"]))
              for coverage in ("all","full","six_faces")}
    locked = json.loads((eval_dir/"score_summary.json").read_text())["november_lightsheet_evaluation"]
    primary = scores["deposited_all"]
    ls = locked["scoring"]
    for k,v in primary["embryos"].items():
        l = locked["embryos"][k]
        assert v["shift"] == l["peak_minus_onset_eccentricity"]
        assert (v["migration_passed"] is not None) == (k in ls["migration_evaluable_embryos"])
        assert (v["migration_passed"] is True) == (k in ls["migration_passed_embryos"])
        assert (v["onset_passed"] is not None) == (k in ls["onset_evaluable_embryos"])
        assert (v["onset_passed"] is True) == (k in ls["onset_in_predicted_interval"])
    assert primary["dominance_total"] == ls["n_enclosed_bursts_ge_2000_um3"]
    if primary["dominance_total"]:
        assert primary["dominance_n"]/primary["dominance_total"] == ls["observed_dominant_burst_fraction"]
    output = dict(lock_sha256=receipt["locked_predictions_sha256"], locked_score_reproduced=True, raw_stacks_verified=len(rows),
                  inputs={f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in
                          (eval_dir/"score_summary.json",eval_dir/"november_measurements.csv",HERE/"protocol.md")},
                  scores=scores)
    (out/"coverage_scores.json").write_text(json.dumps(output, indent=2)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--study", type=Path, default=ROOT)
    parser.add_argument("--out", type=Path, default=HERE)
    a = parser.parse_args()
    main(a.study,a.out)
