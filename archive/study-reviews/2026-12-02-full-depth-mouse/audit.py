"""Reconstruct the twelve trajectory scores and remeasure the two endpoints and final frame."""

import argparse
import json
import tempfile
import zipfile
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.ndimage import center_of_mass
import tifffile

from benchmarks import blastocyst_full_depth_mouse as measurement


HERE = Path(__file__).resolve().parent
FACE_NAMES = ("z_min", "z_max", "y_min", "y_max", "x_min", "x_max")


def audit_scores(run):
    rows = run["rows"]
    assert [row["frame"] for row in rows] == list(range(34))
    assert [(row["segment"], row["local_index"]) for row in rows] == [
        (segment, index) for segment, n in ((1, 21), (2, 13)) for index in range(n)
    ]
    for row in rows:
        assert row["full"] == (max(row["face_voxels"]) == 0 and not row["missing_boundary"])
    for name, score in run["scores"].items():
        threshold, coverage, center = name.split("_")
        eccentricity = "ecc" if center == "filled" else "ecc_h"
        accepted = [r for r in rows if coverage == "all" or r["full"]]
        observations = [
            (r["frame"], r["pockets"][threshold]) for r in accepted
            if r["pockets"][threshold]["vol"] >= 1000
        ]
        count = sum(p["vol"] >= 2000 for _, p in observations)
        assert (score["frames"], score["n_ge_1pl"], score["n_ge_2pl"]) == (
            len(accepted), len(observations), count
        )
        if not observations:
            assert all(score[k] is None for k in ("first", "peak", "change", "passed"))
            continue
        first = observations[0]
        peak = max(observations, key=lambda pair: pair[1]["vol"])
        for key, (frame, pocket) in (("first", first), ("peak", peak)):
            assert score[key]["frame"] == frame
            assert score[key]["vol"] == pocket["vol"]
            assert score[key]["ecc"] == pocket[eccentricity]
        change = peak[1][eccentricity] - first[1][eccentricity]
        decision = change <= -0.10 and 0.15 <= peak[1][eccentricity] <= 0.55
        assert score["change"] == change
        assert score["passed"] == (decision if count >= 3 and peak[1]["vol"] >= 15000 else None)
    return {name: sum(row["face_voxels"][i] > 0 for row in rows) for i, name in enumerate(FACE_NAMES)}


def make_panel(axs, images, spacing, title):
    membrane, nuclear, tissue, cavity, _ = images
    target = cavity if cavity.any() else tissue
    indices = np.rint(center_of_mass(target)).astype(int)
    scales = [max(1., np.percentile(img[tissue], 98)) for img in (membrane, nuclear)]
    for axis, ax in enumerate(axs):
        view = tuple(indices[i] if axis == i else slice(None) for i in range(3))
        dy, dx = np.delete(spacing, axis)
        red = np.clip(membrane[view] / scales[0], 0, 1)
        blue = np.clip(nuclear[view] / scales[1], 0, 1)
        rgb = np.stack([red, np.zeros_like(red), blue], axis=-1)
        ny, nx = red.shape
        extent = (-dx / 2, (nx - .5) * dx, (ny - .5) * dy, -dy / 2)
        ax.imshow(rgb, extent=extent, interpolation="nearest")
        for mask, color in ((tissue, "white"), (cavity, "#35e5b0")):
            if mask[view].any() and not mask[view].all():
                ax.contour(np.arange(nx) * dx, np.arange(ny) * dy, mask[view], [.5],
                           colors=[color], linewidths=.7)
        ax.plot([3, 23], [5, 5], color="white", lw=2)
        ax.set_axis_off()
        ax.set_title(f"{title} · {('XY','XZ','YZ')[axis]}", fontsize=10)


def run_audit(data):
    run = json.loads((data / "score.json").read_text())
    assert run["protocol"] == measurement.digest(measurement.PROTOCOL)
    assert run["code_sha256"] == measurement.digest(Path(measurement.__file__))
    archive = data / "ext_data fig8.zip"
    assert run["source_md5"] == measurement.digest(archive, "md5")
    face_counts = audit_scores(run)
    primary = run["scores"]["3_all_filled"]
    selected = [(primary["first"]["frame"], "First detection"),
                (primary["peak"]["frame"], "Largest detection"), (33, "Final frame")]
    fig, axes = plt.subplots(3, 3, figsize=(9, 8.8), constrained_layout=True)
    with tempfile.TemporaryDirectory() as scratch, zipfile.ZipFile(archive) as source:
        for segment, meta in enumerate(run["metadata"], 1):
            path = measurement.extract(source, meta["member"], Path(scratch))
            data_array = tifffile.memmap(path)
            spacing = np.array(meta["spacing_zyx"])
            for line, (number, stage) in enumerate(selected):
                row = run["rows"][number]
                if row["segment"] != segment:
                    continue
                frame = data_array[row["local_index"]]
                measured, images = measurement.analyze(frame[:, 0], frame[:, 1], spacing)
                assert all(value == row[key] for key, value in measured.items())
                make_panel(axes[line], images, spacing, f"{stage} ({number})")
            del data_array
    fig.suptitle("Blastocyst cavity and tissue coverage in one mouse embryo", fontsize=15)
    fig.savefig(HERE / "cavity_coverage.png", dpi=140)
    plt.close(fig)
    output = {
        "source": "https://zenodo.org/records/7525851",
        "score_sha256": measurement.digest(data / "score.json"),
        "n_embryos": 1, "frames": len(run["rows"]),
        "reconstructed_score_configurations": len(run["scores"]),
        "frames_remeasured_from_tiffs": [number for number, _ in selected],
        "frames_touching_each_face": face_counts,
        "first_three_primary_volumes_um3": [r["pockets"]["3"]["vol"] for r in run["rows"][:3]],
        "scores": run["scores"],
    }
    (HERE / "audit.json").write_text(json.dumps(output, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=measurement.DATA)
    run_audit(parser.parse_args().data)
