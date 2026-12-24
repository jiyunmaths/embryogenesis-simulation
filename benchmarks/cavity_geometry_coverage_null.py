"""Scale cavity-facing marker area from registered untreated 128-cell endpoints."""

import argparse
import json
from math import isfinite
from pathlib import Path
from statistics import geometric_mean, mean

from benchmarks import coupled_lead_confirmation as lead
from benchmarks import late_fgf4_half_dose as late
from benchmarks.stage_response.benchmark import digest, read, write_new


BLASTOMERE_RATIO = 4 / 8
FACE_AREA_RATIO = BLASTOMERE_RATIO ** (2 / 3)
COVERAGE_RATIO = BLASTOMERE_RATIO / FACE_AREA_RATIO


def geometry(row):
    """Measure contact against the cavity, using every endpoint cell."""
    n = row["n"]
    labels, classes, faces = row["labels"], row["cls"], row["cav_face"]
    if len(row["addresses"]) != n or len(set(row["addresses"])) != n or any(
            len(values) != n for values in (labels, classes, faces)):
        raise ValueError("Cell addresses, marker states and cavity faces must align")
    if (not set(labels) <= {-1, 0, 1} or not set(classes) <= {"T", "U", "I"}
            or any(not isfinite(face) or face < 0 for face in faces)):
        raise ValueError("Invalid marker state, cell class or cavity face area")

    total_area = sum(faces)
    icm_area = sum(face for cls, face in zip(classes, faces, strict=True) if cls == "I")
    gata6_area = sum(face for label, face in zip(labels, faces, strict=True) if label == -1)
    pre_faces = [face for label, cls, face in zip(labels, classes, faces, strict=True)
                 if label == -1 and cls == "I"]
    if not pre_faces or icm_area <= 0:
        raise ValueError("An endpoint must contain GATA6-high ICM cells and a cavity-facing ICM")
    pre_area = sum(pre_faces)
    return dict(cells=n, gata6_high_icm=len(pre_faces), gata6_high_icm_touching_cavity=sum(face > 0 for face in pre_faces),
                all_cavity_face_um2=total_area, icm_cavity_face_um2=icm_area, pre_cavity_face_um2=pre_area,
                pre_realized_mean_area_per_cell_um2=mean(pre_faces),
                pre_fraction_all_faces=pre_area / total_area, pre_fraction_icm_faces=pre_area / icm_area,
                all_gata6_high_fraction_all_faces=gata6_area / total_area)


def project(reference):
    """Halve the PrE cell count and preserve its observed mean face area per cell."""
    all_faces = FACE_AREA_RATIO * reference["all_cavity_face_um2"]
    icm_faces = FACE_AREA_RATIO * reference["icm_cavity_face_um2"]
    pre_faces = BLASTOMERE_RATIO * reference["pre_cavity_face_um2"]
    return dict(cells=BLASTOMERE_RATIO * reference["cells"],
                gata6_high_icm_expected=BLASTOMERE_RATIO * reference["gata6_high_icm"],
                all_cavity_face_um2=all_faces, icm_cavity_face_um2=icm_faces, pre_cavity_face_um2=pre_faces,
                pre_fraction_all_faces=pre_faces / all_faces, pre_fraction_icm_faces=pre_faces / icm_faces)


def summarize(histories, arm):
    rows = [history[arm] for history in histories.values()]
    numerator = sum(row["pre_cavity_face_um2"] for row in rows)
    result = {}
    for name in ("all", "icm"):
        fractions = [row[f"pre_fraction_{name}_faces"] for row in rows]
        result[name] = dict(history_mean=mean(fractions), history_geometric_mean=geometric_mean(fractions)
                            if all(fractions) else 0.0, history_range=[min(fractions), max(fractions)],
                            pooled_area_fraction=numerator / sum(row[f"{name}_cavity_face_um2"] for row in rows))
    return result


def run(source):
    registration_path = source / "registration.json"
    summary_path = source / "summary.json"
    registration, summary = read(registration_path), read(summary_path)
    inputs = registration["inputs"]
    seeds = tuple(map(str, late.SEEDS))
    if (registration["study"] != late.OUT.name or inputs["dt"] != late.STEP or inputs["end"] != late.END
            or inputs["arms"]["control"] != 1.0 or set(inputs["references"]) != set(seeds)
            or set(summary["histories"]) != set(seeds) or summary["finished"] != len(seeds)
            or summary["planned"] != len(seeds)):
        raise ValueError("A complete registered native-dose cohort is required")
    if not all(digest(path) == expected for path, expected in inputs["pins"].items()):
        raise ValueError("The hash of a registered late-dose input has changed")

    registration_hash = digest(registration_path)
    histories = {}
    for seed in seeds:
        path = source / "runs" / seed / "control.json"
        source_hash = digest(path)
        if source_hash != summary["histories"][seed]["arm_sha256"]["control"]:
            raise ValueError(f"The control hash differs from the completed study for {seed}")
        record = read(path)
        ref = inputs["references"][seed]
        if (record["seed"] != int(seed) or record["arm"] != "control" or record["reached"] != late.END
                or record["registration_sha256"] != registration_hash or record["checkpoint_sha256"] != ref["sha256"]
                or record["backend"] != ref["backend"]
                or record["dose"] != late.dose_summary(record["dose_steps"], 1.0)):
            raise ValueError(f"Control provenance or untreated dose is invalid for {seed}")
        checks = record["checks"]
        if (not 0 <= checks["ligand_residual"] <= lead.T["ligand"]
                or not abs(checks["water_residual_pl"]) <= lead.T["ledger"] or checks["cavity_flags"]):
            raise ValueError(f"Control budgets or cavity checks failed for {seed}")
        endpoint = record["rows"][-1]
        if (endpoint["t"], endpoint["n"]) != (late.END, 128):
            raise ValueError(f"Expected the fixed 128-cell endpoint for {seed}")
        full = geometry(endpoint)
        histories[seed] = dict(control_path=str(path), control_sha256=source_hash, full_realized=full,
                               half_similarity_projection=project(full))

    return dict(assay="geometry-only similarity null", clock=dict(t=late.END, dt=late.STEP),
                assumptions=dict(cell_number_ratio=BLASTOMERE_RATIO, pre_cell_number_ratio=BLASTOMERE_RATIO,
                                 fixed_mean_pre_face_area_per_cell=True, cavity_face_area_ratio=FACE_AREA_RATIO,
                                 icm_face_area_ratio=FACE_AREA_RATIO, relative_coverage_capacity=COVERAGE_RATIO),
                provenance=dict(registration_sha256=registration_hash, summary_sha256=digest(summary_path)),
                histories=histories, full_realized=summarize(histories, "full_realized"),
                half_similarity_projection=summarize(histories, "half_similarity_projection"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=late.OUT, help="Registered live late-dose study directory")
    parser.add_argument("--out", type=Path, help="Write JSON to this path. Print to stdout if omitted.")
    args = parser.parse_args()
    result = run(args.source)
    if args.out is None:
        print(json.dumps(result, indent=2, sort_keys=True, allow_nan=False))
    else:
        write_new(args.out, result)


if __name__ == "__main__":
    main()
