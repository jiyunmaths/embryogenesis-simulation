"""Compare matched 4-of-8 and 8-of-8 continuations at declared ages."""

import argparse
import json
from math import isfinite
from pathlib import Path
from statistics import mean

from benchmarks import coupled_lead_confirmation as lead
from benchmarks.cavity_geometry_coverage_null import COVERAGE_RATIO, FACE_AREA_RATIO
from benchmarks.stage_response.benchmark import digest, read, write_new


MARKERS = {"epi": 1, "pre": -1, "unresolved": 0}
AREA_SCOPES = ("icm", "all")


def ratio(numerator, denominator):
    return numerator / denominator if numerator is not None and denominator else None


def marker_group(labels, indices):
    counts = {name: sum(labels[i] == label for i in indices) for name, label in MARKERS.items()}
    fractions = {name: ratio(count, len(indices)) for name, count in counts.items()}
    return dict(cells=len(indices), counts=counts, fractions=fractions)


def measure(row):
    """Count states within all ICM-classified cells, including unresolved cells."""
    n = row["n"]
    addresses, labels, classes = row["addresses"], row["labels"], row["cls"]
    faces = row.get("cav_face")
    inner = row.get("inner")
    if (len(set(addresses)) != n or any(len(values) != n for values in (addresses, labels, classes))
            or not set(labels) <= set(MARKERS.values()) or not set(classes) <= {"I", "T", "U"}):
        raise ValueError("Cell addresses, N/G labels and TE/ICM classes must align")
    if faces is not None and (len(faces) != n or any(not isfinite(face) or face < 0 for face in faces)):
        raise ValueError("Cavity face areas must align and be finite and nonnegative")
    if inner is not None and (len(inner) != n or not set(inner) <= {"0", "1"}):
        raise ValueError("Strict geometric inside indicators must align with cell addresses")
    water, cavity = row.get("water_pl"), row.get("body_volume_pl")
    if any(value is not None and (not isfinite(value) or value < 0) for value in (water, cavity)):
        raise ValueError("Reported water and cavity volumes must be finite and nonnegative")

    icm_indices = [i for i, cls in enumerate(classes) if cls == "I"]
    pre_indices = [i for i in icm_indices if labels[i] == MARKERS["pre"]]
    markers = marker_group(labels, icm_indices)
    geometric_inside = marker_group(labels, [i for i, inside in enumerate(inner) if inside == "1"]) if inner else None
    area = None
    if faces is not None:
        pre = sum(faces[i] for i in pre_indices)
        icm = sum(faces[i] for i in icm_indices)
        total = sum(faces)
        area = dict(pre_area_um2=pre, icm_face_area_um2=icm, all_face_area_um2=total,
                    pre_area_per_pre_cell_um2=ratio(pre, len(pre_indices)),
                    pre_coverage=dict(icm=ratio(pre, icm), all=ratio(pre, total)))
    return dict(cells=n, icm=len(icm_indices), marker_counts=markers["counts"], marker_fractions=markers["fractions"],
                geometric_inside=geometric_inside, cavity_faces=area, water_pl=water, body_volume_pl=cavity)


def marker_difference(full, half):
    return {name: half[name] - full[name] if half[name] is not None and full[name] is not None else None
            for name in MARKERS}


def compare(full, half):
    """Compare half minus full within one history at exactly the same age."""
    markers = marker_difference(full["marker_fractions"], half["marker_fractions"])
    inside = None
    if full["geometric_inside"] is not None and half["geometric_inside"] is not None:
        inside = marker_difference(full["geometric_inside"]["fractions"], half["geometric_inside"]["fractions"])

    area = None
    if full["cavity_faces"] is not None and half["cavity_faces"] is not None:
        control, smaller = full["cavity_faces"], half["cavity_faces"]
        coverage = {}
        for scope in AREA_SCOPES:
            baseline, actual = control["pre_coverage"][scope], smaller["pre_coverage"][scope]
            relative_coverage = ratio(actual, baseline)
            projected = baseline * COVERAGE_RATIO if baseline is not None else None
            coverage[scope] = dict(
                half_minus_full=(actual - baseline if baseline is not None and actual is not None else None),
                half_over_full=relative_coverage,
                relative_reduction=(1 - relative_coverage if relative_coverage is not None else None),
                geometry_null_projected_fraction=projected,
                half_minus_geometry_null=(actual - projected if actual is not None and projected is not None else None),
            )
        area = dict(coverage=coverage, pre_area_ratio=ratio(smaller["pre_area_um2"], control["pre_area_um2"]),
                    interface_area_ratio={scope: ratio(smaller[f"{scope}_face_area_um2"],
                                                       control[f"{scope}_face_area_um2"]) for scope in AREA_SCOPES},
                    area_per_pre_cell_ratio=ratio(smaller["pre_area_per_pre_cell_um2"],
                                                 control["pre_area_per_pre_cell_um2"]))
    return dict(half_minus_full_marker_fractions=markers, half_minus_full_geometric_inside_fractions=inside,
                cells_ratio=ratio(half["cells"], full["cells"]),
                icm_ratio=ratio(half["icm"], full["icm"]),
                pre_cell_ratio=ratio(half["marker_counts"]["pre"], full["marker_counts"]["pre"]), cavity=area)


def describe(values):
    data = [value for value in values if value is not None]
    return dict(histories=len(data), mean=mean(data) if data else None,
                min=min(data) if data else None, max=max(data) if data else None)


def summarize_age(pairs):
    contrasts = list(pairs.values())
    cavity = [contrast["cavity"] for contrast in contrasts if contrast["cavity"] is not None]
    coverage = {scope: {key: describe(arm["coverage"][scope][key] for arm in cavity) for key in (
        "half_minus_full", "half_over_full", "relative_reduction", "half_minus_geometry_null")}
                for scope in AREA_SCOPES}
    markers = {name: describe(contrast["half_minus_full_marker_fractions"][name] for contrast in contrasts)
               for name in MARKERS}
    geometric = [contrast["half_minus_full_geometric_inside_fractions"] for contrast in contrasts
                 if contrast["half_minus_full_geometric_inside_fractions"] is not None]
    inside = {name: describe(fractions[name] for fractions in geometric) for name in MARKERS}
    return dict(matched_histories=len(contrasts), half_minus_full_marker_fractions=markers,
                half_minus_full_geometric_inside_fractions=inside, coverage=coverage)


def load_arm(path, seed, arm, plan, registration_sha256):
    if not path.is_file():
        failure = path.with_suffix(".failure.json")
        if failure.is_file():
            return dict(state="failed", path=str(failure)), {}
        return dict(state="missing", path=str(path)), {}

    status = dict(path=str(path), sha256=digest(path))
    try:
        record = read(path)
        if (record["seed"], record["arm"], record["dt"], record["registration_sha256"]) != (
                seed, arm, plan["dt"], registration_sha256):
            raise ValueError("Arm provenance differs from the registered history, clock or arm")
        checks = record["checks"]
        ligand, water, flags = checks["ligand_residual"], checks["water_residual_pl"], checks["cavity_flags"]
        reached = record["reached"]
        status["checks"] = dict(ligand_residual=ligand if ligand is not None and isfinite(ligand) else None,
                                water_residual_pl=water if water is not None and isfinite(water) else None,
                                cavity_flags=flags)
        rows = record["rows"]
        times = [row["t"] for row in rows]
        if not times or any(not isfinite(t) for t in times) or times != sorted(set(times)) or times[-1] > plan["end"]:
            raise ValueError("Rows must be chronological and within the registered clock")
        measured = {row["t"]: measure(row) for row in rows if row["t"] in plan["ages"]}
    except (KeyError, ValueError, TypeError) as error:
        return dict(status, state="unqualified", reason=str(error)), {}

    missing = [age for age in plan["ages"] if age not in measured]
    problems = []
    if record.get("error") is not None or reached != plan["end"] or times[-1] != plan["end"]:
        problems.append("Arm did not complete the registered clock")
    if ligand is None or not 0 <= ligand <= lead.T["ligand"]:
        problems.append("Ligand budget exceeds the frozen tolerance or is missing")
    if water is None or not abs(water) <= lead.T["ledger"]:
        problems.append("Water budget exceeds the frozen tolerance or is missing")
    if flags or flags is None:
        problems.append("Cavity quality flags are present or missing")
    if problems:
        return dict(status, state="exploratory", reasons=problems, missing_ages=missing), measured
    return dict(status, state="partial" if missing else "qualified", missing_ages=missing), measured


def score(root):
    registration_path = root / "registration.json"
    registration = read(registration_path)
    plan = registration.get("inputs", registration)
    seeds, ages = plan["seeds"], plan["ages"]
    arms = tuple(plan.get("arm_order", ("control", "half")))
    if (not seeds or len(set(seeds)) != len(seeds) or not ages or ages != sorted(set(ages))
            or len(arms) != 2 or len(set(arms)) != 2 or plan["dt"] <= 0 or ages[-1] != plan["end"]):
        raise ValueError("Register distinct histories, full/half arms, a positive timestep, and ordered ages through end")
    if not all(digest(path) == wanted for path, wanted in plan.get("pins", {}).items()):
        raise ValueError("A registered source file has changed")
    registration_sha256 = digest(registration_path)

    histories = {}
    pairs = {age: {} for age in ages}
    exploratory = {age: {} for age in ages}
    for seed in seeds:
        root_seed = root / "runs" / str(seed)
        found = {arm: load_arm(root_seed / f"{arm}.json", int(seed), arm, plan, registration_sha256) for arm in arms}
        histories[str(seed)] = {arm: dict(status, ages=observations) for arm, (status, observations) in found.items()}
        control, smaller = (found[arm][1] for arm in arms)
        qualified = all(status["state"] in ("qualified", "partial") for status, _ in found.values())
        destination = pairs if qualified else exploratory
        for age in ages:
            if age in control and age in smaller:
                destination[age][str(seed)] = compare(control[age], smaller[age])

    by_age = {age: dict(summarize_age(matched), pairs=matched, exploratory_pairs=exploratory[age])
              for age, matched in pairs.items()}
    primary = by_age[plan["end"]]
    shifts = primary["half_minus_full_marker_fractions"]
    reduction = primary["coverage"]["icm"]["relative_reduction"]
    stability_margin = plan.get("stability_margin", 0.05)
    coverage_margin = plan.get("coverage_margin", 0.05)
    complete_markers = all(shifts[name]["histories"] == len(seeds) for name in MARKERS)
    stable = all(abs(x["mean"]) <= stability_margin for x in shifts.values()) if complete_markers else None
    close = (abs(reduction["mean"] - (1 - COVERAGE_RATIO)) <= coverage_margin
             if reduction["histories"] == len(seeds) else None)
    return dict(registration_sha256=registration_sha256, timestep=plan["dt"], arm_order=list(arms),
                primary=dict(age=plan["end"], stable_marker_proportions=stable, coverage_close_to_null=close,
                             stability_margin=stability_margin, coverage_margin=coverage_margin),
                planned_histories=len(seeds), all_pairs_at_all_ages=all(len(available) == len(seeds) for available in pairs.values()),
                assumption=dict(interface_area_ratio=FACE_AREA_RATIO, coverage_ratio=COVERAGE_RATIO,
                                relative_reduction=1 - COVERAGE_RATIO),
                histories=histories, same_age=by_age)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, help="Directory with the frozen plan and per-history runs")
    parser.add_argument("--out", type=Path, help="Write the JSON report to this path. Print to stdout if omitted.")
    args = parser.parse_args()
    result = score(args.root)
    if args.out is None:
        print(json.dumps(result, indent=2, sort_keys=True, allow_nan=False))
    else:
        write_new(args.out, result)


if __name__ == "__main__":
    main()
