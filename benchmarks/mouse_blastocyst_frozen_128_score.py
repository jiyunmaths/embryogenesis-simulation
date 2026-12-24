"""Audit the frozen 128-cell extension and score coverage and marker inheritance."""

import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from benchmarks import mouse_blastocyst_fresh_erk_score as fresh


SEEDS = (1401, 1402)
END, PREVIOUS_END, FIRST_128, WINDOW = 25.625, 20., 24.625, 1.
LABEL_NAMES = {1: "nanog_high", -1: "gata6_high", 0: "unresolved"}


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def registration_for_extension(root, previous):
    original = json.loads((previous / "registration.json").read_text())
    expected = dict(original, end=END, parameters=dict(original["parameters"], end=END))
    if (tuple(original["seeds"]) != SEEDS or tuple(original["branches"]) != fresh.BRANCHES
            or original["dt"] != .125 or original["end"] != PREVIOUS_END
            or original["branch_time"] != fresh.INNER_ORIGIN):
        raise ValueError("The previous study is not the registered two-history frozen cohort")
    if digest(previous / "source_manifest.json") != original["source_manifest_sha256"]:
        raise ValueError("The original frozen source manifest changed")
    extension = json.loads((root / "registration.json").read_text())
    for key, name in (("parent_registration_sha256", "registration.json"),
                      ("parent_summary_sha256", "summary.json")):
        if key in extension and digest(previous / name) != extension[key]:
            raise ValueError(f"The original {name} changed after extension registration")
    for key in ("seeds", "branches", "dt", "branch_time", "exposure_time",
                "hybrid_options", "source_manifest_sha256", "end"):
        if extension.get(key, expected[key]) != expected[key]:
            raise ValueError(f"The extension changes frozen registration field {key}")
    if extension.get("parameters", expected["parameters"]) != expected["parameters"]:
        raise ValueError("The extension changes a registered model parameter")
    for seed, checkpoint_hash in extension.get("checkpoint_sha256", {}).items():
        if digest(previous / f"{seed}-zygote-t{fresh.INNER_ORIGIN:g}.pkl") != checkpoint_hash:
            raise ValueError(f"The registered checkpoint changed for history {seed}")
    return original, dict(expected, protocol_sha256=extension["protocol_sha256"])


def validate_extension(run, checkpoint_hash):
    if run.get("checkpoint_sha256") != checkpoint_hash:
        raise ValueError("The extension did not use the saved 32-cell checkpoint")
    if not run.get("dense_sha256"):
        raise ValueError("Missing dense-ligand provenance")
    if run["hydraulic_status"]:
        raise ValueError("Hydraulic status exceeds the registered qualification gate")
    ledger = run["water_ledger"]
    tolerance = 1e-5 * (abs(ledger["influx"]) + abs(ledger["efflux"])) + 1e-9
    errors = [run["geometry_error"], run["ligand_error"], ledger["residual_abs"]]
    if (not all(np.isfinite(x) and x >= 0 for x in errors) or
            not (errors[0] < 1e-9 and errors[1] < 1e-7 and errors[2] <= tolerance)):
        raise ValueError("Registered volume, ligand or water budget tolerance failed")
    frames = run["frames"]
    full = [frame for frame in frames if len(frame["addresses"]) == 128]
    if not full or full[0]["t"] != FIRST_128 or len(frames[-1]["addresses"]) != 128:
        raise ValueError("Expected first saved 128-cell frame at 24.625 and 128 cells at endpoint")
    for frame in frames:
        n = len(frame["addresses"])
        g = frame["geometry"]
        if n > 128 or not (np.isfinite(g["water_pl"]) and g["water_pl"] >= 0
                          and np.isfinite(g["share"]) and 0 <= g["share"] <= 1 + 1e-12):
            raise ValueError(f"Invalid geometry measurement at time {frame['t']}")
        if frame["t"] > fresh.INNER_ORIGIN:
            if not (0 <= g["largest_inside"] <= g["strict_inside"] <= n
                    and np.isfinite(g["cavity_open"]) and 0 <= g["cavity_open"] <= 1
                    and g["crossing"] >= 0):
                raise ValueError(f"Invalid inside, exposure or crossing measurement at {frame['t']}")


def prefix_drift(old, run):
    prior = old["frames"]
    replayed = [f for f in run["frames"] if f["t"] <= PREVIOUS_END]
    if old["checkpoint_sha256"] != run["checkpoint_sha256"] or (
            [f for f in prior if f["t"] <= fresh.INNER_ORIGIN] !=
            [f for f in replayed if f["t"] <= fresh.INNER_ORIGIN]):
        raise ValueError("Saved and replayed 32-cell prefixes or checkpoint hashes differ")
    if ([(f["t"], f["addresses"]) for f in prior] !=
            [(f["t"], f["addresses"]) for f in replayed]):
        raise ValueError("The replay through time 20 changed the saved schedule or lineage addresses")

    def compare(pairs):
        records = {"frames": len(pairs), "cell_observations": sum(len(a["addresses"]) for a, _ in pairs)}
        for key in ("labels", "inner", "icm"):
            mismatches = sum(int(np.count_nonzero(np.asarray(a[key]) != b[key])) for a, b in pairs)
            records[f"{key}_mismatch"] = mismatches
            records[f"{key}_mismatch_fraction"] = mismatches / records["cell_observations"]
        for key in ("markers", "raw"):
            records[f"{key}_max_absolute_difference"] = max(
                float(np.max(np.abs(np.asarray(a[key], float) - b[key]))) for a, b in pairs)
        records["water_pl_max_absolute_difference"] = max(
            abs(a["geometry"]["water_pl"] - b["geometry"]["water_pl"]) for a, b in pairs)
        records["exact_saved_frames"] = all(a == b for a, b in pairs)
        return records

    pairs = list(zip(prior, replayed, strict=True))
    return dict(through_t20=compare(pairs), at_t20=compare(pairs[-1:]))


def families_at(frame, founders):
    families = {a: [] for a in founders}
    for address, inside in zip(frame["addresses"], frame["inner"], strict=True):
        family = families.get(address[:5])
        if family is not None:
            family.append(inside)
    if any(not descendants for descendants in families.values()):
        raise ValueError(f"An original inner lineage disappeared at time {frame['t']}")
    return families


def milestones(frames):
    reference = {name: next(f for f in frames if f["t"] == time)
                 for name, time in (("t20", PREVIOUS_END), ("first_128", FIRST_128), ("endpoint", END))}
    for volume in (400, 448):
        # Discrete saved crossings, with the achieved volume retained in the score.
        reference[f"first_at_or_above_{volume}_pl"] = next(
            (f for f in frames if f["geometry"]["water_pl"] >= volume), None)
    return reference


def coverage(frames, founders, reference):
    late_windows = {"from_t20_through_endpoint": PREVIOUS_END, "at_128_cells": FIRST_128}
    first_exterior, first_without_inside = {}, {}
    continuous = {name: set(founders) for name in late_windows}
    records = {}
    milestone_at = {}
    for name, frame in reference.items():
        if frame is not None:
            milestone_at.setdefault(frame["t"], []).append(name)
        else:
            records[name] = None
    for frame in frames:
        t = frame["t"]
        if t < fresh.INNER_ORIGIN:
            continue
        counts = {a: (sum(family), len(family)) for a, family in families_at(frame, founders).items()}
        for a, (covered, n) in counts.items():
            if not covered:
                first_without_inside.setdefault(a, t)
            if covered != n:
                first_exterior.setdefault(a, t)
                for window, start in late_windows.items():
                    if t >= start:
                        continuous[window].discard(a)
        for name in milestone_at.get(t, []):
            records[name] = dict(
                n=len(frame["addresses"]), t=t, geometry=frame["geometry"],
                inside_descendants=sum(covered for covered, _ in counts.values()),
                living_descendants=sum(n for _, n in counts.values()),
                family_counts={a: dict(inside=covered, total=n) for a, (covered, n) in counts.items()},
                fully_covered_families=[a for a, (covered, n) in counts.items() if covered == n],
                families_with_inside_descendants=[a for a, (covered, _) in counts.items() if covered],
                continuously_covered_since_32_cells=sorted(set(founders) - first_exterior.keys()))
    return dict(founders=founders, milestones=records, first_sampled_exposure=first_exterior,
                first_sampled_loss_of_all_inside_descendants=first_without_inside,
                continuously_covered_in_late_windows={k: sorted(v) for k, v in continuous.items()})


def cavity_window(frames, start):
    window = [f["geometry"] for f in frames if f["t"] >= start]
    body = [g["cavity_open"] for g in window if g.get("cavity_depth") is not None]
    return dict(samples=len(window), start_t=start,
                min_dominant_share=min(g["share"] for g in window),
                dominant_every_sample=all(g["water_pl"] > 0 and g["share"] >= fresh.MIN_CAVITY_SHARE
                                          for g in window),
                samples_with_body_readout=len(body),
                exterior_body_samples=sum(x > 0 for x in body),
                max_exterior_body_area_fraction=max(body, default=None),
                sample_lens_crossings=sum(g["crossing"] for g in window),
                inside_connected_range=[min(g["largest_inside"] for g in window),
                                        max(g["largest_inside"] for g in window)])


def divisions(frames, founders):
    samples = [{a: (l, i) for a, l, i in zip(f["addresses"], f["labels"], f["inner"], strict=True)}
               for f in frames]
    events = []
    for i, (before, after) in enumerate(zip(samples[:-1], samples[1:], strict=True)):
        if not 64 <= len(before) < 128:
            continue
        for parent in sorted(before.keys() - after.keys()):
            daughters = [parent + "0", parent + "1"]
            if len(parent) != 6 or not all(a in after for a in daughters):
                raise ValueError(f"Unmatched binary division for {parent} after reaching 64 cells")
            mother_label, mother_inside = before[parent]
            sample_t = frames[i + 1]["t"]
            visits = [[f[a] for a in daughters] for f in samples[i + 1:]]
            covered = [all(inside for _, inside in visit) for visit in visits]
            first_labels, last_labels = ([LABEL_NAMES[l] for l, _ in x] for x in (visits[0], visits[-1]))
            event = dict(parent=parent, daughters=daughters, mother_t=frames[i]["t"],
                         first_daughters_t=sample_t, origin_founder=parent[:5] if parent[:5] in founders else None,
                         mother_inside=mother_inside, mother_profile=LABEL_NAMES[mother_label],
                         first_profiles=first_labels, endpoint_profiles=last_labels,
                         both_inside_at_first_sample=covered[0], both_inside_at_endpoint=covered[-1])
            if mother_label != 0:
                same = [all(l == mother_label for l, _ in visit) for visit in visits]
                through_unit = [match for f, match in zip(frames[i + 1:], same, strict=True)
                                if f["t"] <= sample_t + WINDOW]
                event.update(
                    both_match_at_first_sample=same[0],
                    daughters_matching_at_first_sample=sum(l == mother_label for l, _ in visits[0]),
                    both_match_every_sample_for_one_unit=all(through_unit),
                    both_match_at_endpoint=same[-1],
                    both_match_every_sample_through_endpoint=all(same),
                    both_match_and_inside_at_endpoint=same[-1] and covered[-1])
            events.append(event)
    if len(events) != 64 or len({e["parent"] for e in events}) != len(events) or (
            max(e["first_daughters_t"] for e in events) + WINDOW > frames[-1]["t"]):
        raise ValueError("The extension does not cover all 64 final-wave cuts and their first-unit follow-up")
    return events


def summarize_inheritance(events):
    result = {}
    for profile in LABEL_NAMES.values():
        selected = [e for e in events if e["mother_profile"] == profile]
        row = dict(mothers=len(selected),
                   first_sample_sister_pairs=dict(Counter(" + ".join(sorted(e["first_profiles"]))
                                                         for e in selected)),
                   endpoint_sister_pairs=dict(Counter(" + ".join(sorted(e["endpoint_profiles"]))
                                                     for e in selected)))
        if profile != "unresolved":
            for key in ("both_match_at_first_sample", "daughters_matching_at_first_sample",
                        "both_match_every_sample_for_one_unit", "both_match_at_endpoint",
                        "both_match_every_sample_through_endpoint", "both_match_and_inside_at_endpoint"):
                row[key] = sum(e[key] for e in selected)
        result[profile] = row
    return dict(divisions=len(events), by_mother_profile=result)


def outcomes(run, drift):
    frames = run["frames"]
    origin = next(f for f in frames if f["t"] == fresh.INNER_ORIGIN)
    if any(len(a) != 5 for a in origin["addresses"]):
        raise ValueError("The 32-cell founder addresses must have five bits")
    founders = [a for a, inside in zip(origin["addresses"], origin["inner"], strict=True) if inside]
    reference = milestones(frames)
    inheritance = divisions(frames, founders)
    return dict(
        replay_through_previous_endpoint=drift,
        inner_retention=coverage(frames, founders, reference),
        cavity=dict(at_128_cells=cavity_window(frames, FIRST_128),
                    final_time_unit=cavity_window(frames, END - WINDOW),
                    max_lens_crossing_native=run.get("max_crossing"),
                    max_body_surface_area_native=run.get("body_surface_area_max")),
        inheritance=dict(all=summarize_inheritance(inheritance),
                         original_inner_lineages=summarize_inheritance(
                             [e for e in inheritance if e["origin_founder"] is not None]),
                         division_events=inheritance))


def score_history(root, previous, original, extended, seed):
    rows, status, runs = {}, {}, {}
    checkpoint = previous / f"{seed}-zygote-t{fresh.INNER_ORIGIN:g}.pkl"
    checkpoint_hash = digest(checkpoint)
    for arm in fresh.BRANCHES:
        status[arm], run = fresh.read_run(root, extended, seed, arm)
        if run is None:
            continue
        try:
            validate_extension(run, checkpoint_hash)
            if (restart_hash := run.get("restart_sha256")) and (
                    digest(root / f"{seed}-{arm}" / f"restart-t{PREVIOUS_END:g}.pkl.gz") != restart_hash):
                raise ValueError("The new time-20 restart checksum changed")
            prior_status, prior_run = fresh.read_run(previous, original, seed, arm)
            if prior_run is None:
                raise ValueError(f"Cannot compare with the prior 88-cell result: {prior_status}")
            rows[arm] = outcomes(run, prefix_drift(prior_run, run))
        except (ValueError, TypeError, KeyError, OSError) as exc:
            status[arm].update(status="unqualified", reason=str(exc))
            continue
        runs[arm] = run
    matched = set(runs) == set(fresh.BRANCHES) and fresh.matched_schedules(
        runs["native"], runs["erk"])
    return dict(seed=seed, qualified_pair=matched, arms=status, outcomes=rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--previous", required=True, type=Path)
    args = parser.parse_args()
    original, extended = registration_for_extension(args.out, args.previous)
    histories = [score_history(args.out, args.previous, original, extended, seed) for seed in SEEDS]
    result = dict(previous_study=str(args.previous), model_sha256=extended["source_manifest_sha256"],
                  dt=extended["dt"], end=END, qualified_pairs=sum(h["qualified_pair"] for h in histories),
                  registered_pairs=len(SEEDS), histories=histories,
                  definitions=dict(inside_founders_t=fresh.INNER_ORIGIN, first_128_t=FIRST_128,
                                   daughter_window=WINDOW, late_wave="mother at a saved 64–127-cell frame",
                                   first_daughters="first saved post-division sample"))
    path = args.out / "summary.json"
    temporary = path.with_suffix(".tmp")
    temporary.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    temporary.replace(path)
    print(path, flush=True)
    if result["qualified_pairs"] != len(SEEDS):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
