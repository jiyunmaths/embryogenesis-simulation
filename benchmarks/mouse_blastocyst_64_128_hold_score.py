"""Audit the 64-cell cavity hold and score later coverage and marker inheritance."""

import argparse
from collections import Counter
from importlib.util import module_from_spec, spec_from_file_location
import json
from pathlib import Path

import numpy as np

from benchmarks import mouse_blastocyst_fresh_erk_score as fresh

if __package__ == "benchmarks":
    from benchmarks import mouse_blastocyst_frozen_128_score as late
else:
    # The standalone scorer runs from the pinned package, which predates the extension scorer.
    spec = spec_from_file_location("late_hold_outcomes", Path(__file__).with_name(
        "mouse_blastocyst_frozen_128_score.py"))
    late = module_from_spec(spec)
    spec.loader.exec_module(late)


HOLD_START = 16.625
HOLD_TOLERANCE_PL = .05


def registration(root, previous, fill):
    original, filled = late.registration_for_extension(fill, previous)
    held = json.loads((root / "registration.json").read_text())
    fill_summary_path = fill / "summary.json"
    fill_summary = json.loads(fill_summary_path.read_text())
    if (held["hold_start"] != HOLD_START or held["hold_water_tolerance_pl"] != HOLD_TOLERANCE_PL
            or held["fill_summary_sha256"] != late.digest(fill_summary_path)
            or fill_summary["qualified_pairs"] != len(late.SEEDS)):
        raise ValueError("The hold protocol or qualified filling reference differs from registration")
    for key in ("seeds", "branches", "dt", "end", "branch_time", "exposure_time",
                "hybrid_options", "source_manifest_sha256", "parameters"):
        if held.get(key, filled[key]) != filled[key]:
            raise ValueError(f"The hold changes the frozen registration field {key}")
    for key, name in (("parent_registration_sha256", "registration.json"),
                      ("parent_summary_sha256", "summary.json")):
        if key in held and held[key] != late.digest(previous / name):
            raise ValueError(f"The original {name} changed after hold registration")
    for seed in late.SEEDS:
        checkpoint = previous / f"{seed}-zygote-t{fresh.INNER_ORIGIN:g}.pkl"
        if held["checkpoint_sha256"][str(seed)] != late.digest(checkpoint):
            raise ValueError(f"The saved 32-cell state changed for history {seed}")
    return original, filled, dict(filled, protocol_sha256=held["protocol_sha256"]), fill_summary


def prefix_drift(fill, hold):
    reference, observed = (r["frames"] for r in (fill, hold))
    if ([(row["t"], row["addresses"]) for row in reference] !=
            [(row["t"], row["addresses"]) for row in observed]):
        raise ValueError("The held and filling runs have different lineage schedules")
    pairs = [(ref, run) for ref, run in zip(reference, observed, strict=True)
             if ref["t"] <= HOLD_START]
    if pairs[-1][0]["t"] != HOLD_START or len(pairs[-1][0]["addresses"]) != 64:
        raise ValueError("Missing the registered 64-cell hold onset")

    def same_reference_fields(reference, observed):
        """Compare saved observables while allowing new hold instrumentation fields."""
        return all(same_reference_fields(value, observed[key]) if isinstance(value, dict)
                   else value == observed[key] for key, value in reference.items())

    def compare(rows):
        result = dict(frames=len(rows), cell_observations=sum(len(a["addresses"]) for a, _ in rows),
                      exact_saved_observables=all(same_reference_fields(a, b) for a, b in rows))
        for key in ("labels", "inner", "icm"):
            result[f"{key}_mismatches"] = sum(int(np.count_nonzero(np.asarray(a[key]) != b[key]))
                                              for a, b in rows)
        for key in ("markers", "raw"):
            result[f"{key}_max_absolute_difference"] = max(
                float(np.max(np.abs(np.asarray(a[key], float) - b[key]))) for a, b in rows)
        result["water_max_absolute_difference_pl"] = max(
            abs(a["geometry"]["water_pl"] - b["geometry"]["water_pl"]) for a, b in rows)
        return result

    through_start = compare(pairs)
    return dict(through_hold_start=through_start, at_hold_start=compare(pairs[-1:]),
                comparison_status=("matched_saved_prefix" if through_start["exact_saved_observables"]
                                   else "saved_prefix_drift_descriptive_comparison"))


def audit_hold(run):
    declared = run["hold"]
    steps = [f for f in run["frames"] if f["t"] >= HOLD_START]
    if (len(steps) != round((late.END - HOLD_START) / .125) + 1 or steps[0]["t"] != HOLD_START
            or len(steps[0]["addresses"]) != 64 or declared["start_t"] != HOLD_START):
        raise ValueError("The saved plateau misses the registered 64-to-128-cell window")
    geometry = [row["geometry"] for row in steps]
    water = np.array([g["water_pl"] for g in geometry], dtype=float)
    dominant = np.array([g.get("dominant_body_pl", g["water_pl"] * g["share"]) if i == 0
                         else g["dominant_body_pl"] for i, g in enumerate(geometry)], dtype=float)
    target, body_target = declared["target_total_pl"], declared["target_body_pl"]
    if not all(np.all(np.isfinite(x)) for x in (water, dominant, (target, body_target))):
        raise ValueError("The recorded hold volumes are not finite")
    if (min(target, body_target) <= 0 or abs(water[0] - target) > 1e-7
            or abs(dominant[0] - body_target) > 1e-7 or np.any(dominant > water + 1e-7)):
        raise ValueError("The registered hold targets disagree with measured onset volumes")
    total_drift = float(np.max(np.abs(water - target)))
    body_drift = float(np.max(np.abs(dominant - body_target)))
    other_max = float(np.max(water - dominant))
    body_id = declared["target_body_id"]
    post_hold = geometry[1:]
    same_body = body_id is not None and all(body_id in g["body_ids"] for g in post_hold)
    # A second body of the same size would be ambiguous even if the old ID survived.
    same_lead = same_body and all(
        g.get("dominant_body_id", g["body_ids"][0] if len(g["body_ids"]) == 1 else None) == body_id
        for g in post_hold)
    qualified = (declared["qualified"] is True and declared["same_body_every_frame"] is True and same_lead
                 and max(total_drift, body_drift, declared["max_total_drift_pl"],
                         declared["max_body_drift_pl"]) <= HOLD_TOLERANCE_PL)
    return dict(qualified=bool(qualified), declared=declared, samples=len(steps),
                tolerance_pl=HOLD_TOLERANCE_PL, measured_max_total_drift_pl=total_drift,
                measured_max_dominant_body_drift_pl=body_drift, measured_max_other_water_pl=other_max,
                measured_max_free_water_pl=max(g["free_water_pl"] for g in post_hold),
                target_body_id_present_every_post_hold_sample=bool(same_body),
                same_lead_at_all_recorded_post_hold_samples=bool(same_lead),
                ending_total_pl=float(water[-1]), ending_dominant_body_pl=float(dominant[-1]))


def hold_exposure(frames, founders, cut_geometry=()):
    post = [f for f in frames if f["t"] >= HOLD_START]
    origin = late.families_at(post[0], founders)
    complete_at_start = {a for a, flags in origin.items() if all(flags)}
    partial_at_start = {a for a, flags in origin.items() if any(flags) and not all(flags)}
    first_partial, first_lower, first_from_inside, first_from_partial = {}, {}, {}, {}
    first_no_inside, first_cut_exposure, first_after_cut_sample = {}, {}, {}
    events, cut_events = Counter(), Counter()
    cuts = {row["t"]: dict(zip(row["addresses"], row["inner"], strict=True)) for row in cut_geometry}
    if len(cuts) != len(cut_geometry):
        raise ValueError("Duplicate immediate cut geometry sample")
    visited = set()
    for before, frame in zip(post[:-1], post[1:], strict=True):
        t = frame["t"]
        counts = late.families_at(frame, founders)
        previous_counts = late.families_at(before, founders)
        for a, flags in counts.items():
            if not all(flags):
                first_partial.setdefault(a, t)
            if any(previous_counts[a]) and not any(flags):
                first_no_inside.setdefault(a, t)
            if sum(flags) * len(origin[a]) < sum(origin[a]) * len(flags):
                first_lower.setdefault(a, t)
        current = dict(zip(frame["addresses"], frame["inner"], strict=True))
        post_cut = cuts.get(before["t"])
        if post_cut is not None:
            if set(post_cut) != set(current):
                raise ValueError(f"Immediate cut and saved addresses differ at {before['t']}")
            visited.add(before["t"])
        for parent, inside in zip(before["addresses"], before["inner"], strict=True):
            founder = parent[:5]
            if founder not in origin or not inside:
                continue
            daughters = (parent,) if parent in current else (parent + "0", parent + "1")
            newly_exposed = sum(not current[a] for a in daughters)
            if newly_exposed:
                first_from_inside.setdefault(founder, t)
                if founder in partial_at_start:
                    first_from_partial.setdefault(founder, t)
                events["dividing_mothers" if len(daughters) == 2 else "undivided_cells"] += 1
                events["exposed_successor_calls"] += newly_exposed
            if post_cut is None:
                continue
            after_cut = sum(not post_cut[a] for a in daughters)
            at_sample_only = sum(post_cut[a] and not current[a] for a in daughters)
            group = "dividing_mothers" if len(daughters) == 2 else "undivided_cells"
            if after_cut:
                first_cut_exposure.setdefault(founder, before["t"])
                cut_events[f"{group}_with_exposure_at_cut"] += 1
            if at_sample_only:
                first_after_cut_sample.setdefault(founder, t)
                cut_events[f"{group}_with_exposure_between_cut_and_saved_sample"] += 1
    if visited != set(cuts):
        raise ValueError("An immediate cut geometry row has no matching saved samples")
    return dict(
        fully_covered_at_hold_start=sorted(complete_at_start),
        partially_covered_at_hold_start=sorted(partial_at_start),
        no_covered_descendants_at_hold_start=sorted(set(founders) - complete_at_start - partial_at_start),
        first_new_exposure_among_initially_fully_covered={a: first_partial[a] for a in sorted(complete_at_start)
                                                          if a in first_partial},
        fully_covered_throughout_hold=sorted(complete_at_start - first_partial.keys()),
        first_covered_fraction_lower_than_at_hold_start=first_lower,
        first_loss_of_all_inside_descendants_during_hold=first_no_inside,
        first_previously_inside_cell_or_daughters_exposed=first_from_inside,
        initially_partial_families_with_new_exposure_of_previously_inside_cells=first_from_partial,
        exposure_events_from_previously_inside_cells={k: events[k] for k in (
            "dividing_mothers", "undivided_cells", "exposed_successor_calls")},
        immediate_cut_geometry=(dict(intervals=len(visited), event_counts=dict(cut_events),
                                     first_founder_exposure_at_cut=first_cut_exposure,
                                     first_founder_exposure_between_cut_and_saved_sample=first_after_cut_sample)
                                if cut_geometry else None))


def inheritance_coverage(outcomes, frames):
    inside_at = {f["t"]: {a for a, flag in zip(f["addresses"], f["inner"], strict=True) if flag}
                 for f in frames if f["t"] > HOLD_START}
    by_group = {scope: {label: Counter() for label in late.LABEL_NAMES.values()}
                for scope in ("all", "original_inner_lineages")}
    for event in outcomes["inheritance"]["division_events"]:
        label = event["mother_profile"]
        daughters = set(event["daughters"])
        first = event["first_daughters_t"]
        exposed = any(not daughters <= inside for t, inside in inside_at.items()
                      if first <= t <= first + late.WINDOW)
        row = Counter(mothers=1, mothers_inside=int(event["mother_inside"]),
                      both_inside_at_first_sample=int(event["both_inside_at_first_sample"]),
                      both_inside_at_endpoint=int(event["both_inside_at_endpoint"]),
                      sister_pairs_with_exposure_in_first_unit=int(exposed))
        if label != "unresolved":
            retained = event["both_match_every_sample_for_one_unit"]
            row["both_retain_label_despite_exposure_first_unit"] = int(exposed and retained)
            row["both_retain_label_after_inside_mother_split_with_exposure_first_unit"] = int(
                event["mother_inside"] and exposed and retained)
        for scope in ("all", "original_inner_lineages"):
            if scope == "all" or event["origin_founder"] is not None:
                by_group[scope][label].update(row)
    return by_group


def score_history(root, previous, fill, registrations, fill_history, seed):
    original, filled, held, _ = registrations
    result = dict(seed=seed, qualified_pair=False, arms={}, outcomes={})
    ready = {}
    checkpoint = previous / f"{seed}-zygote-t{fresh.INNER_ORIGIN:g}.pkl"
    checkpoint_hash = late.digest(checkpoint)
    for arm in fresh.BRANCHES:
        fill_status, ref = fresh.read_run(fill, filled, seed, arm)
        if not fill_history["qualified_pair"] or ref is None or (
                fill_status["sha256"] != fill_history["arms"][arm]["sha256"]):
            raise ValueError(f"The registered filling result for {seed}-{arm} failed verification")
        result["outcomes"][arm] = {"fill": fill_history["outcomes"][arm]}
        status, run = fresh.read_run(root, held, seed, arm)
        result["arms"][arm] = status
        if run is None:
            continue
        try:
            late.validate_extension(run, checkpoint_hash)
            old_status, old = fresh.read_run(previous, original, seed, arm)
            if old is None:
                raise ValueError(f"The original run failed verification: {old_status}")
            early = late.prefix_drift(old, run)
            drift = prefix_drift(ref, run)
            hold = audit_hold(run)
            outcome = late.outcomes(run, early)
            del outcome["replay_through_previous_endpoint"]  # the intervention is already active at time 20
            outcome["hold"] = hold
            outcome["prehold_replay_vs_fill"] = drift
            outcome["inner_retention"]["exposure_during_hold"] = hold_exposure(
                run["frames"], outcome["inner_retention"]["founders"], run.get("cut_geometry", ()))
            outcome["inheritance"]["coverage_by_mother_profile"] = inheritance_coverage(outcome, run["frames"])
            outcome["cavity"]["during_hold"] = late.cavity_window(run["frames"], HOLD_START)
            result["outcomes"][arm]["hold"] = outcome
            if not hold["qualified"]:
                status.update(status="hold_unqualified", reason="The recorded cavity hold failed its volume or body-identity gate")
                continue
            ready[arm] = run
        except (ValueError, TypeError, KeyError, OSError) as exc:
            status.update(status="unqualified", reason=str(exc))
    result["qualified_pair"] = set(ready) == set(fresh.BRANCHES) and fresh.matched_schedules(
        ready["native"], ready["erk"])
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--previous", required=True, type=Path)
    parser.add_argument("--fill", required=True, type=Path)
    args = parser.parse_args()
    specs = registration(args.out, args.previous, args.fill)
    ref = {h["seed"]: h for h in specs[-1]["histories"]}
    histories = [score_history(args.out, args.previous, args.fill, specs, ref[seed], seed)
                 for seed in late.SEEDS]
    result = dict(registered_pairs=len(late.SEEDS), qualified_pairs=sum(h["qualified_pair"] for h in histories),
                  hold_start=HOLD_START, end=late.END, hold_water_tolerance_pl=HOLD_TOLERANCE_PL,
                  histories=histories)
    path = args.out / "summary.json"
    temporary = path.with_suffix(".tmp")
    temporary.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    temporary.replace(path)
    print(path, flush=True)
    if result["qualified_pairs"] != len(late.SEEDS):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
