"""Assess matched full-fill and cavity-hold continuations without running the model."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

from benchmarks.mouse_blastocyst_exposure_volume_score import MIN_DURATION, score_run


ROOT = Path(__file__).resolve().parents[1]
PROTOCOL = ROOT / "docs" / "mouse_blastocyst_exposure_volume_protocol.md"
RUNNER = Path(__file__).with_name("mouse_blastocyst_exposure_volume.py")
SCORER = Path(__file__).with_name("mouse_blastocyst_exposure_volume_score.py")
SEEDS = (1401, 1402)
STEPS = (.125, .0625)
ARMS = ("fill", "hold199", "hold350", "fill_repeat")


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def read(path):
    return json.loads(path.read_text()) if path.is_file() else None


def verify_registration(registration, protocol, runner):
    if registration is None:
        raise ValueError("Missing the registered volume-exposure panel")
    expected = dict(start=16.625, fork=22., end=25.625, middle_target_pl=350.,
                    tolerance_pl=.05, steps=list(STEPS), arms=list(ARMS))
    for key, value in expected.items():
        if registration.get(key) != value:
            raise ValueError(f"Registration has an unexpected {key}")
    if set(registration["checkpoint"]) != set(map(str, SEEDS)):
        raise ValueError("Registration does not identify both requested histories")
    for name, path in (("protocol_sha256", protocol), ("adapter_sha256", runner),
                       ("scorer_sha256", SCORER)):
        if name in registration and registration[name] != digest(path):
            raise ValueError(f"Registered hash differs for {path}")


def plateau_check(run, registration):
    arm, hold = run["arm"], run["hold"]
    if arm in ("fill", "fill_repeat"):
        return None
    target = (run["frames"][0]["geometry"]["dominant_body_pl"] if arm == "hold199"
              else registration["middle_target_pl"])
    tol = registration["tolerance_pl"]
    if hold is None or hold["start_t"] is None:
        raise ValueError("A hold never reached its plateau")
    start = hold["start_t"]
    if not (run["start"] <= start < run["end"] and hold["target_pl"] == target):
        raise ValueError("The achieved plateau differs from the registered target")
    if arm == "hold199" and start != registration["start"]:
        raise ValueError("The starting-volume hold did not begin at 64 cells")
    frames = [f["geometry"] for f in run["frames"] if f["t"] >= start]
    hydraulics = [entry for entry in run["water_trace"] if entry["t"] > start]
    if not frames or not hydraulics:
        raise ValueError("No paired saved and hydraulic observations of the plateau")
    lead = run["frames"][0]["geometry"]["dominant_body_id"]
    same = all(lead is not None and row["dominant_body_id"] == lead
               for row in frames + hydraulics)
    drift = max(max(abs(row[k] - target) for k in ("dominant_body_pl", "water_pl"))
                for row in frames + hydraulics)
    if not (hold["qualified"] and same and drift <= tol):
        raise ValueError(f"Water plateau exceeds its {tol:g} pL tolerance or changes cavity")
    return dict(target_pl=target, start_t=start, max_drift_pl=drift,
                max_free_water_pl=max(row["free_water_pl"] for row in frames + hydraulics),
                body_id=lead, frame_observations=len(frames),
                hydraulic_observations=len(hydraulics))


def check_result(run, status, reg, seed, dt, arm):
    origin = reg["checkpoint"][str(seed)]
    expected = dict(seed=seed, dt=dt, arm=arm, end=reg["end"])
    for key, value in expected.items():
        if status.get(key) != value or run.get(key) != value:
            raise ValueError(f"Saved arm differs from registration in {key}")
    if (not run["qualified"] or run["source_sha256"] != origin["sha256"]
            or run["protocol_sha256"] != reg["protocol_sha256"]
            or sorted(run["founders"]) != sorted(origin["founders"])):
        raise ValueError("Run qualification, hash, or founder set fails")
    expected_start = reg["fork"] if arm == "hold350" else reg["start"]
    frames = run["frames"]
    if (run["start"] != expected_start or frames[0]["t"] != reg["start"]
            or frames[-1]["t"] != reg["end"] or len(frames[-1]["addresses"]) != 128):
        raise ValueError("Saved timeline does not cover the registered 64–128-cell window")
    if any(b["t"] - a["t"] > dt + 1e-9 for a, b in zip(frames, frames[1:])):
        raise ValueError("A gap exceeds the registered mechanical timestep")
    initial_128 = next(f["t"] for f in frames if len(f["addresses"]) == 128)
    if reg["end"] - initial_128 < MIN_DURATION - 1e-9:
        raise ValueError("Less than one model unit follows the last division wave")
    return plateau_check(run, reg)


def burden(frame, cutoff):
    geometry = frame["geometry"]
    inside_icm = sum(in_icm and area <= cutoff
                     for in_icm, area in zip(frame["icm"], frame["outside_area"], strict=True))
    return dict(t=frame["t"], cells=len(frame["addresses"]), water_pl=geometry["dominant_body_pl"],
                pressure_pa=geometry["pressure_pa"], thickness_median_um=geometry["thickness_median_um"],
                strictly_inside_icm=int(inside_icm), model_icm=sum(frame["icm"]),
                largest_inside_icm=geometry["largest_inside_icm"],
                largest_inside_original=geometry["largest_inside_original"])


def summarize_run(run, hold):
    result = score_run(run)
    last_possible = max((f for f in run["frames"] if f["t"] <= run["end"] - MIN_DURATION + 1e-9),
                        key=lambda f: f["t"])
    cutoff = result["scores"]["native"]["area_um2"]
    for row in result["scores"].values():
        row["censor"] = burden(last_possible, cutoff)
        row.pop("episodes")
    return dict(
        state="qualified", device=run["device"], wall=run.get("wall"), hold=hold,
        threshold_readouts=result["scores"], cuts_observed=result["cuts_observed"],
        max_sampled_exterior_cavity_area_um2=max(
            f["geometry"]["exposed_cavity_area_um2"] or 0. for f in run["frames"]),
        max_sampled_crossing=max((f.get("crossing", 0) for f in run["frames"]), default=0),
        endpoint=burden(run["frames"][-1], cutoff))


def load_arm(path, reg, seed, dt, arm):
    status, failure = read(path / "status.json"), read(path / "failure.json")
    if failure is not None:
        return dict(state="failed", error=failure.get("error"), status=status), None
    if status is None or status["state"] != "completed":
        return dict(state=status["state"] if status else "missing", status=status), None
    run = read(path / "result.json")
    if run is None:
        return dict(state="invalid", error="Completed status has no result"), None
    try:
        hold = check_result(run, status, reg, seed, dt, arm)
        return summarize_run(run, hold), run
    except (KeyError, TypeError, ValueError, StopIteration) as exc:
        return dict(state="invalid", error=str(exc)), None


def layout(run):
    return [(f["t"], f["addresses"]) for f in run["frames"]]


def compare_arms(first, second):
    result = {}
    for name, a in first["threshold_readouts"].items():
        b = second["threshold_readouts"][name]
        a_new, b_new = a["first_new_by_family"], b["first_new_by_family"]
        common = a_new.keys() & b_new.keys()
        intervals = {}
        for founder in sorted(common):
            a_event, b_event = a_new[founder], b_new[founder]
            lo_a, hi_a = sorted((a_event["last_prior_volume_pl"], a_event["onset_volume_pl"]))
            lo_b, hi_b = sorted((b_event["last_prior_volume_pl"], b_event["onset_volume_pl"]))
            intervals[founder] = dict(
                first=a_event, second=b_event, interval_gap_pl=max(0., lo_a - hi_b, lo_b - hi_a))
        result[name] = dict(
            earliest_new_first=a["earliest_new"], earliest_new_second=b["earliest_new"],
            only_first=sorted(a_new.keys() - b_new.keys()),
            only_second=sorted(b_new.keys() - a_new.keys()),
            shared=intervals,
            second_minus_first_endpoint_sustained=b["endpoint_sustained_descendants"] -
            a["endpoint_sustained_descendants"],
            second_minus_first_endpoint_exposed=b["endpoint"]["exposed_descendants"] -
            a["endpoint"]["exposed_descendants"])
    return result


def at_hold_volume(fill, held, plateau):
    """Give closest saved comparisons at the same cell count and actual volume."""
    cutoff = held["native_outside_area_um2"]
    target = plateau["target_pl"]
    after_hold = [f for f in held["frames"] if f["t"] >= plateau["start_t"]]
    results = []
    for n in sorted({len(f["addresses"]) for f in after_hold}):
        fill_frames = [f for f in fill["frames"] if len(f["addresses"]) == n]
        if not fill_frames:
            continue
        close = min(fill_frames, key=lambda f: abs(f["geometry"]["dominant_body_pl"] - target))
        # Keep the comparison descriptive if the filling branch never reaches
        # this target at that cell count. Report the actual separation.
        held_at_stage = [f for f in after_hold if len(f["addresses"]) == n]
        reference = min(held_at_stage, key=lambda f: abs(f["t"] - close["t"]))
        a, b = burden(close, cutoff), burden(reference, cutoff)
        results.append(dict(cells=n, fill=a, held=b,
                            volume_difference_pl=abs(a["water_pl"] - b["water_pl"])))
    return results


def exact_prefix(fill, held, root, fork):
    prefix = [f for f in fill["frames"] if f["t"] <= fork]
    held_prefix = [f for f in held["frames"] if f["t"] <= fork]
    early_cuts = [r for r in fill["cut_geometry"] if r["t"] < fork]
    early_held_cuts = [r for r in held["cut_geometry"] if r["t"] < fork]
    checkpoint = root / f"common-t{fork:g}.pkl.gz"
    hashed = checkpoint.is_file() and held["fork_sha256"] == digest(checkpoint)
    return dict(frames=len(prefix), cuts=len(early_cuts), copied_checkpoint_hash_verified=hashed,
                saved_frames_exact=prefix == held_prefix and prefix[-1]["t"] == fork,
                cleavage_refits_exact=early_cuts == early_held_cuts)


def score_panel(out, protocol=PROTOCOL, runner=RUNNER):
    reg = read(out / "registration.json")
    verify_registration(reg, protocol, runner)
    result = dict(histories={}, qualified_arms=0, expected_arms=len(SEEDS) * len(STEPS) * len(ARMS))
    integrity = True
    for seed in SEEDS:
        history = dict(clocks={}, across_clocks={})
        result["histories"][str(seed)] = history
        initial = None
        for dt in STEPS:
            folders = {arm: out / f"{seed}-{dt:g}-{arm}" for arm in ARMS}
            clock, records = {}, {}
            runs = dict(arms=clock, pairwise_vs_fill={})
            history["clocks"][f"{dt:g}"] = runs
            for arm, folder in folders.items():
                row, run = load_arm(folder, reg, seed, dt, arm)
                clock[arm] = row
                if run is not None:
                    result["qualified_arms"] += 1
                    initial = run["frames"][0] if initial is None else initial
                    row["exact_shared_64_cell_observation"] = run["frames"][0] == initial
                    integrity &= row["exact_shared_64_cell_observation"]
                    records[arm] = run
            if "fill" in records:
                fill = records["fill"]
                for arm in ARMS[1:]:
                    if arm in records:
                        same_layout = layout(fill) == layout(records[arm])
                        integrity &= same_layout
                        pair = dict(
                            matched_times_and_addresses=same_layout,
                            thresholds=compare_arms(clock["fill"], clock[arm]))
                        if clock[arm]["hold"]:
                            pair["closest_at_same_cell_count"] = at_hold_volume(
                                fill, records[arm], clock[arm]["hold"])
                        runs["pairwise_vs_fill"][arm] = pair
                if "hold350" in records:
                    prefix = exact_prefix(fill, records["hold350"], folders["fill"], reg["fork"])
                    runs["hold350_shared_prefix"] = prefix
                    integrity &= all(prefix[k] for k in ("copied_checkpoint_hash_verified",
                                                        "saved_frames_exact", "cleavage_refits_exact"))
        coarse, fine = (history["clocks"][f"{dt:g}"]["arms"] for dt in STEPS)
        for arm in ARMS:
            if coarse[arm]["state"] == fine[arm]["state"] == "qualified":
                history["across_clocks"][arm] = compare_arms(coarse[arm], fine[arm])
    result["paired_integrity"] = integrity
    result["complete"] = result["qualified_arms"] == result["expected_arms"] and integrity
    return result


def print_summary(result):
    print(f"{result['qualified_arms']}/{result['expected_arms']} arms individually qualified"
          f" | complete matched assessment {result['complete']}")
    for seed, history in result["histories"].items():
        for dt, clock in history["clocks"].items():
            for arm, row in clock["arms"].items():
                if row["state"] != "qualified":
                    print(f"{seed} {dt} {arm}: {row['state']} {row.get('error') or ''}".rstrip())
                    continue
                primary = row["threshold_readouts"]["primary"]
                event = primary["earliest_new"]
                if event:
                    onset = (f"{event['last_prior_volume_pl']:.3f}–{event['onset_volume_pl']:.3f} pL"
                             f" at {event['onset_cell_count']} cells")
                else:
                    end = primary["censor"]
                    onset = f"right-censored at t={end['t']:g}, {end['water_pl']:.3f} pL"
                print(f"{seed} {dt} {arm}: {onset} | "
                      f"{primary['num_families_new_sustained']} families | "
                      f"{primary['endpoint_sustained_descendants']} persistent endpoint descendants")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--protocol", type=Path, default=PROTOCOL)
    parser.add_argument("--runner", type=Path, default=RUNNER)
    parser.add_argument("--json", type=Path)
    args = parser.parse_args()
    result = score_panel(args.out, args.protocol, args.runner)
    if args.json:
        temporary = args.json.with_suffix(".tmp")
        temporary.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
        temporary.replace(args.json)
    print_summary(result)


if __name__ == "__main__":
    main()
