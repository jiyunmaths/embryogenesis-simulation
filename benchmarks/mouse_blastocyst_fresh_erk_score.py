"""Score the registered fresh-zygote comparison without changing its cohort."""

import argparse
from dataclasses import replace
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from benchmarks import mouse_blastocyst_erk_exposure as erk
from benchmarks import mouse_blastocyst_erk_bidirectional_score as paired
from benchmarks import mouse_blastocyst_hybrid_erk_score as hybrid
from benchmarks import mouse_blastocyst_marker_timing as timing


BRANCHES = ("native", "erk")
STAGE, INNER_ORIGIN = hybrid.STAGE, hybrid.START
STAGE_FRAMES = 28
GEOMETRY = (*paired.GEOMETRY, "cell_axis", "lead_clearance")
MIN_CAVITY_SHARE = .8
CAVITY_WINDOW = 1.


def read_run(root, registration, seed, branch):
    folder = root / f"{seed}-{branch}"
    path = folder / "result.json"
    if not path.is_file():
        status_path = folder / "status.json"
        status = json.loads(status_path.read_text()) if status_path.is_file() else {}
        return dict(status=status.get("state", "pending"), details=status, source=str(path)), None
    payload = path.read_bytes()
    run = json.loads(payload)
    status = dict(status="unqualified", source=str(path), sha256=sha256(payload).hexdigest())
    if run.get("seed") != seed or run.get("arm") != branch:
        status["reason"] = "Registered history or branch mismatch"
        return status, None
    manifest = run.get("source_manifest_sha256")
    if (run.get("protocol_sha256") != registration["protocol_sha256"] or not manifest
            or manifest != registration.get("source_manifest_sha256", manifest)):
        status["reason"] = "Frozen source or protocol mismatch"
        return status, None
    status["diagnostics"] = {key: run[key] for key in (
        "hydraulic_status", "water_ledger", "ligand_error", "geometry_error", "max_crossing",
        "body_surface_area_max", "surface_area_max", "runtime_s", "wall", "error") if key in run}
    if run.get("qualified") is not True:
        status["reason"] = "Simulation qualification failed"
        return status, None
    if dense_digest := run.get("dense_sha256"):
        dense_path = folder / "dense_ligand.json.gz"
        if not dense_path.is_file() or sha256(dense_path.read_bytes()).hexdigest() != dense_digest:
            status["reason"] = "Missing or changed dense ligand record"
            return status, None
    try:
        validate_frames(run, registration)
    except (ValueError, TypeError, KeyError) as exc:
        status["reason"] = str(exc)
        return status, None
    status["status"] = "qualified"
    return status, run


def in_stage(frame):
    return STAGE[0] <= len(frame["addresses"]) <= STAGE[1]


def validate_frames(run, registration):
    params = run["params"]
    if any(params[k] != v for k, v in (
            ("seed", run["seed"]), ("dt", registration["dt"]), ("end", registration["end"]))):
        raise ValueError("Recorded parameters differ from the registered run")
    expected_params = registration.get("parameters")
    if expected_params is not None and params != {
            **expected_params, "seed": run["seed"], "gradient_device": params["gradient_device"]}:
        raise ValueError("Recorded coefficients differ from the registered model")
    dt, end = registration["dt"], registration["end"]
    frames = run["frames"]
    if [r["t"] for r in frames] != [step * dt for step in range(1, round(end / dt) + 1)]:
        raise ValueError("Missing or mismatched frame times")
    if not frames or frames[0]["addresses"] != [""] or frames[-1]["t"] != end:
        raise ValueError("Trace must run from the zygote through the registered endpoint")
    if sum(in_stage(frame) for frame in frames) != STAGE_FRAMES:
        raise ValueError("Incomplete 64–89-cell stage")
    previous = None
    for frame in frames:
        addresses = tuple(frame["addresses"])
        n = len(addresses)
        if not n or len(set(addresses)) != n or any(set(a) - {"0", "1"} for a in addresses):
            raise ValueError(f"Invalid lineage addresses at {frame['t']}")
        if previous is not None:
            erk.parent_indices(previous, addresses)
        previous = addresses
        for key, choices in (("icm", (False, True)), ("inner", (False, True)), ("labels", (-1, 0, 1))):
            values = np.asarray(frame[key])
            if values.shape != (n,) or not np.isin(values, choices).all():
                raise ValueError(f"Invalid {key} at {frame['t']}")
        for key, shape in (("markers", (n, 2)), ("raw", (n,))):
            values = np.asarray(frame[key], float)
            if values.shape != shape or not np.isfinite(values).all() or np.any(values < -1e-12):
                raise ValueError(f"Invalid {key} at {frame['t']}")
        called = erk.classify(np.asarray(frame["markers"], float).T)
        if not np.array_equal(called, frame["labels"]):
            raise ValueError(f"Saved labels differ from the registered classifier at {frame['t']}")
        for key, mask in (("strict_inside", "inner"), ("icm_count", "icm")):
            if frame["geometry"][key] != sum(frame[mask]):
                raise ValueError(f"Geometry census differs from {mask} at {frame['t']}")
    origin = next((f for f in frames if f["t"] == INNER_ORIGIN), None)
    if origin is None or len(origin["addresses"]) != 32:
        raise ValueError("Missing the registered 32-cell coverage baseline")


def rows_for_timing(frames):
    return [dict(t=f["t"], addresses=f["addresses"], n=len(f["addresses"]), labels=f["labels"],
                 inner="".join("1" if inside else "0" for inside in f["inner"]),
                 cls="".join("I" if icm else "U" for icm in f["icm"]))
            for f in frames]


def stage_masks(frames):
    return {key: [np.asarray(f[key], bool) for f in frames] for key in ("icm", "inner")}


def signal_statistics(frames, masks):
    mean_raw, log_sd = [], []
    for row, mask in zip(frames, masks, strict=True):
        if in_stage(row) and np.any(mask):
            raw = np.asarray(row["raw"], float)[mask]
            mean_raw.append(float(np.mean(raw)))
            log_sd.append(float(np.std(np.log(np.maximum(raw, 1e-100)))))
    return dict(stage_mean_raw=float(np.mean(mean_raw)) if mean_raw else None,
                stage_mean_log_sd=float(np.mean(log_sd)) if log_sd else None,
                stage_max_log_sd=max(log_sd, default=None),
                endpoint_log_sd=log_sd[-1] if log_sd and in_stage(frames[-1]) and np.any(masks[-1]) else None)


def stage_outcomes(frames, masks):
    samples = [erk.Sample(f["t"], tuple(f["addresses"]), None, np.asarray(f["markers"]).T,
                          np.asarray(f["labels"]), np.asarray(f["raw"]), None) for f in frames]
    rows = [dict(labels=s.labels, markers=s.markers) for s in samples]
    result = {}
    for key, mask in masks.items():
        selected = [replace(s, inner=m) for s, m in zip(samples, mask, strict=True)]
        result[key] = dict(markers=hybrid.proportions(selected, rows),
                           ligand=signal_statistics(frames, mask))
    return result


def geometry_outcomes(frames, run):
    end = frames[-1]["t"]
    stage = [f["geometry"] for f in frames if in_stage(f)]
    final_window = [f["geometry"] for f in frames if f["t"] >= end - CAVITY_WINDOW]
    summaries = {}
    for key in GEOMETRY:
        measured = [r[key] for r in stage if r.get(key) is not None]
        summaries[key] = dict(mean=float(np.mean(measured)) if measured else None,
                              range=[min(measured), max(measured)] if measured else None)
    endpoint = dict(frames[-1]["geometry"], t=end, n=len(frames[-1]["addresses"]))
    first_64 = next((dict(f["geometry"], t=f["t"], n=64) for f in frames if len(f["addresses"]) == 64), None)
    final_dominance = all(row["water_pl"] > 0 and row["share"] >= MIN_CAVITY_SHARE for row in final_window)
    # Body exposure and lens clearance describe different objects and are
    # reported separately, including when no lens-clearance value is present.
    cavity_samples = [row for row in final_window if row.get("cavity_depth") is not None]
    zero_body_open = (all(row["cavity_open"] == 0 for row in cavity_samples)
                      if len(cavity_samples) == len(final_window) else None)
    crossings = [row.get("crossing") for row in final_window]
    zero_crossings = all(c == 0 for c in crossings) if all(c is not None for c in crossings) else None
    return dict(endpoint=endpoint, first_64=first_64, stage=summaries,
                final_unit_dominant_cavity=final_dominance,
                final_unit_body_fully_covered=zero_body_open,
                final_unit_without_saved_lens_crossings=zero_crossings,
                max_crossing=run.get("max_crossing"))


def inner_retention(frames):
    origin = next(f for f in frames if f["t"] == INNER_ORIGIN)
    founders = [a for a, inside in zip(origin["addresses"], origin["inner"], strict=True) if inside]
    first_exposure = {}
    for frame in frames:
        if frame["t"] < INNER_ORIGIN:
            continue
        census = {a: [inside for descendant, inside in zip(frame["addresses"], frame["inner"], strict=True)
                      if descendant.startswith(a)] for a in founders}
        if any(not descendants for descendants in census.values()):
            raise ValueError(f"Original inner lineage disappeared at {frame['t']}")
        for a, descendants in census.items():
            if not all(descendants):
                first_exposure.setdefault(a, frame["t"])
    return dict(origin_t=INNER_ORIGIN, founders=founders, endpoint_t=frames[-1]["t"],
                endpoint_descendants=sum(len(values) for values in census.values()),
                endpoint_fully_inside_descendants=sum(sum(values) for values in census.values()),
                endpoint_all_covered_families=[a for a, values in census.items() if all(values)],
                all_sampled_frames_covered_families=[a for a in founders if a not in first_exposure],
                first_sampled_exposure=first_exposure)


def matched_schedules(native, candidate):
    def without_device(params):
        return {k: v for k, v in params.items() if k != "gradient_device"}

    native_prefix, candidate_prefix = ([f for f in r["frames"] if f["t"] <= INNER_ORIGIN]
                                       for r in (native, candidate))
    return (native["source_manifest_sha256"] == candidate["source_manifest_sha256"]
            and bool(native.get("checkpoint_sha256"))
            and native["checkpoint_sha256"] == candidate.get("checkpoint_sha256")
            and native_prefix == candidate_prefix
            and without_device(native["params"]) == without_device(candidate["params"])
            and [(f["t"], f["addresses"]) for f in native["frames"]]
            == [(f["t"], f["addresses"]) for f in candidate["frames"]])


def score_history(root, registration, seed):
    arms = {branch: read_run(root, registration, seed, branch) for branch in BRANCHES}
    result = dict(seed=seed, qualified=False, status={branch: item[0] for branch, item in arms.items()})
    available = {branch: item[1] for branch, item in arms.items() if item[1] is not None}
    result["branches"] = {}
    for branch, run in available.items():
        frames = run["frames"]
        masks = stage_masks(frames)
        masks["all"] = [np.ones(len(f["addresses"]), bool) for f in frames]
        for_timing = rows_for_timing(frames)
        result["branches"][branch] = dict(
            own=stage_outcomes(frames, masks), geometry=geometry_outcomes(frames, run),
            inner_retention=inner_retention(frames),
            events={scope: timing.earliest_events(for_timing, scope) for scope in timing.SCOPES})
    if len(available) != len(BRANCHES):
        return result
    native, candidate = (available[branch] for branch in BRANCHES)
    if not matched_schedules(native, candidate):
        result["pair_failure"] = "Frozen source, checkpoint, parameters or lineage schedules differ"
        return result
    masks = stage_masks(native["frames"])
    for branch, run in available.items():
        result["branches"][branch]["native_mask"] = stage_outcomes(run["frames"], masks)
    comparisons = {
        scope: {cohort: hybrid.compare(*(result["branches"][arm][scope][cohort]["markers"] for arm in BRANCHES))
                for cohort in ("icm", "inner")}
        for scope in ("own", "native_mask")
    }
    result["qualified"] = True
    result["comparison"] = comparisons
    result["mask_changes"] = {
        key: sum(int(np.count_nonzero(np.asarray(a[key]) != np.asarray(b[key])))
                 for a, b in zip(native["frames"], candidate["frames"], strict=True) if in_stage(a))
        for key in ("icm", "inner")
    }
    native_samples, candidate_samples = (
        [erk.Sample(f["t"], tuple(f["addresses"]), None, None, None, np.asarray(f["raw"]), None)
         for f in run["frames"]] for run in (native, candidate))
    result["raw_ligand_difference_native_masks"] = paired.raw_difference(native_samples, candidate_samples, masks)
    return result


def score(root, registration):
    seeds = registration["seeds"]
    if (len(seeds) < 2 or len(set(seeds)) != len(seeds) or tuple(registration["branches"]) != BRANCHES
            or registration["dt"] != hybrid.DT or registration["end"] < hybrid.STOP):
        raise ValueError("Unexpected frozen cohort, branch list or mechanical clock")
    histories = [score_history(root, registration, seed) for seed in seeds]
    complete = all(row["qualified"] for row in histories)
    cohort = dict(registered_histories=len(seeds),
                  qualified_pairs=sum(h["qualified"] for h in histories),
                  all_pairs_qualified=complete,
                  stage=list(STAGE), target_gata6_minus_nanog=hybrid.BALANCE_TARGET,
                  histories=histories)
    for scope in ("own", "native_mask"):
        results = [h.get("comparison", {}).get(scope, {}).get("icm") for h in histories]
        cohort[f"all_histories_improved_{scope}_icm"] = (all(x["improved"] for x in results)
                                                        if complete and all(x is not None for x in results)
                                                        else None)
        if complete and all(x is not None for x in results):
            cohort[f"equal_history_mean_fraction_{scope}_icm"] = {
                branch: np.mean([h["branches"][branch][scope]["icm"]["markers"]["mean_fraction"]
                                 for h in histories], axis=0).tolist() for branch in BRANCHES}
    return cohort


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    registration = json.loads((args.out / "registration.json").read_text())
    result = score(args.out, registration)
    path = args.out / "summary.json"
    temporary = path.with_suffix(".tmp")
    temporary.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    temporary.replace(path)
    print(path, flush=True)
    if not result["all_pairs_qualified"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
