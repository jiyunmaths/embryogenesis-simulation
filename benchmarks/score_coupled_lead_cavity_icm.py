"""Score matched cavity perturbations on the ICM lineages present at restart."""

import argparse
import json
import math
from pathlib import Path
from statistics import fmean


ARMS = ("control", "sham", "deflation", "rescue")
START, STOP, FOLLOWUP = 17.0, 20.0, 27.0
FACE_AREA_UM2 = 10.0
TARGET_BODY_PL = 150.0
TIME_TOL = 1e-9
BODY_TOL_PL = 1e-6
MARKER_TOL = 1e-6
REPLAY_TOL = 1e-8
LIGAND_TOL = 1e-9
WATER_LEDGER_TOL_PL = 1e-2
WITHDRAWAL_TOL = 1e-8
READOUTS = ("mean_nanog", "mean_gata6", "unresolved_fraction", "nanog_high_fraction",
            "gata6_high_fraction", "inside_fraction", "icm_fraction", "lining_fraction")


def _numeric(value, name):
    if not isinstance(value, (int, float)) or isinstance(value, bool) or not math.isfinite(value):
        raise ValueError(f"Missing or nonfinite {name}")
    return float(value)


def _at(rows, t):
    return next((row for row in rows if abs(row["t"] - t) <= TIME_TOL), None)


def _cells(row):
    """Use addresses as identifiers, independently of saved array order."""
    addresses = row["addresses"]
    if len(addresses) != row["n"] or len(set(addresses)) != row["n"]:
        raise ValueError(f"Wrong or duplicate addresses at t={row['t']}")
    result = {}
    for address, tissue, inner, label, pair, face, outside in zip(
        addresses, row["cls"], row["inner"], row["labels"], row["ng"], row["cav_face"],
        row["out_um2"], strict=True,
    ):
        if (not address or set(address) - {"0", "1"} or tissue not in "IUT" or inner not in "01"
                or type(label) is not int or label not in (-1, 0, 1)):
            raise ValueError(f"Invalid categorical cell record for {address} at t={row['t']}")
        nanog, gata6 = pair
        result[address] = dict(tissue=tissue, inside=inner == "1", label=label,
                               nanog=_numeric(nanog, "NANOG"), gata6=_numeric(gata6, "GATA6"),
                               face=_numeric(face, "cavity face"), outside=_numeric(outside, "exterior face"))
    return result


def _roots(cells, face_area):
    return sorted(a for a, c in cells.items()
                  if c["inside"] and c["tissue"] == "I" and c["label"] == 0 and c["face"] > face_area)


def census(run, *, start=START, face_area=FACE_AREA_UM2):
    """Preflight from a saved native control, including archived confirmation outputs."""
    row = _at(run["rows"], start)
    if row is None:
        raise ValueError(f"Missing t={start:g} branch observation")
    cells = _cells(row)
    roots = _roots(cells, face_area)
    return dict(t=row["t"], cells=row["n"], icm_cells=row["cls"].count("I"),
                strict_inside_cells=row["inner"].count("1"), water_pl=row["water_pl"],
                face_cutoff_um2=face_area, cohort_roots=roots, cohort_n=len(roots),
                cohort_cavity_face_um2={a: cells[a]["face"] for a in roots})


def _window(run, start, stop, step):
    rows = [row for row in run["rows"] if start - TIME_TOL <= row["t"] <= stop + TIME_TOL]
    wanted = [start + k * step for k in range(round((stop - start) / step) + 1)]
    if len(rows) != len(wanted) or any(abs(r["t"] - t) > TIME_TOL for r, t in zip(rows, wanted)):
        raise ValueError(f"Missing or nonmatching observations in t={start:g}–{stop:g}")
    return [(r, _cells(r)) for r in rows]


def _audit(run, stop):
    failures = []
    if run.get("error") or (run.get("reached") or 0) < stop - TIME_TOL:
        failures.append("run incomplete or reported an error")
    checks = run.get("checks") or {}
    water = checks.get("lens_ledger_pl") or {}
    for value, limit, name in (
        (checks.get("max_ligand_error"), LIGAND_TOL, "ligand conservation"),
        (water.get("residual"), WATER_LEDGER_TOL_PL, "water ledger"),
    ):
        if value is None or abs(_numeric(value, name)) > limit:
            failures.append(f"missing or failed {name} check")
    if run.get("status") != []:
        failures.append("missing or nonempty hydraulic status")
    return dict(failures=failures, status=run.get("status"), checks=checks)


def _audit_deflation(run, window, target):
    intervention = run.get("intervention") or {}
    failures = []
    final = window[-1][0]
    plateau_gap = max(abs(_numeric(r.get("body_volume_pl"), "dominant cavity volume") - target)
                      for r, _ in window[1:])
    if plateau_gap > BODY_TOL_PL:
        failures.append("dominant cavity deviated from the registered volume cap")
    if abs(_numeric(intervention.get("target_water_pl"), "logged target volume") - target) > BODY_TOL_PL:
        failures.append("logged target volume disagrees with the registered cap")
    events = intervention.get("events") or []
    if _numeric(intervention.get("removed_water_pl"), "withdrawn water") <= 0 or not events:
        failures.append("no positive hydraulic withdrawal was logged")
    start, stop = window[0][0]["t"], final["t"]
    if (intervention.get("native_pump_active") is not True
            or intervention.get("target_kind") != "dominant_cavity_body"
            or abs(_numeric(intervention.get("start"), "withdrawal start") - start) > TIME_TOL
            or abs(_numeric(intervention.get("stop"), "withdrawal stop") - stop) > TIME_TOL):
        failures.append("withdrawal did not preserve native pumping or used a different treatment window")
    if any(not start - TIME_TOL <= _numeric(event.get("t"), "withdrawal time") <= stop + TIME_TOL
           or event.get("body") != intervention.get("body") for event in events):
        failures.append("withdrawal event outside the matched time window or on another cavity")
    salt = intervention.get("removed_salt_pl")
    if intervention.get("salt_modeled") is not False or salt is not None:
        failures.append("withdrawal ledger differs from the lead's water-only hydraulics")
    if _numeric(intervention.get("removed_ligand"), "withdrawn ligand") < 0:
        failures.append("negative withdrawn ligand in the withdrawal log")
    for field, tolerance in (
        ("max_ligand_residual", WITHDRAWAL_TOL), ("max_water_salt_residual", WITHDRAWAL_TOL),
        ("max_withdrawal_water_residual_pl", WITHDRAWAL_TOL),
        ("max_withdrawal_ligand_residual", WITHDRAWAL_TOL),
        ("water_balance_error_pl", WATER_LEDGER_TOL_PL),
    ):
        if abs(_numeric(intervention.get(field), field)) > tolerance:
            failures.append(f"withdrawal failed {field}")
    for field in ("removed_water_pl", "removed_ligand"):
        observed = math.fsum(_numeric(event.get(field), field) for event in events)
        if abs(observed - intervention[field]) > WITHDRAWAL_TOL:
            failures.append(f"event total disagrees with {field}")
    return dict(failures=failures, max_body_plateau_error_pl=plateau_gap,
                end_body_volume_pl=final["body_volume_pl"], intervention=intervention)


def _audit_rescue(run, roots, start, stop, step):
    trace = run.get("transport") or {}
    failures = []
    if (trace.get("target_only") is not True or sorted(trace.get("cells") or []) != roots
            or trace.get("interval_count") != round((stop - start) / step)
            or abs(_numeric(trace.get("first"), "replay start") - start) > TIME_TOL
            or abs(_numeric(trace.get("last"), "replay stop") - stop) > TIME_TOL):
        failures.append("ligand replay did not cover exactly the registered lineage and time window")
    if abs(_numeric(trace.get("max_replay_error"), "exogenous ligand replay error")) > REPLAY_TOL:
        failures.append("exogenous ligand replay differs from the control tape")
    return dict(failures=failures, transport=trace)


def _max_marker_delta(a, b):
    return max(abs(a[key] - b[key]) for key in ("nanog", "gata6"))


def _audit_sham(control, sham):
    pairs = list(zip(control, sham, strict=True))
    marker = water = outside = face = 0.0
    states = 0
    for (summary, a), (restart, b) in pairs:
        marker = max(marker, max(_max_marker_delta(a[k], b[k]) for k in a))
        water = max(water, abs(summary["water_pl"] - restart["water_pl"]),
                    abs(summary["body_volume_pl"] - restart["body_volume_pl"]))
        outside = max(outside, max(abs(a[k]["outside"] - b[k]["outside"]) for k in a))
        face = max(face, max(abs(a[k]["face"] - b[k]["face"]) for k in a))
        states += sum(any(a[k][name] != b[k][name] for name in ("label", "tissue", "inside")) for k in a)
    ok = marker <= MARKER_TOL and water <= BODY_TOL_PL and states == 0
    return dict(passed=ok, max_marker_delta=marker, max_water_or_body_delta_pl=water,
                categorical_cell_sample_differences=states,
                max_exterior_face_delta_um2=outside, max_cavity_face_delta_um2=face)


def _summary_for_cells(cells, face_area):
    return dict(mean_nanog=fmean(c["nanog"] for c in cells), mean_gata6=fmean(c["gata6"] for c in cells),
                unresolved_fraction=fmean(c["label"] == 0 for c in cells),
                nanog_high_fraction=fmean(c["label"] == 1 for c in cells),
                gata6_high_fraction=fmean(c["label"] == -1 for c in cells),
                inside_fraction=fmean(c["inside"] for c in cells),
                icm_fraction=fmean(c["tissue"] == "I" for c in cells),
                lining_fraction=fmean(c["inside"] and c["face"] > face_area for c in cells))


def _readout(observation, roots, face_area):
    row, cells = observation
    families = {root: [(a, c) for a, c in cells.items() if a.startswith(root)] for root in roots}
    if any(not family for family in families.values()):
        raise ValueError(f"A checkpoint lineage is absent at t={row['t']}")
    per_root = {root: dict(_summary_for_cells([c for _, c in family], face_area),
                           addresses=sorted(a for a, _ in family)) for root, family in families.items()}
    averages = {key: fmean(family[key] for family in per_root.values()) for key in READOUTS}
    return dict(t=row["t"], water_pl=row["water_pl"], body_volume_pl=row.get("body_volume_pl"),
                all_inside=sum(c["inside"] for c in cells.values()),
                all_icm=sum(c["tissue"] == "I" for c in cells.values()),
                descendants=sum(len(family) for family in families.values()),
                root_average=averages, per_root=per_root)


def _effect(first, second, step):
    def pair(a, b):
        return {k: b["root_average"][k] - a["root_average"][k] for k in READOUTS}

    pairs = [pair(a, b) for a, b in zip(first, second, strict=True)]
    duration = first[-1]["t"] - first[0]["t"]
    mean = {k: step * math.fsum((a[k] + b[k]) * 0.5 for a, b in zip(pairs, pairs[1:])) / duration
            for k in READOUTS}
    return dict(time_average=mean, at_stop=pairs[-1])


def score_panel(control, sham, deflation, rescue, *, step, start=START, stop=STOP,
                face_area=FACE_AREA_UM2, target=TARGET_BODY_PL):
    """Report effects and their qualification gates for one history at one step."""
    if (step <= 0 or stop <= start or abs(round((stop - start) / step) * step - (stop - start)) > TIME_TOL):
        raise ValueError("The scoring window must contain a whole number of positive time steps")
    result = dict(seed=control.get("seed") if control is not None else None,
                  step=step, start=start, stop=stop, target_body_pl=target,
                  status="incomplete", qualified=False)
    runs = dict(zip(ARMS, (control, sham, deflation, rescue), strict=True))
    if control is not None and _at(control["rows"], start) is not None:
        try:
            result["checkpoint"] = census(control, start=start, face_area=face_area)
        except (TypeError, KeyError, ValueError) as error:
            return dict(result, status="unqualified", failures=[str(error)])
    if missing := [name for name, run in runs.items() if run is None]:
        return dict(result, missing_arms=missing)
    result["status"] = "unqualified"
    try:
        windows = {name: _window(run, start, stop, step) for name, run in runs.items()}
        anchor = windows["control"][0]
        roots = result["checkpoint"]["cohort_roots"]
        if not roots:
            return dict(result, failures=["no eligible unresolved, anatomically inside and lining cells"])
        for name, observations in windows.items():
            if observations[0] != anchor:
                raise ValueError(f"{name} checkpoint observations differ from the uninterrupted control")
            if any(cells.keys() != native_cells.keys() for (_, cells), (_, native_cells) in
                   zip(observations, windows["control"], strict=True)):
                raise ValueError(f"{name} has unmatched descendant addresses at a common time")

        checks = {name: _audit(run, stop) for name, run in runs.items()}
        failures = [f"{name}: {failure}" for name, audit in checks.items() for failure in audit["failures"]]
        restart = _audit_sham(windows["control"], windows["sham"])
        if not restart["passed"]:
            failures.append("restart sham did not reproduce uninterrupted marker and geometry readouts")
        withdrawals = {name: _audit_deflation(runs[name], windows[name], target) for name in ("deflation", "rescue")}
        failures.extend(f"{name}: {error}" for name, audit in withdrawals.items() for error in audit["failures"])
        ligand = _audit_rescue(rescue, roots, start, stop, step)
        failures.extend(ligand["failures"])
        body_gap = max(abs(a[0]["body_volume_pl"] - b[0]["body_volume_pl"])
                       for a, b in zip(windows["deflation"], windows["rescue"], strict=True))
        total_water_gap = max(abs(a[0]["water_pl"] - b[0]["water_pl"])
                             for a, b in zip(windows["deflation"], windows["rescue"], strict=True))
        if body_gap > BODY_TOL_PL:
            failures.append("deflation and rescue cavity volumes differ")
        if windows["sham"][-1][0]["body_volume_pl"] <= target + BODY_TOL_PL:
            failures.append("sham does not have a larger cavity at the primary endpoint")

        readouts = {name: [_readout(item, roots, face_area) for item in window]
                    for name, window in windows.items()}
        followups = {name: _at(run["rows"], FOLLOWUP) for name, run in runs.items()}
        followup = None
        if all(row is not None for row in followups.values()):
            if all(set(row["addresses"]) == set(followups["control"]["addresses"]) for row in followups.values()):
                followup = {name: _readout((row, _cells(row)), roots, face_area) for name, row in followups.items()}
            else:
                followup = dict(qualified=False, reason="unmatched addresses at the secondary endpoint")

        return dict(result, status="unqualified" if failures else "qualified", qualified=not failures,
                    failures=failures, audits=dict(runs=checks, restart_sham=restart, withdrawals=withdrawals,
                                                   ligand_replay=ligand, max_matched_body_gap_pl=body_gap,
                                                   max_matched_total_water_gap_pl=total_water_gap),
                    effects=dict(deflation_minus_sham=_effect(readouts["sham"], readouts["deflation"], step),
                                 rescue_minus_deflation=_effect(readouts["deflation"], readouts["rescue"], step),
                                 rescue_minus_sham=_effect(readouts["sham"], readouts["rescue"], step)),
                    readouts=readouts, followup=followup)
    except (KeyError, TypeError, ValueError) as error:
        return dict(result, failures=[str(error)])


def _shared_readout(readout, roots):
    families = [readout["per_root"][root] for root in roots]
    average = {key: fmean(f[key] for f in families) for key in READOUTS}
    return dict(t=readout["t"], root_average=average,
                descendants=sum(len(f["addresses"]) for f in families),
                label_counts={kind: sum(round(len(f["addresses"]) * f[key]) for f in families)
                              for kind, key in (("N_high", "nanog_high_fraction"),
                                                ("G_high", "gata6_high_fraction"),
                                                ("unresolved", "unresolved_fraction"))})


def compare_step_panels(fine, quarter):
    """Repeat the numerical comparison on the same eligible roots at both steps."""
    result = dict(qualified=False, status="incomplete")
    if fine is None or quarter is None:
        return result
    if any(fine.get(k) != quarter.get(k) for k in ("seed", "start", "stop", "target_body_pl")):
        raise ValueError("Step panels do not describe the same history and perturbation")
    if abs(fine["step"] - 2 * quarter["step"]) > TIME_TOL:
        raise ValueError("Step panels do not differ by one halving")
    if not (fine["qualified"] and quarter["qualified"]):
        return dict(result, status="unqualified", reason="a single-step panel did not qualify")
    roots_fine, roots_quarter = (set(p["checkpoint"]["cohort_roots"]) for p in (fine, quarter))
    common = sorted(roots_fine & roots_quarter)
    result.update(common_roots=common, fine_only_roots=sorted(roots_fine - roots_quarter),
                  quarter_only_roots=sorted(roots_quarter - roots_fine))
    if not common:
        return dict(result, status="unqualified", reason="no common eligible roots")
    by_step = {}
    for key, panel in (("fine", fine), ("quarter", quarter)):
        rows = {a: [_shared_readout(r, common) for r in panel["readouts"][a]] for a in ARMS}
        by_step[key] = dict(step=panel["step"], endpoint={a: rows[a][-1] for a in ARMS},
                            effects=dict(deflation_minus_sham=_effect(rows["sham"], rows["deflation"], panel["step"]),
                                         rescue_minus_deflation=_effect(rows["deflation"], rows["rescue"], panel["step"])))
    gaps = {effect: {metric: {name: by_step["quarter"]["effects"][effect][metric][name] - fine_value
                              for name, fine_value in arm.items()}
                     for metric, arm in fine_effect.items()}
            for effect, fine_effect in by_step["fine"]["effects"].items()}
    return dict(result, qualified=True, status="compared", seed=fine["seed"],
                by_step=by_step, quarter_minus_fine_effect=gaps)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ARMS:
        parser.add_argument(f"--{name}", type=Path, required=name == "control")
    parser.add_argument("--step", type=float, default=0.0625)
    parser.add_argument("--out", type=Path)
    parser.add_argument("--census", action="store_true", help="Only read the branch cohort in the native history")
    args = parser.parse_args()
    if args.census:
        result = census(json.loads(args.control.read_text()))
    else:
        paths = [getattr(args, arm) for arm in ARMS]
        runs = [json.loads(path.read_text()) if path is not None and path.is_file() else None for path in paths]
        result = score_panel(*runs, step=args.step)
    rendered = json.dumps(result, indent=2, allow_nan=False) + "\n"
    if args.out is None:
        print(rendered, end="")
    else:
        args.out.write_text(rendered)


if __name__ == "__main__":
    main()
