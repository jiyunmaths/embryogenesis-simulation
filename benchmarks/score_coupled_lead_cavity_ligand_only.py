"""Compare matched ligand-only and proportional cavity withdrawals."""

import argparse
import json
import math
from pathlib import Path

from benchmarks import score_coupled_lead_cavity_icm as icm
from benchmarks import score_coupled_lead_cavity_withdrawal as withdrawal


UNTREATED = withdrawal.UNTREATED
ARMS = (*UNTREATED, "deflation", "ligand-only")
DIRECT = "ligand_only_minus_deflation"


def _schedule_audit(deflation, ligand_only, start, stop, step):
    expected, observed = deflation["intervention"], ligand_only["intervention"]
    scheduled, events = expected["events"], observed["events"]
    wanted = [start + i * step for i in range(round((stop - start) / step) + 1)]
    failures = []
    if (observed.get("ligand_only") is not True or observed.get("native_pump_active") is not True
            or observed.get("start") != start or observed.get("stop") != stop
            or observed.get("target_water_pl") is not None or observed.get("failure") is not None
            or observed.get("source_body") != expected["body"]
            or observed.get("source_target_water_pl") != expected["target_water_pl"]):
        failures.append("The ligand-only ledger does not identify the registered native-pump intervention")
    if not len(scheduled) == len(events) == len(wanted):
        return dict(failures=failures + ["The withdrawal schedule must include every event on the registered grid"],
                    expected_events=len(scheduled), ligand_only_events=len(events), grid_events=len(wanted))

    checks = dict(max_event_ligand_difference=0., max_event_ligand_balance_error=0., max_declared_amount_error=0.,
                  max_event_water_change_pl=0., max_ligand_total_error=0.)
    amounts = []
    for i, (source, event, time) in enumerate(zip(scheduled, events, wanted, strict=True)):
        phase = "branch_start" if i == 0 else "before_mechanical_refit"
        for item in (source, event):
            if item["phase"] != phase or abs(icm._numeric(item["t"], "withdrawal time") - time) > icm.TIME_TOL:
                failures.append(f"Wrong phase or time at withdrawal event {i}")
                break
        if event["body"] != observed["body"] or event["body"] != source["body"]:
            failures.append(f"Withdrawal event {i} used a different cavity body")
        if event["source_event"] != i or abs(icm._numeric(event["source_t"], "source time") - time) > icm.TIME_TOL:
            failures.append(f"Withdrawal event {i} did not record the corresponding source event")
        removed = icm._numeric(event["removed_ligand"], "actual removed ligand")
        demand = icm._numeric(source["removed_ligand"], "registered ligand withdrawal")
        requested = icm._numeric(event["requested_ligand"], "requested ligand")
        applied = icm._numeric(event["applied_ligand"], "applied ligand")
        before = icm._numeric(event["ligand_before"], "ligand before withdrawal")
        after = icm._numeric(event["ligand_after"], "ligand after withdrawal")
        water_before = icm._numeric(event["water_before_pl"], "water before withdrawal")
        water_after = icm._numeric(event["water_after_pl"], "water after withdrawal")
        if min(removed, demand, before, after, requested, applied) < 0 or min(water_before, water_after) <= 0:
            failures.append(f"Invalid inventory at withdrawal event {i}")
        if icm._numeric(event["removed_water_pl"], "event water removed") != 0:
            failures.append(f"The ligand-only arm removed water at event {i}")
        checks["max_event_ligand_difference"] = max(checks["max_event_ligand_difference"], abs(removed - demand))
        checks["max_declared_amount_error"] = max(checks["max_declared_amount_error"], abs(requested - demand),
                                                  abs(applied - removed))
        checks["max_event_ligand_balance_error"] = max(checks["max_event_ligand_balance_error"],
                                                      abs(before - after - removed))
        checks["max_event_water_change_pl"] = max(checks["max_event_water_change_pl"], abs(water_before - water_after))
        amounts.append(removed)
    total = math.fsum(amounts)
    totals = [expected["removed_ligand"]] + [observed[k] for k in ("removed_ligand", "requested_ligand", "applied_ligand")]
    checks["max_ligand_total_error"] = max(abs(total - icm._numeric(value, "recorded total ligand")) for value in totals)
    if any(error > icm.WITHDRAWAL_TOL for error in checks.values()):
        failures.append("The ligand-only withdrawal differs from the absolute schedule or fails event conservation")
    if icm._numeric(observed["removed_water_pl"], "total water removed") != 0:
        failures.append("The ligand-only arm reports nonzero net water withdrawal")
    return dict(failures=failures, expected_events=len(scheduled), ligand_only_events=len(events),
                expected_total_ligand=expected["removed_ligand"], observed_total_ligand=total, **checks)


def _water_course(windows):
    """Compare cavity and whole-tissue water at every stored time."""
    return {
        arm: {
            key: max(abs(icm._numeric(a[key], key) - icm._numeric(b[key], key))
                     for (a, _), (b, _) in zip(windows[arm], windows["ligand-only"], strict=True))
            for key in ("body_volume_pl", "water_pl")
        } for arm in UNTREATED
    }


def _effects(readouts, step):
    # The withdrawal scorer compares two arms with identical baselines. Here
    # the second arm is ligand-only rather than the original retained arm.
    effects = withdrawal._effects(dict(readouts, retained=readouts["ligand-only"]), step)
    effects["comparison_vs_untreated"] = effects.pop("withdrawal_vs_untreated")
    comparisons = effects["comparison_vs_untreated"]
    comparisons["ligand-only"] = comparisons.pop("retained")
    effects[DIRECT] = effects.pop("retained_minus_deflation")
    for time, metrics in effects["primary"].items():
        for marker, entries in metrics.items():
            ligand = entries["ligand-only"] = entries.pop("retained")
            direct = entries[DIRECT] = entries.pop("retained_minus_deflation")
            original = entries["deflation"]
            span = effects["max_untreated_pair_gap"][time][marker]
            direction = original["direction_beyond_repeat_span"]
            entries["comparison"] = dict(
                same_direction_beyond_repeat_span=bool(direction and direction == ligand["direction_beyond_repeat_span"]),
                ligand_only_fraction_of_deflation_effect=(ligand["estimate"] / original["estimate"] if direction else None),
                ligand_only_minus_deflation=direct["estimate"],
                absolute_difference=abs(direct["estimate"]),
                difference_within_repeat_span=abs(direct["estimate"]) <= max(span, icm.MARKER_TOL),
            )
    return effects


def _endpoint_labels(windows, roots):
    end = {arm: window[-1][1] for arm, window in windows.items()}
    references = [(base, arm) for base in UNTREATED for arm in ARMS[-2:]] + [("deflation", "ligand-only")]
    return {
        address: {f"{arm}_minus_{base}": dict(
            labels=[end[base][address]["label"], end[arm][address]["label"]],
            nanog=end[arm][address]["nanog"] - end[base][address]["nanog"],
            gata6=end[arm][address]["gata6"] - end[base][address]["gata6"],
        ) for base, arm in references}
        for address in sorted(end["control"]) if address.startswith(tuple(roots))
    }


def score_panel(control, sham, sham_repeat, deflation, ligand_only, *, step,
                start=icm.START, stop=icm.STOP, face_area=icm.FACE_AREA_UM2,
                target=icm.TARGET_BODY_PL):
    """Score a matched history, separating numerical and strict-sham checks."""
    if not all(math.isfinite(v) for v in (step, start, stop)) or step <= 0 or stop <= start:
        raise ValueError("The scoring window and step must be finite and positive")
    if abs(round((stop - start) / step) * step - (stop - start)) > icm.TIME_TOL:
        raise ValueError("The scoring window must contain a whole number of steps")
    runs = dict(zip(ARMS, (control, sham, sham_repeat, deflation, ligand_only), strict=True))
    seed = control.get("seed") if control is not None else None
    result = dict(seed=seed, step=step, start=start, stop=stop, face_area_um2=face_area,
                  target_body_pl=target, status="incomplete", qualified=False)
    try:
        if control is not None:
            result["checkpoint"] = icm.census(control, start=start, face_area=face_area)
        if missing := [arm for arm, run in runs.items() if run is None]:
            return dict(result, missing_arms=missing)
        checkpoint = control["checkpoint_sha256"]
        if not checkpoint or any(run["checkpoint_sha256"] != checkpoint for run in runs.values()):
            raise ValueError("The arms do not share a checkpoint")
        roots = result["checkpoint"]["cohort_roots"]
        if not roots:
            raise ValueError("No unresolved inside ICM roots with cavity contact at the checkpoint")
        windows = {arm: icm._window(run, start, stop, step) for arm, run in runs.items()}
        audits, failures = {}, []
        for arm, run in runs.items():
            if (run["seed"], run["dt"], run["arm"]) != (seed, step, arm):
                raise ValueError(f"{arm} has a different seed, step or arm name")
            if (run["device"], run["backend"]) != (control["device"], control["backend"]):
                raise ValueError(f"{arm} used a different backend")
            rows = windows[arm]
            if rows[0] != windows["control"][0] or sorted(run["cohort"]) != roots:
                raise ValueError(f"{arm} has a different checkpoint or fixed cohort")
            if any(cells.keys() != base.keys() for (_, cells), (_, base) in zip(rows, windows["control"], strict=True)):
                raise ValueError(f"{arm} has unmatched descendant addresses")
            audit = audits[arm] = icm._audit(run, stop)
            audit["max_crossing"] = max(icm._numeric(row["crossing"], "cavity crossing count") for row, _ in rows)
            audit["max_sampled_exterior_cavity_share"] = max(icm._numeric(row["cavity_open"], "cavity exterior share")
                                                            for row, _ in rows)
            if audit["max_crossing"] != 0:
                audit["failures"].append("The cavity crossed the exterior in the score window")
            if arm in UNTREATED and run["intervention"] is not None:
                audit["failures"].append("Untreated run has an intervention")
            failures.extend(f"{arm}: {issue}" for issue in audit["failures"])

        deflation_audit = withdrawal._withdrawal_audit(deflation, windows["deflation"], target, "deflation")
        schedule = _schedule_audit(deflation, ligand_only, start, stop, step)
        water = _water_course(windows)
        failures.extend(deflation_audit["failures"] + schedule["failures"])
        if any(gap > icm.BODY_TOL_PL for gaps in water.values() for gap in gaps.values()):
            failures.append("Ligand-only cavity or total water differs from the untreated course")
        if windows["control"][-1][0]["body_volume_pl"] <= target + icm.BODY_TOL_PL:
            failures.append("The untreated cavity does not exceed the deflation cap at the endpoint")
        restart = {arm: icm._audit_sham(windows["control"], windows[arm]) for arm in UNTREATED[1:]}
        strict = all(check["passed"] for check in restart.values())
        readouts = {arm: [icm._readout(row, roots, face_area) for row in rows] for arm, rows in windows.items()}
        return dict(result, status="unqualified" if failures else "scored", qualified=not failures,
                    effect_status="unqualified" if failures else "eligible" if strict else "exploratory",
                    failures=failures, original_strict_sham_passed=restart["sham"]["passed"], both_strict_shams_passed=strict,
                    audits=dict(runs=audits, restart_shams=restart, proportional_deflation=deflation_audit,
                                matched_ligand_schedule=schedule, untreated_water_course_max_gap_pl=water),
                    effects=_effects(readouts, step), endpoint_address_contrasts=_endpoint_labels(windows, roots),
                    readouts=readouts)
    except (KeyError, TypeError, ValueError, ZeroDivisionError) as error:
        return dict(result, status="unqualified", failures=[str(error)])


def compare_step_panels(fine, quarter):
    """Repeat the endpoint and time-average comparisons on common roots."""
    result = dict(status="incomplete", qualified=False)
    if fine is None or quarter is None:
        return result
    keys = ("seed", "start", "stop", "face_area_um2", "target_body_pl")
    if any(fine.get(key) != quarter.get(key) for key in keys) or abs(fine["step"] - 2 * quarter["step"]) > icm.TIME_TOL:
        raise ValueError("The step panels must describe the same experiment with halved timesteps")
    result["seed"] = fine["seed"]
    if not (fine["qualified"] and quarter["qualified"]):
        return dict(result, status="unqualified", reason="A single-step panel did not qualify")
    a, b = (set(panel["checkpoint"]["cohort_roots"]) for panel in (fine, quarter))
    common = sorted(a & b)
    result.update(common_roots=common, fine_only_roots=sorted(a - b), quarter_only_roots=sorted(b - a))
    if not common:
        return dict(result, status="unqualified", reason="No shared qualifying roots across steps")

    by_step = {}
    for name, panel in (("fine", fine), ("quarter", quarter)):
        rows = {arm: [icm._shared_readout(r, common) for r in panel["readouts"][arm]] for arm in ARMS}
        addresses = {a: item for a, item in panel["endpoint_address_contrasts"].items() if a.startswith(tuple(common))}
        by_step[name] = dict(step=panel["step"], endpoint={arm: series[-1] for arm, series in rows.items()},
                             endpoint_address_contrasts=addresses, effects=_effects(rows, panel["step"]))
    checks = {}
    for time in withdrawal.TIMES:
        checks[time] = {}
        for marker in withdrawal.MARKERS:
            a, b = (d["effects"]["primary"][time][marker] for d in by_step.values())
            signs = {arm: [v[arm]["direction_beyond_repeat_span"] for v in (a, b)] for arm in (*ARMS[-2:], DIRECT)}
            primary = signs["deflation"] + signs["ligand-only"]
            checks[time][marker] = dict(directions_beyond_repeat_span=signs,
                                       both_arms_same_direction_at_both_steps=primary[0] != 0 and len(set(primary)) == 1,
                                       difference_within_repeat_span_at_both_steps=all(
                                           v["comparison"]["difference_within_repeat_span"] for v in (a, b)),
                                       absolute_differences=[v["comparison"]["absolute_difference"] for v in (a, b)])
    strict = fine["both_strict_shams_passed"] and quarter["both_strict_shams_passed"]
    return dict(result, status="compared", qualified=True, both_steps_passed_strict_shams=strict,
                effect_status="eligible" if strict else "exploratory", by_step=by_step, primary_checks=checks)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, help="Folder with the four preserved source arms")
    parser.add_argument("--ligand-only", type=Path)
    parser.add_argument("--step", type=float, required=True)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    paths = [args.folder / f"{arm}.json" for arm in ARMS[:-1]] + [args.ligand_only or args.folder / "ligand-only.json"]
    runs = [json.loads(path.read_text()) if path.is_file() else None for path in paths]
    output = json.dumps(score_panel(*runs, step=args.step), indent=2, allow_nan=False) + "\n"
    if args.out:
        args.out.write_text(output)
    else:
        print(output, end="")


if __name__ == "__main__":
    main()
