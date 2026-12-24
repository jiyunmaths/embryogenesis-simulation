"""Score cavity withdrawal with and without removal of lumen ligand."""

import argparse
from itertools import combinations
import json
import math
from pathlib import Path
from statistics import fmean

from benchmarks import score_coupled_lead_cavity_icm as icm


ARMS = ("control", "sham", "sham-repeat", "deflation", "retained")
UNTREATED = ARMS[:3]
WITHDRAWALS = ARMS[3:]
CONTRASTS = (*WITHDRAWALS, "retained_minus_deflation")
MARKERS = ("mean_nanog", "mean_gata6")
TIMES = ("at_stop", "time_average")


def _direction(lower, upper):
    if lower > icm.MARKER_TOL:
        return 1
    if upper < -icm.MARKER_TOL:
        return -1
    return 0


def _effects(readouts, step):
    """Expand the contrast range by the largest untreated pairwise gap."""
    null = {
        f"{second}_minus_{first}": icm._effect(readouts[first], readouts[second], step)
        for first, second in combinations(UNTREATED, 2)
    }
    versus = {
        arm: {base: icm._effect(readouts[base], readouts[arm], step) for base in UNTREATED}
        for arm in WITHDRAWALS
    }
    direct = icm._effect(readouts["deflation"], readouts["retained"], step)
    primary, repeat_span = {}, {}
    for time in TIMES:
        repeat_span[time] = {
            marker: max(abs(value[time][marker]) for value in null.values()) for marker in MARKERS
        }
        primary[time] = {}
        for marker, span in repeat_span[time].items():
            contrasts_by_arm = {}
            for arm in WITHDRAWALS:
                contrasts = {base: versus[arm][base][time][marker] for base in UNTREATED}
                contrasts_by_arm[arm] = (fmean(contrasts[base] for base in UNTREATED[1:]),
                                         list(contrasts.values()))
            direct_effect = direct[time][marker]
            contrasts_by_arm["retained_minus_deflation"] = (direct_effect, [direct_effect])
            primary[time][marker] = {}
            for name, (estimate, values) in contrasts_by_arm.items():
                lower, upper = min(values) - span, max(values) + span
                primary[time][marker][name] = dict(
                    estimate=estimate,
                    observed_contrast_range=[min(values), max(values)],
                    empirical_band=[lower, upper],
                    direction_beyond_repeat_span=_direction(lower, upper),
                )
    return dict(primary=primary, untreated_pairs=null, max_untreated_pair_gap=repeat_span,
                withdrawal_vs_untreated=versus, retained_minus_deflation=direct,
                direction_floor=icm.MARKER_TOL,
                uncertainty="Empirical repeat span, using three untreated runs per history and step.")


def _withdrawal_audit(run, window, target, arm):
    audit = icm._audit_deflation(run, window, target)
    ledger = audit["intervention"]
    ligand = icm._numeric(ledger["removed_ligand"], "total removed ligand")
    events = ledger["events"]
    losses = [icm._numeric(event["removed_ligand"], "event removed ligand") for event in events]
    if arm == "retained" and (ligand != 0 or any(losses)):
        audit["failures"].append("retained arm removed lumen ligand")
    if arm == "deflation" and (ligand <= 0 or any(amount < 0 for amount in losses)):
        audit["failures"].append("deflation did not remove positive lumen ligand")
    for kind, before, after, removed in (
        ("water", "water_before_pl", "water_after_pl", "removed_water_pl"),
        ("ligand", "ligand_before", "ligand_after", "removed_ligand"),
    ):
        maximum_error = max((abs(icm._numeric(event[before], before) - icm._numeric(event[after], after)
                                 - icm._numeric(event[removed], removed)) for event in events), default=0.)
        audit[f"max_event_{kind}_balance_error"] = maximum_error
        if maximum_error > icm.WITHDRAWAL_TOL:
            audit["failures"].append(f"Recorded {kind} does not balance across individual withdrawals")
    if arm == "deflation" and events:
        error = max(abs(event["removed_ligand"] - event["ligand_before"] * event["removed_water_pl"]
                        / event["water_before_pl"]) for event in events)
        audit["max_proportional_ligand_error"] = error
        if error > icm.WITHDRAWAL_TOL:
            audit["failures"].append("Deflation did not withdraw ligand in proportion to water")
    return audit


def _endpoint_addresses(windows, roots):
    end = {arm: window[-1][1] for arm, window in windows.items()}
    comparisons = [(base, arm) for arm in WITHDRAWALS for base in UNTREATED[1:]]
    comparisons.append(("deflation", "retained"))
    return {
        address: {f"{arm}_minus_{base}": {
            "nanog": end[arm][address]["nanog"] - end[base][address]["nanog"],
            "gata6": end[arm][address]["gata6"] - end[base][address]["gata6"],
            "labels": [end[base][address]["label"], end[arm][address]["label"]],
        } for base, arm in comparisons}
        for address in sorted(end["control"]) if address.startswith(tuple(roots))
    }


def score_panel(control, sham, sham_repeat, deflation, retained, *, step,
                start=icm.START, stop=icm.STOP, face_area=icm.FACE_AREA_UM2,
                target=icm.TARGET_BODY_PL):
    """Score one matched history and step on the control's fixed ICM cohort."""
    if not all(math.isfinite(v) for v in (step, start, stop)) or step <= 0 or stop <= start:
        raise ValueError("The scoring window and step must be finite and positive")
    if abs(round((stop - start) / step) * step - (stop - start)) > icm.TIME_TOL:
        raise ValueError("The scoring window must contain a whole number of steps")
    runs = dict(zip(ARMS, (control, sham, sham_repeat, deflation, retained), strict=True))
    result = dict(seed=control.get("seed") if control is not None else None, step=step,
                  start=start, stop=stop, face_area_um2=face_area, target_body_pl=target,
                  status="incomplete", qualified=False)
    try:
        if control is not None:
            result["checkpoint"] = icm.census(control, start=start, face_area=face_area)
        if missing := [arm for arm, run in runs.items() if run is None]:
            return dict(result, missing_arms=missing)
        result["status"] = "unqualified"
        checkpoint_hash = control.get("checkpoint_sha256")
        if not checkpoint_hash or any(run.get("checkpoint_sha256") != checkpoint_hash for run in runs.values()):
            raise ValueError("Arms lack a common checkpoint hash")
        for arm, run in runs.items():
            if (run.get("seed"), run.get("dt"), run.get("arm")) != (result["seed"], step, arm):
                raise ValueError(f"{arm} has a different history, timestep or recorded arm name")
            if (run.get("device"), run.get("backend")) != (control.get("device"), control.get("backend")):
                raise ValueError(f"{arm} was computed on a different backend")

        windows = {arm: icm._window(run, start, stop, step) for arm, run in runs.items()}
        anchor = windows["control"][0]
        roots = result["checkpoint"]["cohort_roots"]
        if not roots:
            raise ValueError("No unresolved, strictly inside, cavity-facing ICM roots at restart")
        for arm, observed in windows.items():
            if observed[0] != anchor or sorted(runs[arm].get("cohort", [])) != roots:
                raise ValueError(f"{arm} has different checkpoint observations or fixed roots")
            if any(cells.keys() != native.keys() for (_, cells), (_, native) in
                   zip(observed, windows["control"], strict=True)):
                raise ValueError(f"{arm} has unmatched descendants at a common time")

        audits = {arm: icm._audit(run, stop) for arm, run in runs.items()}
        failures = [f"{arm}: {issue}" for arm, audit in audits.items() for issue in audit["failures"]]
        for arm, rows in windows.items():
            audit = audits[arm]
            audit["max_crossings"] = max(icm._numeric(row["crossing"], "crossing") for row, _ in rows)
            audit["max_sampled_exterior_cavity_share"] = max(icm._numeric(row["cavity_open"], "cavity_open")
                                                            for row, _ in rows)
            if audit["max_crossings"] != 0:
                failures.append(f"{arm}: cavity crossing during the scored interval")
        restart = {
            arm: icm._audit_sham(windows["control"], windows[arm]) for arm in UNTREATED[1:]
        }
        strict = all(check["passed"] for check in restart.values())
        for arm in UNTREATED:
            if runs[arm].get("intervention") is not None:
                failures.append(f"{arm}: untreated run has an intervention record")
            if windows[arm][-1][0]["body_volume_pl"] <= target + icm.BODY_TOL_PL:
                failures.append(f"{arm}: the untreated cavity does not exceed the cap at the endpoint")

        withdrawals = {arm: _withdrawal_audit(runs[arm], windows[arm], target, arm) for arm in WITHDRAWALS}
        failures += [f"{arm}: {issue}" for arm, audit in withdrawals.items() for issue in audit["failures"]]
        pairs = list(zip(windows["deflation"], windows["retained"], strict=True))
        body_gap = max(abs(a[0]["body_volume_pl"] - b[0]["body_volume_pl"]) for a, b in pairs)
        if body_gap > icm.BODY_TOL_PL:
            failures.append("The two withdrawal arms have different dominant cavity volumes")
        total_water_gap = max(abs(a[0]["water_pl"] - b[0]["water_pl"]) for a, b in pairs)
        readouts = {arm: [icm._readout(row, roots, face_area) for row in observed]
                    for arm, observed in windows.items()}
        return dict(result, status="unqualified" if failures else "scored", qualified=not failures,
                    failures=failures, original_strict_sham_passed=restart["sham"]["passed"],
                    both_strict_shams_passed=strict,
                    effect_status="unqualified" if failures else "eligible" if strict else "exploratory",
                    audits=dict(runs=audits, restart_shams=restart, withdrawals=withdrawals,
                                max_matched_body_gap_pl=body_gap, max_total_water_gap_pl=total_water_gap),
                    effects=_effects(readouts, step), endpoint_address_contrasts=_endpoint_addresses(windows, roots),
                    readouts=readouts)
    except (KeyError, TypeError, ValueError, ZeroDivisionError) as error:
        return dict(result, status="unqualified", failures=[str(error)])


def compare_step_panels(fine, quarter):
    """Compare effect directions on the intersection of eligible roots by history."""
    result = dict(qualified=False, status="incomplete")
    if fine is None or quarter is None:
        return result
    keys = ("seed", "start", "stop", "face_area_um2", "target_body_pl")
    if any(fine.get(key) != quarter.get(key) for key in keys):
        raise ValueError("Step panels describe different histories or perturbations")
    if abs(fine["step"] - 2 * quarter["step"]) > icm.TIME_TOL:
        raise ValueError("Step panels must differ by a single halving")
    result["seed"] = fine["seed"]
    if not (fine["qualified"] and quarter["qualified"]):
        return dict(result, status="unqualified", reason="A single-step panel did not qualify")

    roots_a, roots_b = (set(panel["checkpoint"]["cohort_roots"]) for panel in (fine, quarter))
    common = sorted(roots_a & roots_b)
    result.update(common_roots=common, fine_only_roots=sorted(roots_a - roots_b),
                  quarter_only_roots=sorted(roots_b - roots_a), root_union_count=len(roots_a | roots_b))
    if not common:
        return dict(result, status="unqualified", reason="No eligible roots overlap between steps")

    by_step = {}
    for name, panel in (("fine", fine), ("quarter", quarter)):
        rows = {arm: [icm._shared_readout(r, common) for r in panel["readouts"][arm]] for arm in ARMS}
        by_step[name] = dict(step=panel["step"], endpoint={arm: v[-1] for arm, v in rows.items()},
                             effects=_effects(rows, panel["step"]),
                             original_strict_sham_passed=panel["original_strict_sham_passed"],
                             both_strict_shams_passed=panel["both_strict_shams_passed"])
    direction_checks = _compare_directions(by_step["fine"]["effects"], by_step["quarter"]["effects"])
    strict = all(panel["both_strict_shams_passed"] for panel in by_step.values())
    return dict(result, status="compared", qualified=True, by_step=by_step,
                both_steps_passed_strict_shams=strict, effect_status="eligible" if strict else "exploratory",
                primary_direction_checks=direction_checks)


def _compare_directions(fine, quarter):
    comparisons = {}
    for time in TIMES:
        comparisons[time] = {}
        for marker in MARKERS:
            comparisons[time][marker] = {}
            for name in CONTRASTS:
                a, b = (effect["primary"][time][marker][name] for effect in (fine, quarter))
                lo = min(a["empirical_band"][0], b["empirical_band"][0])
                hi = max(a["empirical_band"][1], b["empirical_band"][1])
                direction = _direction(lo, hi)
                comparisons[time][marker][name] = dict(
                    fine_estimate=a["estimate"], quarter_estimate=b["estimate"],
                    quarter_minus_fine=b["estimate"] - a["estimate"], empirical_band=[lo, hi],
                    estimate_signs_agree=a["estimate"] * b["estimate"] > 0,
                    direction_beyond_repeat_span_at_both_steps=direction,
                )
    return comparisons


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, help="Folder containing control.json and the matching arms")
    parser.add_argument("--step", type=float, required=True)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    paths = [args.folder / f"{arm}.json" for arm in ARMS]
    runs = [json.loads(path.read_text()) if path.is_file() else None for path in paths]
    scored = json.dumps(score_panel(*runs, step=args.step), indent=2, allow_nan=False) + "\n"
    if args.out:
        args.out.write_text(scored)
    else:
        print(scored, end="")


if __name__ == "__main__":
    main()
