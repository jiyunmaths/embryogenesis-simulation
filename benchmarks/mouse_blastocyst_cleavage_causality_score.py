"""Independently recount lineage exposure in the wet cleavage interventions."""

import argparse
from hashlib import sha256
import json
from math import isclose, isfinite
from pathlib import Path


OUT = Path("/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/") / "mouse-blastocyst-cleavage-causality-v1"
REFERENCE = OUT.with_name("mouse-blastocyst-cleavage-replay-v1")
HISTORIES = (1313, 1314)
ARMS = ("native", "no_cut", "local")
COHORTS = ("dry_32_inside", "pre_cleavage_inside")
WALL_CUTOFF = 1e-7
TIMESTEPS = (.0625, .03125)
NATIVE_CUTS = (9.5, 10.5)
DELAYED_CUTS = (9.75, 10.75)


def lineage_state(addresses, inside, roots):
    if len(addresses) != len(inside) or len(set(addresses)) != len(addresses):
        raise ValueError("Cell addresses and coverage flags do not align")
    if len(roots) != len(set(roots)) or any(a != b and b.startswith(a) for a in roots for b in roots):
        raise ValueError("Cohort roots overlap")
    descendants = {root: {a: covered for a, covered in zip(addresses, inside, strict=True)
                          if a.startswith(root)} for root in roots}
    if any(not cells for cells in descendants.values()):
        raise ValueError("A cohort root has no living descendant")
    return descendants


def summarize_state(state):
    cells = {a: covered for group in state.values() for a, covered in group.items()}
    return dict(inside=sum(cells.values()), descendants=len(cells),
                covered_roots=sorted(root for root, group in state.items() if all(group.values())),
                exposed=sorted(a for a, covered in cells.items() if not covered))


def snapshot(frame, roots, *, cut=False):
    addresses = frame["addresses"]
    if cut:
        areas = frame["outer"]
        if any(not isfinite(area) or area < 0. for area in areas):
            raise ValueError("Invalid exterior areas at a cleavage refit")
        inside = [area <= WALL_CUTOFF for area in areas]
    else:
        mask = frame["inner"]
        if set(mask) - {"0", "1"} or len(addresses) != frame["n"] or len(addresses) != len(frame["labels"]):
            raise ValueError("Invalid saved cell snapshot")
        inside = [flag == "1" for flag in mask]
    counts = summarize_state(lineage_state(addresses, inside, roots))
    return counts, dict(zip(addresses, inside, strict=True))


def dividing_cells(before, after):
    missing = set(before) - set(after)
    expected = {a + bit for a in missing for bit in "01"}
    if expected != set(after) - set(before):
        raise ValueError("A cleavage frame contains an unexpected address transition")
    return sorted(missing)


def division_event(t, roots, frame_before, frame_after):
    prior, was_inside = snapshot(frame_before, roots)
    current, is_inside = snapshot(frame_after, roots, cut=True)
    mothers = dividing_cells(was_inside, is_inside)
    exposed = [a for a in current["exposed"] if was_inside.get(a, was_inside.get(a[:-1], False))]
    return dict(t=t, dividing_mothers=mothers,
                lost_roots=sorted(set(prior["covered_roots"]) - set(current["covered_roots"])),
                recovered_roots=sorted(set(current["covered_roots"]) - set(prior["covered_roots"])),
                newly_exposed_undivided=sorted(a for a in exposed if a in was_inside),
                newly_exposed_daughters=sorted(a for a in exposed if a not in was_inside),
                before=prior, after=current)


def coverage_change(first, last):
    return dict(lost=sorted(set(first["covered_roots"]) - set(last["covered_roots"])),
                recovered=sorted(set(last["covered_roots"]) - set(first["covered_roots"])))


def arm_quality(arm):
    budget = arm["budget"]
    finite = all(isfinite(x) for x in (budget["residual_abs"], budget["influx"], budget["efflux"],
                                      arm["envelope_error"], arm["ligand_error"], arm["max_cavity_exterior"]))
    return dict(solver=bool(arm["solver"] and finite
                            and 0. <= budget["residual_abs"] <= 1e-5 * (budget["influx"] - budget["efflux"]) + 1e-9
                            and 0. <= arm["envelope_error"] < 1e-9 and 0. <= arm["ligand_error"] < 1e-7),
                sampled_containment=(arm["max_cavity_exterior"] == 0. and not arm["pre_move_crossings"]
                                     and all(not row["crossing"] and row["body_count"] == 1 for row in arm["rows"])),
                accepted_relaxation=arm["accepted_relaxation"], proposed_relaxation=arm["proposed_relaxation"])


def recount_arm(arm):
    rows = arm["rows"]
    dt = arm["dt"]
    if not rows or dt <= 0.:
        raise ValueError("Missing trajectory or timestep")
    start = rows[0]["t"]
    if any(row["t"] != start + tick * dt for tick, row in enumerate(rows)):
        raise ValueError("Unexpected saved-frame spacing")
    by_time = {row["t"]: row for row in rows}
    if any(not isfinite(row["water_pl"]) or row["water_pl"] < 0. for row in rows):
        raise ValueError("Invalid cavity water inventory")
    cuts = {frame["t"]: frame for frame in arm["cuts"]}
    if len(cuts) != len(arm["cuts"]) or not cuts.keys() <= by_time.keys():
        raise ValueError("Unexpected saved cleavage event schedule")
    for row, following in zip(rows, rows[1:]):
        cut = cuts.get(row["t"])
        if following["addresses"] != (cut or row)["addresses"]:
            raise ValueError("A lineage transition disagrees with the saved cleavage event")
    recount = {}
    for name in COHORTS:
        roots = arm["cohorts"][name]
        frames = [dict(t=row["t"], **snapshot(row, roots)[0]) for row in rows]
        divisions = [division_event(t, roots, by_time[t], cut) for t, cut in sorted(cuts.items())]
        observations = [frame["covered_roots"] for frame in frames] + [cut["after"]["covered_roots"] for cut in divisions]
        always = sorted(set(roots).intersection(*map(set, observations)))
        recount[name] = dict(roots=sorted(roots), frames=frames, divisions=divisions,
                             always_covered=always, endpoint=frames[-1],
                             endpoint_change=coverage_change(frames[0], frames[-1]))
    return dict(quality=arm_quality(arm), cohorts=recount, birth_contacts=arm.get("birth_contacts"))


def compare(native, candidate, a, b):
    if (native["dt"] != candidate["dt"] or native["cohorts"] != candidate["cohorts"]
            or [row["t"] for row in native["rows"]] != [row["t"] for row in candidate["rows"]]):
        raise ValueError("Arms have different readout grids or fixed cohorts")
    first, common = native["rows"][0], candidate["rows"][0]
    if any(first[k] != common[k] for k in ("addresses", "inner", "labels", "water_pl", "exterior_area_um2")):
        raise ValueError("Arms disagree at the shared pre-cleavage checkpoint")
    waters = [abs(x["water_pl"] - y["water_pl"]) for x, y in zip(native["rows"], candidate["rows"], strict=True)]
    relative = {}
    for name in COHORTS:
        ca, cb = (arm["cohorts"][name] for arm in (a, b))
        checkpoints = {}
        for t in (*NATIVE_CUTS, *DELAYED_CUTS, ca["endpoint"]["t"]):
            before = next(row for row in ca["frames"] if row["t"] == t)
            after = next(row for row in cb["frames"] if row["t"] == t)
            checkpoints[f"{t:g}"] = dict(coverage_change(before, after), native=before, candidate=after)
        relative[name] = checkpoints
    early_water = max(delta for row, delta in zip(native["rows"], waters, strict=True) if row["t"] <= DELAYED_CUTS[0])
    return dict(maximum_matched_water_difference_pl=max(waters), endpoint_water_difference_pl=waters[-1],
                pre_delay_maximum_water_difference_pl=early_water, matched_cohort_checkpoints=relative)


def audit_contact_log(arm, name):
    by_time = {row["t"]: row for row in arm["rows"]}
    contacts = arm["birth_contacts"]
    if [entry["t"] for entry in contacts] != [cut["t"] for cut in arm["cuts"]]:
        raise ValueError("Contact measurements are out of step with birth frames")
    scale = 1. / 8. if name == "local" else 1.
    for entry, cut in zip(contacts, arm["cuts"], strict=True):
        before = by_time[entry["t"]]
        expected_mothers = dividing_cells(before["addresses"], cut["addresses"])
        if sorted(entry["mothers"]) != expected_mothers:
            raise ValueError("The contact log attaches to different dividing mothers")
        values = (entry[k] for k in ("area_l1_relative", "cavity_site_shift", "volume_error", "pump_water_pl"))
        if any(not isfinite(value) or value < 0. for value in values):
            raise ValueError("Invalid birth fit or contact diagnostic")
        if any(not isinstance(entry[k], int) or entry[k] < 0 for k in ("lost_edges", "gained_edges", "nudge_count")):
            raise ValueError("Invalid contact or correction count")
        ratios = entry["daughter_separation_over_native"]
        if len(ratios) != len(expected_mothers) or any(not isclose(ratio, scale, rel_tol=1e-10, abs_tol=1e-12)
                                                     for ratio in ratios):
            raise ValueError("The daughter displacement disagrees with the declared treatment")
        if abs(entry["pump_water_pl"] - before["water_pl"]) > 1e-6:
            raise ValueError("Water changes during the instantaneous division refit")
    return contacts


def audit_reference(seed, dt, checkpoint, native, directory):
    saved = json.loads((directory / f"{seed}.json").read_text())
    path = directory / f"{seed}-t9.5.checkpoint.pkl"
    if not saved["restart_qualified"] or checkpoint != saved["checkpoint_sha256"] or checkpoint != sha256(path.read_bytes()).hexdigest():
        raise ValueError("The case does not use the qualified archived checkpoint")
    control = saved["sham" if dt == TIMESTEPS[0] else "fine"]
    keys = ("t", "addresses", "inner", "labels", "crossing")
    pairs = list(zip(native["rows"], control["rows"], strict=True))
    rows_equal = all(all(a[k] == b[k] for k in keys) for a, b in pairs)
    water_difference = max(abs(a["water_pl"] - b["water_pl"]) for a, b in pairs)
    area_difference = max(abs(a - b) for left, right in pairs for a, b in zip(left["exterior_area_um2"],
                                                                              right["exterior_area_um2"], strict=True))
    cut_masks_equal = all(a["addresses"] == b["addresses"] and a["t"] == b["t"]
                          and [area <= WALL_CUTOFF for area in a["outer"]] == [area <= WALL_CUTOFF for area in b["outer"]]
                          for a, b in zip(native["cuts"], control["cuts"], strict=True))
    return dict(passes=bool(rows_equal and cut_masks_equal and water_difference <= 1e-6 and area_difference <= 1e-4),
                rows_equal=rows_equal, cut_masks_equal=cut_masks_equal, water_difference_pl=water_difference,
                exterior_difference_um2=area_difference)


def first_window(counts):
    outcomes = {}
    for name in COHORTS:
        native, delayed, local = (counts[arm]["cohorts"][name] for arm in ARMS)
        lost = set(native["divisions"][0]["lost_roots"])
        local_lost = set(local["divisions"][0]["lost_roots"])
        covered_during_delay = set(delayed["roots"]).intersection(*(
            set(row["covered_roots"]) for row in delayed["frames"] if row["t"] <= DELAYED_CUTS[0]))
        delayed_lost = set(delayed["divisions"][0]["lost_roots"])
        outcomes[name] = dict(native_lost_at_first_cut=sorted(lost),
                              native_lost_kept_covered_until_delayed_cut=sorted(lost & covered_during_delay),
                              native_lost_again_at_delayed_cut=sorted(lost & delayed_lost),
                              native_lost_spared_by_local_cut=sorted(lost - local_lost),
                              additional_roots_lost_with_local_cut=sorted(local_lost - lost))
    return outcomes


def recount_run(path, seed, dt, reference=REFERENCE):
    data = json.loads(path.read_text())
    if data["seed"] != seed or data["dt"] != dt or not set(ARMS) <= data["arms"].keys():
        raise ValueError("Missing history or arm")
    checkpoint = data["checkpoint_sha256"]
    if len(checkpoint) != 64 or set(checkpoint) - set("0123456789abcdef"):
        raise ValueError("Invalid checkpoint digest")
    arms = data["arms"]
    for name in ARMS:
        expected = DELAYED_CUTS if name == "no_cut" else NATIVE_CUTS
        arm = arms[name]
        if arm["dt"] != dt or tuple(row["t"] for row in arm["cuts"]) != expected:
            raise ValueError(f"Unexpected cleavage schedule or timestep in the {name} arm")
    counts = {name: recount_arm(arms[name]) for name in ARMS}
    if [(cut["t"], cut["addresses"]) for cut in arms["native"]["cuts"]] != [
            (cut["t"], cut["addresses"]) for cut in arms["local"]["cuts"]]:
        raise ValueError("The local split changes the division schedule or daughter addresses")
    contrasts = {name: compare(arms["native"], arms[name], counts["native"], counts[name])
                 for name in ARMS if name != "native"}
    contact = {name: audit_contact_log(arms[name], name) for name in ARMS}
    contact_diff = [dict(t=a["t"], local_minus_native_area_l1_relative=b["area_l1_relative"] - a["area_l1_relative"],
                         local_minus_native_lost_edges=b["lost_edges"] - a["lost_edges"],
                         local_minus_native_gained_edges=b["gained_edges"] - a["gained_edges"])
                    for a, b in zip(contact["native"], contact["local"], strict=True)]
    source_audit = audit_reference(seed, dt, checkpoint, arms["native"], reference)
    return dict(seed=seed, dt=dt, checkpoint_sha256=checkpoint, arms=counts, comparisons=contrasts,
                source_audit=source_audit, contact_log_deltas=contact_diff, first_window=first_window(counts))


def score(directory, reference=REFERENCE):
    runs = []
    for seed in HISTORIES:
        for dt in TIMESTEPS:
            suffix = "" if dt == TIMESTEPS[0] else f"-dt{dt:g}"
            runs.append(recount_run(directory / f"{seed}{suffix}.json", seed, dt, reference))
    return runs


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--runs-dir", type=Path, default=OUT)
    parser.add_argument("--reference-dir", type=Path, default=REFERENCE)
    args = parser.parse_args()
    print(json.dumps(score(args.runs_dir, args.reference_dir), indent=2, allow_nan=False))
