"""Audit paired full-filling replays using saved cell and cavity histories."""

import argparse
from itertools import product
import json
from math import isfinite
from pathlib import Path


RUNS = Path("/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/mouse-blastocyst-paired-v1")
HISTORIES = (1313, 1314)
TIMESTEPS = (.125, .0625)
ARMS = ("area8cohesive", "area8cohesiveclear")
END = 27.
TARGET_INSIDE = 22
PUMP_ONSET = 9.125


def run_name(seed, dt, arm):
    clock = "" if dt == .125 else f"-dt{dt:g}"
    return f"{seed}-{arm}-t{END:g}{clock}-rx4-adaptive-recovery"


def stream_rows(path):
    # A live writer may have appended part of the next row at read time.
    if path.exists():
        return [json.loads(line) for line in path.read_bytes().splitlines(keepends=True) if line.endswith(b"\n")]
    return []


def cavity_pl(row):
    return row["water_pl"] * row["share"]


def census(row):
    if row is None:
        return None
    labels = [label for bit, label in zip(row["inner"], row["labels"], strict=True) if bit == "1"]
    return dict(t=row["t"], cavity_pl=cavity_pl(row), inside=len(labels), largest=row["largest_inner"],
                nanog_high=labels.count(1), gata6_high=labels.count(-1), unresolved=labels.count(0),
                model_icm=row["te"].count(-1))


def review_rows(rows, dt):
    for tick, row in enumerate(rows, 1):
        n, mask = row["n"], row["inner"]
        inside = mask.count("1")
        if (row["t"] != tick * dt or len(row["addresses"]) != n or len(set(row["addresses"])) != n
                or len(mask) != n or set(mask) - {"0", "1"} or len(row["labels"]) != n or len(row["te"]) != n
                or not min(1, inside) <= row["largest_inner"] <= inside
                or not isfinite(row["water_pl"]) or row["water_pl"] < 0.
                or not 0. <= row["share"] <= 1. + 1e-9):
            raise ValueError(f"Invalid saved cell or cavity data at frame {tick}")


def late_window(rows):
    late = [row for row in rows if row["n"] == 128]
    if not late:
        return None
    last = late[-1]
    closest = min(late, key=lambda row: abs(cavity_pl(row) - 450.))
    fractions = [row["largest_inner"] / count if (count := row["inner"].count("1")) else 0. for row in late]
    worst = fractions.index(min(fractions))
    return dict(first=census(late[0]), closest_450_pl=census(closest), last=census(last), samples=len(late),
                reaches_450_pl=max(map(cavity_pl, late)) >= 450., complete=last["t"] == END,
                all_inside_connected_at_every_sample=min(fractions) == 1., connected_samples=fractions.count(1.),
                worst_largest_fraction=fractions[worst], worst_sample=census(late[worst]),
                minimum_cavity_share=min(row["share"] for row in late),
                single_saved_enclosed_cavity=all(row["body_count"] == 1 and not row["crossing"] for row in late))


def final_audit(record, rows, stream, expected, has_stream):
    seed, dt, arm = expected
    parameters = (record["seed"], record["dt"], record["arm"], record["end"], record["reaction_scale"],
                  record["adaptive_reaction"], record["recover_division"], record["rate"])
    if parameters != (seed, dt, arm, END, 4., True, True, 1.):
        raise ValueError(f"Unexpected run parameters {parameters}")
    reached = rows[-1]["t"] if rows else None
    if reached != record["t_reached"]:
        raise ValueError("Saved history disagrees with the reported final time")
    for stage in (64, 128):
        sample = census(next((row for row in rows if row["n"] == stage), None))
        saved = record[f"r{stage}"]
        if (sample is None) != (saved is None) or (sample is not None and (
                sample["t"] != saved["t"] or sample["inside"] != saved["inside"] or
                sample["largest"] != saved["largest_inner"])):
            raise ValueError(f"Saved {stage}-cell census disagrees with the cell trace")
    ledger = record.get("ledger")
    clean = (reached == END and ledger is not None and not record["lens_status"] and
             ledger["residual_abs"] <= 1e-5 * (ledger["influx"] - ledger["efflux"]) + 1e-9 and
             record["envelope_vol_error"] < 1e-9 and record["max_ligand_error"] < 1e-7)
    saved = record.get("surface_area_max") == 0. and all(not row["crossing"] for row in rows)
    strict = saved and record.get("max_crossing") == 0 and not record["hydraulics_crossings"]
    return dict(endpoint_reached=reached == END, clean_solver=clean, saved_enclosure=saved,
                sampled_strict_containment=strict, hydraulic_crossings=record["hydraulics_crossings"],
                clearance_rejections=record.get("clearance_screen", []),
                first_lens=next((event for event in record.get("lens_events", []) if event["event"] == "open"), None),
                first_promotion=next((event for event in record.get("body_log", []) if event["event"] == "promoted"), None),
                source_sha256=record["source_sha256"], stream_matches=stream == rows if has_stream else None,
                flags_match=(clean, saved, strict) == (record["clean_solver"], record["saved_enclosure"],
                                                      record["sampled_strict_containment"]),
                error=record.get("error"))


def load_case(directory, seed, dt, arm):
    name = run_name(seed, dt, arm)
    final = directory / f"{name}.json"
    trace = directory / f"{name}.history.jsonl"
    record = json.loads(final.read_text()) if final.exists() else None
    stream = stream_rows(trace)
    rows = record["history"] if record is not None else stream
    review_rows(rows, dt)
    sample = census(next((row for row in rows if row["n"] == 64), None))
    if sample is not None:
        sample["distance_to_22"] = abs(sample["inside"] - TARGET_INSIDE)
    status = "reported" if record is not None else "partial" if trace.exists() else "missing"
    return dict(run=name, status=status, last_saved_t=rows[-1]["t"] if rows else None,
                first_64=sample, late=late_window(rows),
                final=final_audit(record, rows, stream, (seed, dt, arm), trace.exists())
                if record is not None else None), rows


def compare(control, candidate, control_rows, candidate_rows):
    a, b = control["first_64"], candidate["first_64"]
    comparable_dry = all(rows and rows[-1]["t"] >= PUMP_ONSET for rows in (control_rows, candidate_rows))
    dry = [[row for row in rows if row["t"] <= PUMP_ONSET] for rows in (control_rows, candidate_rows)]
    dry_discrete = ("t", "n", "addresses", "inner", "labels", "te", "body_count", "water_pl", "crossing")
    area_difference = None
    if comparable_dry:
        area_difference = max((abs(x - y) for a_row, b_row in zip(*dry, strict=True)
                               for x, y in zip(a_row["exterior_area_um2"], b_row["exterior_area_um2"], strict=True)),
                              default=0.)
    schedule_a = [(row["t"], row["addresses"]) for row in control_rows]
    schedule_b = [(row["t"], row["addresses"]) for row in candidate_rows]
    return dict(dry_prefix_exact=dry[0] == dry[1] if comparable_dry else None,
                dry_discrete_prefix_equal=([tuple(row[key] for key in dry_discrete) for row in dry[0]] ==
                                           [tuple(row[key] for key in dry_discrete) for row in dry[1]])
                if comparable_dry else None,
                dry_max_exterior_area_difference_um2=area_difference,
                saved_division_schedule_equal=schedule_a == schedule_b
                if (control["last_saved_t"] == candidate["last_saved_t"] == END) else None,
                delta_at_first_64=dict(inside=b["inside"] - a["inside"],
                                       distance_to_22=b["distance_to_22"] - a["distance_to_22"],
                                       time_difference=b["t"] - a["t"],
                                       cavity_pl_difference=b["cavity_pl"] - a["cavity_pl"]) if a and b else None)


def summarize(directory):
    cases, pairs, clocks = {}, {}, {}
    for seed, dt in product(HISTORIES, TIMESTEPS):
        (control, control_rows), (candidate, candidate_rows) = (
            load_case(directory, seed, dt, arm) for arm in ARMS)
        cases.update((case["run"], case) for case in (control, candidate))
        pairs[f"{seed}-{dt:g}"] = compare(control, candidate, control_rows, candidate_rows)
    for seed, arm in product(HISTORIES, ARMS):
        coarse, fine = [cases[run_name(seed, dt, arm)]["first_64"] for dt in TIMESTEPS]
        clocks[f"{seed}-{arm}"] = fine["inside"] - coarse["inside"] if fine and coarse else None
    finals = [case["final"] for case in cases.values() if case["final"] is not None]
    pin = finals[0]["source_sha256"] if finals else None
    return dict(target_inside=TARGET_INSIDE, endpoint=END, reported=len(finals),
                all_reported_source_pins_match=bool(pin) and all(item["source_sha256"] == pin for item in finals),
                cases=cases, clearance_pairs=pairs, fine_minus_coarse_inside_at_64=clocks,
                limit="Inside counts and marker calls are recounted from saved cells. Connectivity uses stored "
                      "component sizes. Adjacency and between-frame containment are unavailable.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--runs-dir", type=Path, default=RUNS)
    args = parser.parse_args()
    print(json.dumps(summarize(args.runs_dir), indent=2, allow_nan=False))
