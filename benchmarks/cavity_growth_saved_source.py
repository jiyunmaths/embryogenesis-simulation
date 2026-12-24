"""Recount sampled secretion and sensed-ligand differences in paired cavity-growth runs."""

import argparse
from hashlib import sha256
import json
import math
from pathlib import Path
from statistics import fmean

from benchmarks import blastocyst_dividing_zygote_cavitation as model


SOURCE = Path("/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/cavity-growth-rescue-v1")
HISTORIES = (1311, 1312, 1313, 1314, 1315)
STEP, START, STOP, END = 0.0625, 9.125, 20.0, 34.5
TIMES = (START, 10.0, 11.0, 12.0, 14.0, 16.0, STOP, END)
RAW_FLOOR = 1e-4
SOURCE_PERCENT_FLOOR = 0.01


def load_run(folder, history, arm):
    path = folder / f"{history}-{STEP:g}-{arm}.json"
    payload = path.read_bytes()
    run = json.loads(payload)
    ledger = run["ledger"]
    throughput = abs(ledger["influx"]) + abs(ledger["efflux"])
    if (run["seed"] != history or run["dt"] != STEP or run["arm"] != arm
            or not run["qualified"] or run["status"] or not run["volume_error"] < 1e-9
            or run["surface_area"] != 0.0 or not run["ligand_error"] < 1e-9
            or not ledger["residual_abs"] <= 1e-5 * throughput + 1e-9):
        raise ValueError(f"Run failed integrity or saved numerical checks: {path}")
    expected_times = [STEP * i for i in range(1, round(END / STEP) + 1)]
    if any([row["t"] for row in run[key]] != expected_times for key in ("snapshots", "raw", "reading")):
        raise ValueError(f"Unexpected clock in {path}")
    if len(run["snapshots"][-1]["labels"]) != 128:
        raise ValueError(f"Missing 128-cell endpoint in {path}")
    return run, {"path": str(path), "sha256": sha256(payload).hexdigest()}


def measure(folder, history):
    control, control_input = load_run(folder, history, "control")
    slow, slow_input = load_run(folder, history, "slow")
    if control["division"] != slow["division"]:
        raise ValueError(f"Division clocks diverge for history {history}")
    rows = []
    rate_scale = model.Q_TOT / model.REG_CFG["tau_f"]
    for first, second, raw_first, raw_second in zip(control["snapshots"], slow["snapshots"],
                                                   control["raw"], slow["raw"], strict=True):
        addresses = raw_first["addresses"]
        if addresses != raw_second["addresses"] or any(list(s["labels"]) != addresses for s in (first, second)):
            raise ValueError(f"Unmatched address order in {history} at t={first['t']}")
        if len(set(addresses)) != len(addresses) or any(set(address) - set("01") for address in addresses):
            raise ValueError(f"Invalid lineage addresses in {history} at t={first['t']}")
        weights = [2.0 ** -len(address) for address in addresses]
        if sum(weights) != 1.0:
            raise ValueError(f"Secretion-rate factors do not sum to one in {history} at t={first['t']}")
        if any(len(row) != len(addresses) for row in (first["state"], second["state"],
                                                       raw_first["raw"], raw_second["raw"])):
            raise ValueError(f"Cell-state size mismatch in {history} at t={first['t']}")

        source_control, source_slow = (
            rate_scale * math.fsum(weight * state[0] for weight, state in zip(weights, snapshot["state"], strict=True))
            for snapshot in (first, second)
        )
        if not (math.isfinite(source_control) and math.isfinite(source_slow) and source_control > 0 and source_slow >= 0):
            raise ValueError(f"Invalid secretion value in {history} at t={first['t']}")
        raw_control, raw_slow = fmean(raw_first["raw"]), fmean(raw_second["raw"])
        rows.append(dict(t=first["t"], cells=len(addresses),
                         source_control=source_control, source_slow=source_slow,
                         source_percent_change=100 * (source_slow / source_control - 1),
                         raw_control_mean=raw_control, raw_slow_mean=raw_slow,
                         raw_mean_change=raw_slow - raw_control,
                         raw_max_cell_change=max(abs(x - y) for x, y in zip(raw_first["raw"], raw_second["raw"], strict=True)),
                         label_changes=sum(first["labels"][address] != second["labels"][address]
                                           for address in addresses)))

    window = [row for row in rows if START <= row["t"] <= STOP]

    def first_time(test):
        return next((row["t"] for row in window if test(row)), None)

    return dict(seed=history, input={"control": control_input, "slow": slow_input},
                first_source_difference=first_time(lambda row: abs(row["source_percent_change"]) >= SOURCE_PERCENT_FLOOR),
                first_mean_raw_difference=first_time(lambda row: abs(row["raw_mean_change"]) >= RAW_FLOOR),
                first_negative_mean_raw_difference=first_time(lambda row: row["raw_mean_change"] <= -RAW_FLOOR),
                first_label_difference=first_time(lambda row: row["label_changes"] > 0),
                maximum_window_label_changes=max(row["label_changes"] for row in window),
                checkpoint_readings=[row for row in rows if row["t"] in TIMES], rows=rows)


def main(folder, output):
    result = dict(
        meaning="Instantaneous whole-embryo source rate at each saved sample, not integrated exposure. "
                "Cell i secretes Q_TOT * 2**(-lineage depth) * NANOG_i / tau_f. "
                "Raw is mean sampled extracellular sensing before downstream commitment memory. "
                "These matched trajectories do not resolve causal changes in source versus transport.",
        source_floor_percent=SOURCE_PERCENT_FLOOR, raw_mean_floor=RAW_FLOOR,
        step=STEP, pump_intervention=[START, STOP], end=END,
        histories={str(history): measure(folder, history) for history in HISTORIES},
    )
    output.parent.mkdir(parents=True, exist_ok=True)
    temporary = output.with_suffix(".tmp")
    temporary.write_text(json.dumps(result, allow_nan=False) + "\n")
    temporary.replace(output)
    print(output)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=SOURCE)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    main(args.source, args.output)
