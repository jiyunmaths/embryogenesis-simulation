"""Replay the same control ligand after retaining early full- or slow-growth cell states."""

import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
from unittest.mock import patch

import numpy as np

from benchmarks import cavity_growth_saved_response as response


TIME = 10.75
HISTORIES = (1311, 1313)
ERROR_LIMIT = 1e-4


def handoff(control, slow, dense):
    if control["division"] != slow["division"] or not (control["qualified"] and slow["qualified"]):
        raise ValueError("The saved inputs must be a qualified matched pair")
    params, control_steps, _ = response.setup(control, dense)
    _, slow_steps, _ = response.setup(slow, None)
    index = next(i for i, step in enumerate(control_steps) if step["start"] == TIME)
    aft = control_steps[index:]
    first, donor = aft[0], slow_steps[index]
    if (first["addresses"] != donor["addresses"] or first["start"] != donor["start"]
            or not np.array_equal(first["parent"], np.arange(len(first["addresses"])))
            or not np.array_equal(first["parent"], donor["parent"])):
        raise ValueError("Handoff requires matched addresses and no cleavage at restart")

    replaced = dict(first, previous_marker=donor["previous_marker"],
                    archived_start_memory=donor["archived_start_memory"])
    labels, audits = {}, {}
    with patch.object(response, "ARMS", {"sham": (0., 0.)}):
        for arm, schedule in (("control_state", aft), ("slow_state", [replaced, *aft[1:]])):
            primary, audit = [response.replay(params, schedule, clock, {}) for clock in response.CLOCKS]
            error = max(float(np.max(np.abs(a["markers"] - b["markers"])))
                        for a, b in zip(primary, audit, strict=True))
            agree = np.array_equal(primary[-1]["labels"], audit[-1]["labels"])
            audits[arm] = dict(max_marker_error=error, endpoint_agreement=agree,
                               qualified=agree and error < ERROR_LIMIT)
            labels[arm] = dict(zip(aft[-1]["addresses"], map(int, primary[-1]["labels"][0]), strict=True))

    native = control["snapshots"][-1]["labels"]
    slow_final = slow["snapshots"][-1]["labels"]
    matched = labels["control_state"] == native
    targets = {a for a, label in native.items() if slow_final[a] != label}
    changes = {a for a, label in labels["slow_state"].items() if labels["control_state"][a] != label}
    return dict(qualified=matched and all(check["qualified"] for check in audits.values()),
                initial_cells=len(first["addresses"]), matches_native_control_endpoint=matched,
                endpoint_switches_vs_sham=sorted(changes), native_slow_targets=sorted(targets),
                native_slow_switches_reproduced=sorted(a for a in targets if labels["slow_state"][a] == slow_final[a]),
                extra_switches=sorted(changes - targets), audits=audits, endpoint_labels=labels)


def main(source, dense_path, out):
    paths = [response.growth.filename(source, seed, response.STEP, arm) for seed in HISTORIES
             for arm in ("control", "slow")]
    out.mkdir(parents=True, exist_ok=True)
    response.growth.save(out / "handoff_registration.json", dict(
        histories=HISTORIES, time=TIME, endpoint=response.rm.END, error_limit=ERROR_LIMIT,
        readout="Retrospective switch near the ligand reversal. Both arms receive the control ligand; compare archived control and slow intracellular states.",
        hashes={str(p.resolve()): sha256(p.read_bytes()).hexdigest()
                for p in (*paths, dense_path, Path(__file__), Path(response.__file__))},
    ))
    with gzip.open(dense_path, "rt") as file:
        dense = json.load(file)
    result = {str(seed): handoff(json.loads(c.read_text()), json.loads(s.read_text()), dense if seed == 1313 else None)
              for seed, c, s in zip(HISTORIES, paths[::2], paths[1::2], strict=True)}
    response.growth.save(out / "handoff_summary.json", result)
    print(json.dumps({seed: dict(qualified=score["qualified"],
                                 switched=len(score["endpoint_switches_vs_sham"]),
                                 reproduced=len(score["native_slow_switches_reproduced"]))
                      for seed, score in result.items()}))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=response.BENCH / "cavity-growth-rescue-v1")
    parser.add_argument("--dense", type=Path, default=response.BENCH / "cavity-growth-dense-replay-v1" / "signal.json.gz")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    main(args.source, args.dense, args.out)
