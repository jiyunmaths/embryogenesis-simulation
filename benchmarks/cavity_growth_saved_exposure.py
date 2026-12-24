"""Measure paired ligand exposure and marker timing in archived cavity-growth runs."""

import argparse
from collections import Counter
from dataclasses import asdict, dataclass
from hashlib import sha256
import json
from pathlib import Path
from statistics import median


@dataclass(frozen=True)
class Frame:
    time: float
    water: float
    labels: dict
    inner: dict
    raw: dict
    effective: dict
    bodies: dict


@dataclass
class Exposure:
    cell_time: float = 0.0
    raw: float = 0.0
    raw_abs: float = 0.0
    effective: float = 0.0
    effective_abs: float = 0.0

    def add(self, step, raw, effective):
        self.cell_time += step
        self.raw += step * raw
        self.raw_abs += step * abs(raw)
        self.effective += step * effective
        self.effective_abs += step * abs(effective)

    def summary(self):
        result = asdict(self)
        keys = ("raw", "raw_abs", "effective", "effective_abs")
        result.update({f"mean_{key}": result[key] / self.cell_time if self.cell_time else None for key in keys})
        return result


def load_run(root, seed, step, arm):
    path = root / f"{seed}-{step:g}-{arm}.json"
    content = path.read_bytes()
    run = json.loads(content)
    if (run["seed"], run["dt"], run["arm"]) != (seed, step, arm) or not run["qualified"]:
        raise ValueError(f"Missing qualification or unexpected configuration in {path}")
    frames = []
    for snap, raw, effective in zip(run["snapshots"], run["raw"], run["reading"], strict=True):
        addresses = raw["addresses"]
        if not snap["t"] == raw["t"] == effective["t"] or list(snap["labels"]) != addresses:
            raise ValueError(f"Unaligned time or addresses in {path} near t={snap['t']}")
        frames.append(Frame(
            snap["t"], snap["water_pl"], snap["labels"],
            dict(zip(addresses, snap["inner"], strict=True)),
            dict(zip(addresses, raw["raw"], strict=True)),
            dict(zip(addresses, effective["read"], strict=True)),
            {body["id"]: body for body in effective["bodies"]},
        ))
    if [frame.time for frame in frames] != [step * j for j in range(1, round(34.5 / step) + 1)]:
        raise ValueError(f"Unexpected sampling clock in {path}")
    if len(frames[-1].labels) != 128 or run["status"] or run["surface_area"] != 0.0:
        raise ValueError(f"Unexpected final cell number, ledger status, or exposure in {path}")
    return run, frames, sha256(content).hexdigest()


def ancestor(address, living):
    while address not in living:
        if not address:
            raise ValueError("No recorded ancestor")
        address = address[:-1]
    return address


def label_counts(frame):
    names = {1: "nanog_high", -1: "gata6_high", 0: "unresolved"}
    counts = Counter(frame.labels.values())
    return {name: counts[label] for label, name in names.items()}


def at_time(frames, time):
    return next(frame for frame in frames if frame.time == time)


def prefix_agreement(control, slow, start):
    maximum = 0.0
    for c, s in zip(control, slow, strict=True):
        if c.time > start:
            break
        if (c.time, c.water, c.labels, c.inner, c.bodies) != (s.time, s.water, s.labels, s.inner, s.bodies):
            raise ValueError(f"Pre-intervention geometry or labels differ at t={c.time}")
        maximum = max(maximum, *(abs(c.raw[a] - s.raw[a]) for a in c.raw),
                      *(abs(c.effective[a] - s.effective[a]) for a in c.effective))
    if maximum > 1e-8:
        raise ValueError(f"Pre-intervention signal drift exceeds tolerance: {maximum}")
    return maximum


def lineage_readout(address, control, slow, start, stop):
    path = [ancestor(address, row.labels) for row in control]
    endpoint = control[-1].labels[address]
    ever_differs = [c.time for c, s, a in zip(control, slow, path, strict=True) if c.labels[a] != s.labels[a]]
    labels = [c.labels[a] for c, a in zip(control, path, strict=True)]
    onset = None
    if endpoint != 0:
        last_mismatch = max((i for i, label in enumerate(labels) if label != endpoint), default=-1)
        onset = control[last_mismatch + 1].time
    windows = {name: Exposure() for name in ("all", "unresolved_before_step", "before_persistent_profile")}
    for prior, c, s, previous_addr, current_addr in zip(control[:-1], control[1:], slow[1:], path[:-1], path[1:], strict=True):
        if not start <= prior.time < stop:
            continue
        values = c.time - prior.time, s.raw[current_addr] - c.raw[current_addr], s.effective[current_addr] - c.effective[current_addr]
        windows["all"].add(*values)
        if prior.labels[previous_addr] == 0:
            windows["unresolved_before_step"].add(*values)
        if onset is None or prior.time < onset:
            windows["before_persistent_profile"].add(*values)
    return dict(
        control_endpoint=endpoint, slowed_endpoint=slow[-1].labels[address],
        ancestor_at_start=ancestor(address, at_time(control, start).labels),
        ancestor_inside_at_start=at_time(control, start).inner[ancestor(address, at_time(control, start).labels)],
        control_ancestor_label_at_start=labels[next(i for i, r in enumerate(control) if r.time == start)],
        control_persistent_profile_start=onset,
        first_paired_label_difference=min(ever_differs, default=None),
        ever_strictly_inside_during_intervention={
            key: any(frame.inner[a] for frame, a in zip(frames, path, strict=True) if start <= frame.time <= stop)
            for key, frames in (("control", control), ("slow", slow))
        },
        strictly_inside_at_endpoint=dict(control=control[-1].inner[address], slow=slow[-1].inner[address]),
        intervention_exposure={name: window.summary() for name, window in windows.items()},
    )


def comparison(control, slow, start, stop, step):
    names = ("all", "unresolved_control_before_step", "resolved_control_before_step", "inside_control_before_step",
             "outside_control_before_step")
    windows = {name: Exposure() for name in names}
    first_difference = None
    peaks = {name: (0.0, None, None) for name in ("raw", "effective")}
    first_1pl = None
    timing_edges = (start, 9.5, 10.0, 10.5, 11.0, 12.0, 16.0, stop)
    timing_bins = {(lo, hi): {"all": Exposure(), "unresolved_before_step": Exposure()}
                   for lo, hi in zip(timing_edges[:-1], timing_edges[1:], strict=True)}
    for i, (c, s) in enumerate(zip(control, slow, strict=True)):
        if c.time != s.time or c.labels.keys() != s.labels.keys():
            raise ValueError("Unmatched saved trajectory frames")
        if first_difference is None and c.labels != s.labels:
            first_difference = c.time
        if first_1pl is None and c.water - s.water >= 1.0:
            first_1pl = c.time
        if not start <= c.time - step < stop:
            continue
        prior = control[i - 1]
        local = next(values for (lo, hi), values in timing_bins.items() if lo <= prior.time < hi)
        for address in c.labels:
            raw, effective = s.raw[address] - c.raw[address], s.effective[address] - c.effective[address]
            for name, signal in (("raw", raw), ("effective", effective)):
                if abs(signal) > abs(peaks[name][0]):
                    peaks[name] = signal, c.time, address
            mother = ancestor(address, prior.labels)
            windows["all"].add(step, raw, effective)
            local["all"].add(step, raw, effective)
            marker = "unresolved" if prior.labels[mother] == 0 else "resolved"
            if marker == "unresolved":
                local["unresolved_before_step"].add(step, raw, effective)
            position = "inside" if prior.inner[mother] else "outside"
            windows[f"{marker}_control_before_step"].add(step, raw, effective)
            windows[f"{position}_control_before_step"].add(step, raw, effective)

    identities = {a: lineage_readout(a, control, slow, start, stop) for a in control[-1].labels}
    changes = {a: line for a, line in identities.items() if line["control_endpoint"] != line["slowed_endpoint"]}
    persistent = [line["control_persistent_profile_start"] for line in identities.values()]
    zygote_lineage_start = Counter(line["control_ancestor_label_at_start"] for line in identities.values())
    return dict(
        landmark_frames={str(t): {
            key: dict(water_pl=snapshot.water, markers=label_counts(snapshot), bodies=snapshot.bodies,
                      strictly_inside=sum(snapshot.inner.values()))
            for key, snapshot in (("control", at_time(control, t)), ("slow", at_time(slow, t)))
        } for t in (start, stop, control[-1].time)},
        first_control_minus_slow_water_at_least_one_pl=first_1pl,
        first_label_disagreement=first_difference,
        control_endpoint_leaves_unresolved_at_start=zygote_lineage_start[0],
        control_median_persistent_profile_start=median(t for t in persistent if t is not None),
        sample_based_exposure={name: window.summary() for name, window in windows.items()},
        descriptive_timing_bins=[dict(start=lo, end=hi, groups={name: w.summary() for name, w in groups.items()})
                                 for (lo, hi), groups in timing_bins.items()],
        peak_sample_delta={name: dict(delta=p[0], t=p[1], address=p[2]) for name, p in peaks.items()},
        endpoint_changes=changes,
        endpoint_lineage_readout=identities,
    )


def analyze(root):
    registration = json.loads((root / "registration.json").read_text())
    start, stop, step = registration["model"]["activate"], registration["stop"], 0.0625
    histories = {}
    for seed in registration["histories"]:
        c, control, hash_control = load_run(root, seed, step, "control")
        s, slow, hash_slow = load_run(root, seed, step, "slow")
        if c["division"] != s["division"]:
            raise ValueError(f"Unmatched division schedules in history {seed}")
        prefix_drift = prefix_agreement(control, slow, start)
        histories[str(seed)] = comparison(control, slow, start, stop, step)
        histories[str(seed)]["prefix_max_signal_drift"] = prefix_drift
        histories[str(seed)]["sha256"] = {"control": hash_control, "slow": hash_slow}
    return dict(settings=dict(start=start, stop=stop, step=step, convention="slow minus control; interval-end samples",
                              marker_window="control marker profile at start of each interval",
                              lineages="endpoint trajectories follow recorded ancestors; leaves are not independent"),
                histories=histories)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, help="Saved cavity growth rescue directory")
    parser.add_argument("--out", type=Path, help="Write JSON here instead of stdout")
    args = parser.parse_args()
    output = json.dumps(analyze(args.input), indent=2, allow_nan=False) + "\n"
    if args.out:
        args.out.write_text(output)
    else:
        print(output, end="")
