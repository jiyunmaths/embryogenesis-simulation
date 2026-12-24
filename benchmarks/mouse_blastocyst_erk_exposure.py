"""Compare instant and accumulated ligand drive on recorded blastocyst inputs."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline, PchipInterpolator
from scipy.sparse import eye, kron

from benchmarks import cavity_growth_rescue as growth
from embryo import lens_hydraulics as lens, live_cavity as lc, reference_model as rm
from embryo.regulation import RegulatoryNetwork

SEED = 1313
START, DENSE_STOP, STOP, DT = 9.125, 20., 23.5, .0625
STAGES = ((32, 63), (64, 89), (90, 119))
PULSES = ((16.625, 17.125), (19., 19.5))
EXPOSURE_TIME = 1.
PROTOCOL = Path(__file__).resolve().parents[1] / "docs/mouse_blastocyst_erk_exposure_protocol.md"
REGULATOR = RegulatoryNetwork(np.ones((1, 1)), alpha=lc.CFG["alpha"], K=lc.CFG["K"])
SCALE = REGULATOR.uniform()[:2]


@dataclass
class Sample:
    t: float
    addresses: tuple
    inner: np.ndarray
    markers: np.ndarray
    labels: np.ndarray
    raw: np.ndarray
    offset: np.ndarray


def load_samples(control, anatomy):
    if not (control["qualified"] and anatomy["qualified"]):
        raise ValueError("Both source records must be qualified")
    samples = []
    for snap, mask, raw, read in zip(control["snapshots"], anatomy["snapshots"],
                                     control["raw"], control["reading"], strict=True):
        if not START <= snap["t"] <= STOP:
            continue
        addresses = tuple(raw["addresses"])
        if (not snap["t"] == mask["t"] == raw["t"] == read["t"]
                or addresses != tuple(snap["labels"]) or addresses != tuple(mask["labels"])
                or snap["labels"] != mask["labels"]):
            raise ValueError("Anatomical mask and recording are misaligned")
        np.testing.assert_allclose(snap["state"], mask["state"], atol=1e-5, rtol=0.)
        raw_read = np.asarray(raw["raw"])
        samples.append(Sample(snap["t"], addresses, np.asarray(mask["inner"], bool),
                              np.asarray(snap["state"])[:, :2].T,
                              np.array(list(snap["labels"].values())), raw_read,
                              np.asarray(read["read"]) - raw_read))
    if not samples or samples[0].t != START or samples[-1].t != STOP:
        raise ValueError("Missing starting or final state")
    return samples


def parent_indices(old, new):
    position = {name: i for i, name in enumerate(old)}
    inherited = [name if name in position else name[:-1] for name in new]
    if (set(inherited) != set(old) or len(new) != len(set(new))
            or any(name not in new and (name+"0" not in new or name+"1" not in new) for name in old)):
        raise ValueError("Expected unchanged cells and binary divisions")
    return np.asarray([position[name] for name in inherited])


def signal_for(prev, nxt, indices, dense, interpolate):
    sample = dense.get(f"{prev.t:.9f}")
    if sample is None:
        before = prev.raw[indices]
        slope = (nxt.raw - before) / (nxt.t - prev.t)
        return lambda t: before + (t - prev.t) * slope
    if (sample["end"] != nxt.t or tuple(sample["addresses"]) != nxt.addresses
            or sample["time"][0] != prev.t or sample["time"][-1] != nxt.t):
        raise ValueError("Dense interval and lineage mismatch")
    np.testing.assert_allclose(sample["signal"][-1], nxt.raw, atol=1e-12, rtol=0.)
    return interpolate(sample["time"], sample["signal"], axis=0, extrapolate=False)


def classify(markers):
    return REGULATOR.classify(np.vstack((markers, np.zeros(markers.shape[1]))).T).ravel()


def replay(samples, dense, seed, *, clock, exposure, method="DOP853", pulse=None,
           interpolate=CubicSpline, params=None, interval_signal=signal_for,
           initial_exposure=None):
    if params is None:
        params = rm.params(seed, dt=DT, **growth.MODEL)
    tau_g = lc.CFG["tau_g"] * params.gene_time_scale
    alpha, k2 = lc.CFG["alpha"], lc.CFG["K"]**2
    first = samples[0]
    second = samples[1]
    if second.addresses != first.addresses:
        raise ValueError("A shared pre-division state is required at the replay start")
    markers = first.markers.copy()
    memory = second.offset.copy() / params.commit_strength
    initial_signal = interval_signal(first, second, np.arange(len(first.addresses)), dense, interpolate)
    filtered = (initial_signal(first.t) if initial_exposure is None
                else np.asarray(initial_exposure, float).copy())
    if filtered.shape != (len(first.addresses),) or not np.isfinite(filtered).all():
        raise ValueError("Initial ERK exposure is misaligned or nonfinite")
    rows = [dict(markers=markers, labels=classify(markers))]
    offsets = []
    for prev, nxt in zip(samples[:-1], samples[1:], strict=True):
        h = nxt.t - prev.t
        indices = parent_indices(prev.addresses, nxt.addresses)
        signal = interval_signal(prev, nxt, indices, dense, interpolate)
        q = 0. if pulse is not None and pulse[0] <= prev.t < pulse[1] else 1.
        memory = memory[indices] * np.where(np.isin(nxt.addresses, prev.addresses),
                                            1., 1.-params.commit_dilution)
        offset = params.commit_strength * memory
        offsets.append(float(np.max(np.abs(offset - nxt.offset))))
        start = markers[:, indices]
        if exposure:
            start = np.vstack((start, filtered[indices]))

        def rhs(t, flat):
            n, g = flat.reshape(start.shape)[:2]
            drive = q * signal(t)
            g_input = flat[2 * n.size:] if exposure else drive
            dn = alpha / (1. + ((drive + offset) * g / k2)**2) - n
            dg = ((g_input + offset) / (1. + n*n) - g) / tau_g
            if clock:
                bias_sq = (n / SCALE[0] - g / SCALE[1])**2
                speed = (1. / 3.) + (2. / 3.) * bias_sq / (.4**2 + bias_sq)
                dn, dg = speed*dn, speed*dg
            return np.r_[dn, dg, (drive - g_input) / EXPOSURE_TIME] if exposure else np.r_[dn, dg]

        opts = {}
        if method == "Radau":
            opts["jac_sparsity"] = kron(np.ones((start.shape[0], start.shape[0])),
                                        eye(start.shape[1]), format="csc")
        sol = solve_ivp(rhs, (prev.t, nxt.t), start.ravel(), method=method,
                        max_step=h/8, rtol=2e-12, atol=2e-14, **opts)
        if not sol.success or np.any(~np.isfinite(sol.y)) or np.min(sol.y) < -1e-10:
            raise RuntimeError(f"Invalid marker replay at {prev.t}: {sol.message}")
        end = sol.y[:, -1].reshape(start.shape)
        markers = end[:2]
        filtered = end[2] if exposure else q * nxt.raw
        rows.append(dict(markers=markers, labels=classify(markers), exposure=filtered))
        drive_g = markers[1]**4
        tau = params.commit_time * np.exp(params.commit_spread * np.array(
            [lens.seed_deviate(f"commit|{seed}", (name, "")) for name in nxt.addresses]))
        memory += -np.expm1(-h/tau) * (drive_g/(params.commit_threshold**4 + drive_g) - memory)
    return rows, offsets


def native_audit(samples, rows, offsets, select):
    chosen = [(i, s, row) for i, (s, row) in enumerate(zip(samples, rows, strict=True)) if select(s)]
    error = [abs(row["markers"] - s.markers) for _, s, row in chosen]
    return dict(frames=len(chosen),
                max_absolute=max(float(np.max(e)) for e in error),
                max_normalized=max(float(np.max(e/SCALE[:, None])) for e in error),
                mean_normalized=float(np.concatenate([e/SCALE[:, None] for e in error], axis=1).mean()),
                max_offset=max(offsets[i-1] for i, _, _ in chosen if i),
                label_differences=sum(int((s.labels != row["labels"]).sum()) for _, s, row in chosen),
                labels_scored=sum(len(s.addresses) for _, s, _ in chosen))


def stage_score(samples, rows, stage, anatomical):
    norms, fractions, population = [], [], []
    for snap, row in zip(samples, rows, strict=True):
        if stage[0] <= len(snap.addresses) <= stage[1]:
            eligible = snap.inner if anatomical else np.ones(len(snap.addresses), bool)
            size = int(eligible.sum())
            population.append(size)
            if size:
                labels = row["labels"][eligible]
                y = row["markers"][:, eligible] / SCALE[:, None]
                fractions.append([(labels == k).mean() for k in (1, -1, 0)])
                norms.append([np.all(y >= k, axis=0).mean() for k in (.75, 1.)])
    return dict(frames=len(population), eligible_frames=len(fractions),
                cohort_range=[min(population), max(population)] if population else [],
                mean_fraction=np.mean(fractions, axis=0).tolist() if fractions else None,
                coexpression=np.mean(norms, axis=0).tolist() if norms else None)


def score_pulse(samples, rows, sham, pulse):
    start, stop = pulse
    end = stop + .5
    parents, sustained = {}, {}
    observations = {}
    for s, r, control in zip(samples, rows, sham, strict=True):
        if start < s.t <= end:
            addresses = set(s.addresses)
            for name in addresses:
                parent = name[:-1]
                if parent in parents:
                    continue
                children = (parent+"0", parent+"1")
                if parent in earlier and all(a in addresses for a in children):
                    parents[parent] = children
                    sustained[parent] = set((1, -1))
            called = dict(zip(s.addresses, r["labels"], strict=True))
            for parent, children in parents.items():
                sustained[parent].intersection_update(called.get(a, 0) for a in children)
                if len({called.get(a, 0) for a in children}) != 1:
                    sustained[parent].clear()
        if s.t in (stop, end):
            delta = (r["markers"] - control["markers"]) / SCALE[:, None]
            observations[str(s.t)] = dict(cells=len(s.addresses), mean_delta=delta.mean(axis=1).tolist(),
                                          changed_labels=int((r["labels"] != control["labels"]).sum()))
        earlier = set(s.addresses)
    return dict(observations=observations, divided_families=len(parents),
                through_recovery={str(k): sorted(a for a, labels in sustained.items() if k in labels)
                                  for k in (1, -1)})


def labelled_trace(samples, rows):
    return [dict(t=s.t, addresses=s.addresses, inner=s.inner.tolist(), markers=r["markers"].T.tolist(),
                 labels=r["labels"].tolist(),
                 exposure=r["exposure"].tolist() if "exposure" in r else None)
            for s, r in zip(samples, rows, strict=True)]


def stages(samples, rows):
    return {f"{a}-{b}": {name: stage_score(samples, rows, (a, b), anatomical)
                         for name, anatomical in (("all", False), ("inside", True))}
            for a, b in STAGES}


def compare_solvers(a, b):
    return dict(
        max_normalized=max(float(np.max(abs(x["markers"]-y["markers"])/SCALE[:, None]))
                           for x, y in zip(a, b, strict=True)),
        label_differences=sum(int((x["labels"] != y["labels"]).sum())
                              for x, y in zip(a, b, strict=True)),
    )


def confirm_case(samples, dense, exposure, pulse):
    options = dict(clock=True, exposure=exposure, pulse=pulse)
    rows, _ = replay(samples, dense, SEED, **options)
    audited, _ = replay(samples, dense, SEED, method="Radau", **options)
    solver = compare_solvers(rows, audited)
    if solver["label_differences"] or solver["max_normalized"] > 5e-6:
        raise RuntimeError(f"Solver disagreement for exposure={exposure}, pulse={pulse}: {solver}")
    alternate, _ = replay(samples, dense, SEED, interpolate=PchipInterpolator, **options)
    sensitivity = compare_solvers(rows, alternate)
    sensitivity["qualified"] = (sensitivity["label_differences"] == 0
                                and sensitivity["max_normalized"] <= .005)
    print("Finished", exposure, pulse, solver, sensitivity, flush=True)
    return rows, dict(solver=solver, interpolation=sensitivity)


def study(root):
    dense_path = root / "cavity-growth-dense-replay-v1"
    signal_path = dense_path / "signal.json.gz"
    control_path = dense_path / "record_control.json"
    reference_path = growth.filename(root / "cavity-growth-rescue-v1", SEED, DT, "control")
    with gzip.open(signal_path, "rt") as handle:
        dense = json.load(handle)
    load = lambda path: json.loads(path.read_text())
    reference = load(reference_path)
    samples = load_samples(load(control_path), reference)
    dense_samples = [s for s in samples if s.t <= DENSE_STOP]
    if len(dense) != len(dense_samples)-1:
        raise ValueError("Unexpected dense recording coverage")
    native = {}
    for interpolate in (CubicSpline, PchipInterpolator):
        original, offsets = replay(dense_samples, dense, SEED, clock=False, exposure=False,
                                   interpolate=interpolate)
        audit = native_audit(dense_samples, original, offsets, lambda _: True)
        audit["strict_concentration_pass"] = audit["max_absolute"] <= 2e-5
        native[interpolate.__name__] = audit
        print("Dense native audit", interpolate.__name__, audit, flush=True)
        if audit["label_differences"]:
            raise RuntimeError("Dense input failed to reproduce the source labels")
    result = dict(protocol_sha256=sha256(PROTOCOL.read_bytes()).hexdigest(),
                  source_sha256={str(p): sha256(p.read_bytes()).hexdigest()
                                 for p in (signal_path, control_path, reference_path)},
                  dense_native=native, dense={}, endpoint_screen={})
    traces = {}
    rules = {"instant": False, "accumulated": True}
    cases = dict(zip(("sham", "early", "late"), (None, *PULSES), strict=True))
    with ProcessPoolExecutor(max_workers=3) as pool:
        futures = {(label, case): pool.submit(confirm_case, dense_samples, dense, exposure, pulse)
                   for label, exposure in rules.items() for case, pulse in cases.items()}
        for label in rules:
            result["dense"][label], traces[label] = {}, {}
            sham, _ = futures[label, "sham"].result()
            for case, pulse in cases.items():
                rows, report = futures[label, case].result()
                if pulse is None:
                    report["stages"] = stages(dense_samples, rows)
                else:
                    report.update(score_pulse(dense_samples, rows, sham, pulse))
                result["dense"][label][case] = report
                traces[label][case] = labelled_trace(dense_samples, rows)

    for seed in rm.HISTORIES:
        path = growth.filename(root / "cavity-growth-rescue-v1", seed, DT, "control")
        result["source_sha256"][str(path)] = sha256(path.read_bytes()).hexdigest()
        ref = load(path)
        seed_dense = dense if seed == SEED else {}
        frames = samples if seed == SEED else load_samples(ref, ref)
        original, offsets = replay(frames, seed_dense, seed, clock=False, exposure=False)
        audits = {f"{a}-{b}": native_audit(frames, original, offsets,
                                         lambda s: a <= len(s.addresses) <= b) for a, b in STAGES}
        qualified = [stage for stage, audit in audits.items()
                     if audit["label_differences"] == 0 and audit["max_normalized"] <= .025]
        summary = dict(native=audits, qualified_stages=qualified)
        if qualified:
            for label, exposure in (("instant", False), ("accumulated", True)):
                alt, _ = replay(frames, seed_dense, seed, clock=True, exposure=exposure)
                summary[label] = {k: v for k, v in stages(frames, alt).items() if k in qualified}
        result["endpoint_screen"][str(seed)] = summary
        print("Endpoint reconstruction", seed, qualified, flush=True)
    return result, traces


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True, help="Archived benchmark root")
    parser.add_argument("--out", type=Path, required=True, help="New output folder")
    args = parser.parse_args()
    result, traces = study(args.input)
    args.out.mkdir(parents=True, exist_ok=True)
    growth.save(args.out / "summary.json", result)
    with gzip.open(args.out / "dense_marker_traces.json.gz", "wt") as handle:
        json.dump(traces, handle, allow_nan=False)


if __name__ == "__main__":
    main()
