"""Test early versus late ligand susceptibility on saved mechanical trajectories."""

import argparse
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import PchipInterpolator

from benchmarks import cavity_growth_rescue as growth
from embryo import lens_hydraulics as lh, live_cavity as lc, pocket_body as pb, reference_model as rm, regulation
from embryo.regulation import RegulatoryNetwork


HISTORIES = (1311, 1313)
NATIVE_ARMS = ("control", "slow")
STEP = .0625
STARTS = {"early": 9.125, "late": 16.5}
DURATION = 1.5
DOSES = (.1, .5, 3.)
ARMS = {"sham": (0., 0.), **{f"{name}_{dose:g}": (t, dose)
                            for name, t in STARTS.items() for dose in DOSES}}
# Choose the boundary after seeing the measured difference reverse sign.
SEGMENTS = {"slow_delta_early": (9.125, 10.75), "slow_delta_later": (10.75, 20.),
            "slow_delta_full": (9.125, 20.)}
CLOCKS = (("DOP853", 1e-12, 1e-14), ("RK45", 2e-13, 2e-15))
DENSE_MAX_STEP = STEP / 32
XM = lc.CFG["alpha"] / (1. + (2. * lc.CFG["K"]) ** -4)
GSTAR = RegulatoryNetwork(np.ones((1, 1)), alpha=lc.CFG["alpha"],
                          K=lc.CFG["K"], tau_g=lc.CFG["tau_g"]).uniform()[1]
BENCH = Path("/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks")


def classify(markers):
    n, g = np.moveaxis(markers, -2, 0)
    return np.where((n > .8 * XM) & (g < GSTAR), 1,
                    np.where((n < .2 * XM) & (g > GSTAR), -1, 0))


def derivative(n, g, ligand, tau_g):
    z = ligand * g / lc.CFG["K"] ** 2
    return lc.CFG["alpha"] / (1. + z * z) - n, (ligand / (1. + n * n) - g) / tau_g


def audit_equations(history):
    params = rm.params(history, dt=STEP, **growth.MODEL)
    tau = lc.CFG["tau_g"] * params.gene_time_scale
    test = np.array([[1.4, 4.3, 8.2], [.65, .19, .04], [3.4, 4.2, 4.6]])
    net = RegulatoryNetwork(np.eye(3), alpha=lc.CFG["alpha"], K=lc.CFG["K"], tau_g=tau,
                            tau_f=lc.CFG["tau_f"])
    np.testing.assert_array_equal(derivative(*test, tau), net.rhs(test.ravel()).reshape(3, 3)[:2])
    np.testing.assert_array_equal(classify(test[:2]), net.classify(test.ravel()))
    return params


def memory_rate(seed, address, dt, params):
    deviate = lh.seed_deviate(f"commit|{seed}", (address, ""))
    tau = params.commit_time * np.exp(params.commit_spread * deviate)
    return -np.expm1(-dt / tau)


def setup(source, dense):
    """Read the prescribed signal tape and independently recover every archived memory state."""
    seed = source["seed"]
    params = audit_equations(seed)
    steps = []
    previous_time, prior_index = 0., {}
    previous_marker, memory, previous_raw = np.zeros((2, 1)), np.zeros(1), np.zeros(1)
    max_memory_residual = 0.
    for row, raw, reading in zip(source["snapshots"], source["raw"], source["reading"], strict=True):
        addresses, t = list(row["labels"]), row["t"]
        if addresses != raw["addresses"] or not t == raw["t"] == reading["t"]:
            raise ValueError("Saved signal and markers must share the interval and cell ordering")
        dt = t - previous_time
        if dt != STEP:
            raise ValueError(f"Unexpected saved interval at {t} in {seed}")
        parents = np.array([prior_index.get(a, prior_index.get(a[:-1], -1))
                            for a in addresses], dtype=int)
        if previous_time and np.any(parents < 0):
            raise ValueError(f"Unmatched parent at t={t} in {seed}")
        inherited = memory[parents]
        inherited *= np.where([a in prior_index for a in addresses], 1., 1. - params.commit_dilution)
        marker = np.asarray(row["state"]).T[:2]
        end_raw = np.asarray(raw["raw"])
        residual = np.max(np.abs(np.asarray(reading["read"]) - end_raw - params.commit_strength * inherited))
        max_memory_residual = max(max_memory_residual, float(residual))
        rate = np.array([memory_rate(seed, a, dt, params) for a in addresses])
        drive = marker[1] ** 4
        memory = inherited + rate * (drive / (params.commit_threshold ** 4 + drive) - inherited)
        sample = dense.get(f"{previous_time:.9f}") if dense is not None else None
        if sample is not None:
            if sample["addresses"] != addresses or sample["end"] != t:
                raise ValueError(f"Dense input interval mismatch at {t}")
            sample_t = np.asarray(sample["time"])
            sample_signal = np.asarray(sample["signal"])
            if np.max(np.abs(sample_signal[-1] - end_raw)) > 1e-5:
                raise ValueError(f"Dense signal does not reproduce archived raw signal at {t}")
        else:
            sample_t = np.array([previous_time, t])
            sample_signal = np.stack([previous_raw[parents], end_raw])
        labels = np.array(list(row["labels"].values()))
        np.testing.assert_array_equal(classify(marker), labels)
        if t > STARTS["early"]:
            steps.append(dict(
                start=previous_time, end=t, addresses=addresses, parent=parents,
                previous_marker=previous_marker, archived_start_memory=inherited,
                archived_marker=marker, archived_labels=labels, archived_memory=memory,
                inner=np.array(row["inner"]), rate=rate, time=sample_t, raw=sample_signal,
                dense=sample is not None,
                raw_endpoints=np.stack([previous_raw[parents], end_raw]),
                dense_input=PchipInterpolator(sample_t, sample_signal, axis=0) if sample is not None else None,
            ))
        previous_marker, previous_raw = marker, end_raw
        prior_index = {a: i for i, a in enumerate(addresses)}
        previous_time = t
    if not steps or steps[0]["start"] != STARTS["early"] or steps[-1]["end"] != rm.END:
        raise ValueError("Signal tape is missing the pulse or the endpoint")
    if max_memory_residual > 5e-12:
        raise ValueError(f"Archived memory verification failed: {max_memory_residual}")
    return params, steps, max_memory_residual


def inherited_state(params, step, markers, memory, previous_addresses):
    parents = step["parent"]
    indices = set(previous_addresses)
    dilution = np.where([a in indices for a in step["addresses"]], 1., 1. - params.commit_dilution)
    return markers[:, :, parents], memory[:, parents] * dilution


def replay(params, steps, clock, segments):
    """Split at the archived cleavage times, updating memory after each marker solve."""
    first = steps[0]
    n_arms = len(ARMS) + len(segments)
    if len(first["addresses"]) != first["previous_marker"].shape[1] or not np.array_equal(
        first["parent"], np.arange(len(first["addresses"]))
    ):
        raise ValueError("Initial replay checkpoint must precede an interval without division")
    markers = np.repeat(first["previous_marker"][None], n_arms, axis=0)
    memory = np.repeat(first["archived_start_memory"][None], n_arms, axis=0)
    previous_addresses = first["addresses"]
    tau_g = lc.CFG["tau_g"] * params.gene_time_scale
    result = []
    for step in steps:
        start, stop, addresses = step["start"], step["end"], step["addresses"]
        markers, memory = inherited_state(params, step, markers, memory, previous_addresses)
        pulse = np.array([dose if beginning <= start < beginning + DURATION else 0.
                          for beginning, dose in ARMS.values()] + [0.] * len(segments))
        offset = params.commit_strength * memory + pulse[:, None]
        raw = step["raw"]
        switch = np.array([0.] * len(ARMS) + [int(a <= start < b) for a, b in segments.values()])
        delta_start, delta_stop = step.get("delta", (np.zeros(len(addresses)),) * 2)
        dense_input = step["dense_input"]
        duration = stop - start

        def rhs(t, state):
            phase = (t - start) / duration
            archived = dense_input(t) if dense_input is not None else raw[0] + phase * (raw[-1] - raw[0])
            delta = delta_start + phase * (delta_stop - delta_start)
            ligand = archived + offset + switch[:, None] * delta
            n, g = np.moveaxis(state.reshape(markers.shape), -2, 0)
            return np.stack(derivative(n, g, ligand, tau_g), axis=-2).ravel()

        method, rtol, atol = clock
        sol = solve_ivp(rhs, (start, stop), markers.ravel(), method=method,
                        rtol=rtol, atol=atol, t_eval=[stop],
                        max_step=DENSE_MAX_STEP if dense_input is not None else STEP / 2)
        if not sol.success or np.any(sol.y < -1e-12) or not np.isfinite(sol.y).all():
            raise RuntimeError(f"Invalid replay at {stop}: {sol.message}")
        markers = sol.y[:, -1].reshape(markers.shape)
        drive = markers[:, 1] ** 4
        memory = memory + step["rate"] * (drive / (params.commit_threshold ** 4 + drive) - memory)
        result.append(dict(markers=markers, memory=memory, labels=classify(markers)))
        previous_addresses = addresses
    return result


def score(steps, primary, audit, memory_error, segments, slow_final):
    states = [(s, a, b) for s, a, b in zip(steps, primary, audit, strict=True)]
    max_solver_error = max(float(np.max(np.abs(a["markers"] - b["markers"]))) for _, a, b in states)
    max_solver_label_differences = max(int(np.count_nonzero(a["labels"] != b["labels"])) for _, a, b in states)
    max_solver_memory_error = max(float(np.max(np.abs(a["memory"] - b["memory"]))) for _, a, b in states)
    sham_differences = sum(np.count_nonzero(a["labels"][0] != s["archived_labels"]) for s, a, _ in states)
    max_sham_marker_error = np.max([np.max(np.abs(a["markers"][0] - s["archived_marker"]), axis=1)
                                    for s, a, _ in states], axis=0)
    max_sham_memory_error = max(float(np.max(np.abs(a["memory"][0] - s["archived_memory"])))
                                for s, a, _ in states)
    endpoint, final, audit_final = states[-1]
    archived = endpoint["archived_labels"]
    sham_endpoint_differences = int(np.count_nonzero(final["labels"][0] != archived))
    sham_endpoint_marker_error = np.max(np.abs(final["markers"][0] - endpoint["archived_marker"]), axis=1)
    component_error = np.max([np.max(np.abs(a["markers"] - b["markers"]), axis=(1, 2))
                              for _, a, b in states], axis=0)
    agreement = np.all(final["labels"] == audit_final["labels"], axis=1)
    eligible = (sham_endpoint_differences == 0) & agreement & (component_error < 1e-4)
    qualified = bool(eligible[0])
    readouts = {}
    timings = {k: (beginning, beginning + DURATION, dose) for k, (beginning, dose) in ARMS.items()}
    timings.update({k: (a, b, None) for k, (a, b) in segments.items()})
    for i, (arm, (beginning, ending, dose)) in enumerate(timings.items()):
        last = final["labels"][i]
        normally_n = archived == 1
        switched = (last == -1) & normally_n
        during = next((row for row in states if row[0]["end"] == ending), None)
        before = next((row for row in states if row[0]["end"] == beginning), None)
        readouts[arm] = dict(
            added_ligand=dose, started=beginning if arm != "sham" else None,
            ended=ending if arm != "sham" else None,
            qualified_for_endpoint=bool(qualified and eligible[i]),
            independent_solver_marker_max_error=float(component_error[i]),
            independent_solver_endpoint_agreement=bool(agreement[i]),
            endpoint_counts=[int(np.count_nonzero(last == label)) for label in (1, -1, 0)],
            endpoint_label_differences_vs_sham=int(np.count_nonzero(last != final["labels"][0])),
            normally_n_high_switched_to_g=int(np.count_nonzero(switched)),
            switched_addresses=[a for a, hit in zip(endpoint["addresses"], switched, strict=True) if hit],
            normally_n_high_only_inner_switched_to_g=int(np.count_nonzero(switched & endpoint["inner"])),
            sham_unresolved_at_pulse_start=int(np.count_nonzero(before[1]["labels"][0] == 0)) if before else (
                int(np.count_nonzero(classify(steps[0]["previous_marker"]) == 0)) if arm != "sham" else None),
            differences_vs_sham_at_pulse_end=int(np.count_nonzero(during[1]["labels"][i] != during[1]["labels"][0]))
            if during else None,
        )
        if arm in segments:
            recovered = switched & (slow_final == -1)
            readouts[arm].update(
                native_slow_switches_reproduced=int(np.count_nonzero(recovered)),
                native_slow_switch_addresses_reproduced=[a for a, hit in zip(endpoint["addresses"], recovered, strict=True)
                                                          if hit],
                differences_vs_native_slow=int(np.count_nonzero(last != slow_final)),
            )
    return dict(
        qualified_for_endpoint=qualified, n_endpoint=len(archived),
        dense_intervals=sum(s["dense"] for s in steps), intervals=len(steps),
        observed_memory_offset_max_error=memory_error, independently_replayed_marker_max_error=max_solver_error,
        independently_replayed_memory_max_error=max_solver_memory_error,
        independently_replayed_max_labels_differing_per_interval=max_solver_label_differences,
        sham_all_frame_label_differences=int(sham_differences),
        sham_all_frame_label_total=sum(len(s["addresses"]) for s in steps), sham_endpoint_label_differences=sham_endpoint_differences,
        sham_end_marker_max_error=sham_endpoint_marker_error.tolist(), sham_max_marker_error=max_sham_marker_error.tolist(),
        sham_max_memory_error=max_sham_memory_error, ordinarily_n_high=int(np.count_nonzero(archived == 1)),
        ordinarily_n_high_inside=int(np.count_nonzero((archived == 1) & endpoint["inner"])),
        arms=readouts,
    )


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main(out, bench):
    baseline = bench / "cavity-growth-rescue-v1"
    dense_path = bench / "cavity-growth-dense-replay-v1" / "signal.json.gz"
    paths = {(h, arm): growth.filename(baseline, h, STEP, arm)
             for h in HISTORIES for arm in NATIVE_ARMS}
    out.mkdir(parents=True, exist_ok=True)
    registration = dict(
        histories=HISTORIES, native_arms=NATIVE_ARMS, step=STEP, endpoint=rm.END,
        pulse_onsets=STARTS, duration=DURATION, added_extracellular_ligand=DOSES, solver_clocks=CLOCKS,
        dense_signal_for="1313 control, t=[9.125,20); PCHIP in dense intervals, linear in endpoint-only intervals",
        solver_amendment="Use PCHIP and at most 1/32 of a recorded interval per solver step after dense preflights. Apply original error cutoff per arm.",
        dense_max_step=DENSE_MAX_STEP,
        qualified_sham="128 archived endpoint labels exactly, independent solver agrees on endpoints, max solver error < 1e-4 per arm",
        scope="prescribed ligand, no changes to ligand production or geometry, inherited lineages and evolving commitment",
        segments_1313=SEGMENTS,
        segment_design="Retrospective t=10.75 boundary after measuring slow-minus-control reversal. Add linearly interpolated difference to dense control input.",
        readouts="raw signal offset audit, marker error and label qualification, response at end of pulse and at t=34.5",
        sources={str(p.resolve()): digest(p) for p in (*paths.values(), dense_path)},
        model_sources={str(p.resolve()): digest(p) for p in
                       (Path(__file__), Path(growth.__file__), Path(lc.__file__), Path(pb.__file__),
                        Path(rm.__file__), Path(lh.__file__), Path(regulation.__file__))},
    )
    growth.save(out / "response_registration.json", registration)
    with gzip.open(dense_path, "rt") as f:
        densely_sampled = json.load(f)
    report = {}
    for (history, arm), path in paths.items():
        source = json.loads(path.read_text())
        if not source["qualified"] or source["seed"] != history or source["arm"] != arm or source["dt"] != STEP:
            raise ValueError(f"Invalid source configuration: {path}")
        dense = densely_sampled if (history, arm) == (1313, "control") else None
        params, steps, memory_error = setup(source, dense)
        segments = SEGMENTS if dense is not None else {}
        slow_final = None
        if segments:
            slow = json.loads(paths[(history, "slow")].read_text())
            if not slow["qualified"]:
                raise ValueError("Measured signal difference requires a qualified slow-growth source")
            _, slow_steps, _ = setup(slow, None)
            for step, other in zip(steps, slow_steps, strict=True):
                if (step["addresses"], step["end"]) != (other["addresses"], other["end"]):
                    raise ValueError("Cannot subtract unmatched interval signals")
                step["delta"] = other["raw_endpoints"] - step["raw_endpoints"]
            slow_final = slow_steps[-1]["archived_labels"]
        primary, audit = [replay(params, steps, clock, segments) for clock in CLOCKS]
        report[f"{history}_{arm}"] = score(steps, primary, audit, memory_error, segments, slow_final)
        growth.save(out / "response_summary.json", report)
        print(f"{history} {arm}: qualified={report[f'{history}_{arm}']['qualified_for_endpoint']}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--bench", type=Path, default=BENCH)
    args = parser.parse_args()
    main(args.out, args.bench)
