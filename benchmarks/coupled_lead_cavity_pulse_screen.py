"""Infer short effective-input traces from rounded markers and screen ICM pulse sensitivity."""

import argparse
from hashlib import sha256
import itertools
import json
from pathlib import Path
from unittest.mock import patch

import numpy as np
from scipy.integrate import solve_ivp

from benchmarks import cavity_growth_saved_response as saved, engulfment_threshold, mouse_blastocyst_mechanics as mechanics
from embryo import live_cavity as lc, reference_model as ref
from embryo.regulation import RegulatoryNetwork


SOURCE = saved.BENCH / "coupled-lead-confirmation-v1" / "runs"
HISTORIES = (1501, 1502)
DT, START, STOP = 0.0625, 17.0, 17.5
PULSES = (0.0, -0.01, 0.01, -0.1, 0.1, -0.5, 0.5, 3.0)
ROUNDING = 0.0005
GATE_LOCAL_N = 0.005
GATE_PATH = 0.02
GATE_SOLVER = 2e-7
SCALE = mechanics.UNIFORM_MARKERS


def derivative(normalized, ligand, clock, width, tau_g):
    native_n, native_g = (normalized * SCALE).T
    dn, dg = saved.derivative(native_n, native_g, ligand, tau_g)
    bias = normalized[:, 0] - normalized[:, 1]
    speed = 1. / clock + (1. - 1. / clock) * bias**2 / (width**2 + bias**2)
    return np.column_stack((dn, dg)) * speed[:, None] / SCALE


def solve(state, ligand, clock, width, tau_g, method):
    result = solve_ivp(lambda _, x: derivative(x.reshape(-1, 2), ligand, clock, width, tau_g).ravel(),
                       (0., DT), state.ravel(), method=method, t_eval=[DT], rtol=2e-10, atol=2e-12)
    if not result.success or not np.isfinite(result.y).all():
        raise RuntimeError("Could not integrate the marker interval")
    return result.y[:, -1].reshape(-1, 2)


def infer_input(state, gata6_target, clock, width, tau_g):
    """Fit only GATA6 endpoints; the independently saved NANOG axis is held out."""
    lo = np.zeros(len(state))
    hi = np.full(len(state), 60.)
    low = solve(state, lo, clock, width, tau_g, "DOP853")[:, 1]
    high = solve(state, hi, clock, width, tau_g, "DOP853")[:, 1]
    if np.any(gata6_target < low) or np.any(gata6_target > high):
        raise ValueError("A nonnegative constant input did not bracket an archived GATA6 endpoint")
    for _ in range(28):
        mid = (lo + hi) / 2.
        larger = solve(state, mid, clock, width, tau_g, "DOP853")[:, 1] < gata6_target
        lo = np.where(larger, mid, lo)
        hi = np.where(larger, hi, mid)
    return (lo + hi) / 2.


def inferred_rounding_span(state, target, clock, width, tau_g):
    # Check the eight corners of the archived three-decimal rounding boxes. This is a sensitivity check.
    corners = np.array(tuple(itertools.product((-ROUNDING, ROUNDING), repeat=3)))
    expanded = np.maximum((state[None] + corners[:, None, :2]).reshape(-1, 2), 0.)
    targets = np.maximum((target[None] + corners[:, None, 2]).ravel(), 0.)
    values = infer_input(expanded, targets, clock, width, tau_g).reshape(len(corners), -1)
    return np.ptp(values, axis=0)


def archived_memory(rows, params):
    memory, result = {}, {}
    for row in rows:
        addresses = row["addresses"]
        entered = np.array([memory.get(a, (1. - params.commit_dilution) * memory.get(a[:-1], 0.))
                            for a in addresses])
        rate = np.array([saved.memory_rate(params.seed, a, DT, params) for a in addresses])
        g = np.asarray(row["ng"])[:, 1] * SCALE[1]
        drive = g**4 / (params.commit_threshold**4 + g**4)
        memory = dict(zip(addresses, entered + rate * (drive - entered), strict=True))
        result[row["t"]] = memory
    return result


def audit_derivative(clock, width, tau_g):
    x = np.array([[.8, 1.3], [1.6, .4], [1.2, .6]])
    ligand = np.array([4.5, 4.6, 4.8])
    n, g = (x * SCALE).T
    model = RegulatoryNetwork(np.eye(len(x)), alpha=lc.CFG["alpha"], K=lc.CFG["K"], tau_g=tau_g)
    np.testing.assert_allclose(model.uniform()[:2 * len(x)].reshape(2, -1)[:, 0], SCALE, atol=1e-12)
    mock = np.r_[n, g, ligand]
    with patch.object(mechanics, "MATURATION_IMBALANCE", width):
        speed = mechanics.maturation_clock(mock, np.ones(len(x)), clock)[0]
    native = model.rhs(mock)[:2 * len(x)].reshape(2, -1).T * speed[:, None] / SCALE
    np.testing.assert_allclose(derivative(x, ligand, clock, width, tau_g), native, rtol=1e-12, atol=1e-12)


def follow(memory, initial, inputs, rates, params, clock, width, tau_g, pulse, method):
    markers, states = initial.copy(), [initial]
    min_external = float(np.min(inputs + pulse))
    if min_external < 0.:
        raise ValueError("Pulse would produce a negative external reading")
    for external in inputs:
        markers = solve(markers, external + pulse + params.commit_strength * memory, clock, width, tau_g, method)
        g4 = (markers[:, 1] * SCALE[1]) ** 4
        memory = memory + rates * (g4 / (params.commit_threshold**4 + g4) - memory)
        states.append(markers)
    return np.array(states)


def screen(path, history):
    raw = path.read_bytes()
    record = json.loads(raw)
    if record["error"] or record["status"] or record["job"]["seed"] != history:
        raise ValueError(f"Unqualified input {path}")
    opt = record["job"]["opt"]
    if opt["dt"] != DT or float(opt.get("clock_spread", 0.)) != 0.:
        raise ValueError("Unexpected archived step or reaction clock")
    settings = dict(engulfment_threshold.SETTINGS, extra_division_rounds=1)
    settings.update(opt["settings"])
    params = ref.params(history, dt=DT, **settings)
    tau_g = lc.CFG["tau_g"] * params.gene_time_scale
    clock, width = opt["clock"], opt["clock_z"]
    audit_derivative(clock, width, tau_g)
    history_rows = [r for r in record["rows"] if r["t"] <= STOP]
    if [r["t"] for r in history_rows] != [DT * i for i in range(1, round(STOP / DT) + 1)]:
        raise ValueError("Unexpected saved observations")
    memory = archived_memory(history_rows, params)
    rows = [r for r in history_rows if r["t"] >= START]
    first = rows[0]
    cohort = [a for a, cls, inside, label, face in zip(first["addresses"], first["cls"], first["inner"],
              first["labels"], first["cav_face"], strict=True) if cls == "I" and inside == "1" and label == 0 and face > 0.]
    if not cohort or any(not set(cohort).issubset(r["addresses"]) for r in rows):
        raise ValueError("Screen requires a nonempty cohort with no division during the window")
    indices = [[r["addresses"].index(a) for a in cohort] for r in rows]
    observations = np.array([np.asarray(r["ng"])[ids] for r, ids in zip(rows, indices, strict=True)])
    expected_labels = np.array([np.asarray(r["labels"])[ids] for r, ids in zip(rows, indices, strict=True)])
    fit, deltas, spans = [], [], []
    for row, state, end in zip(rows[:-1], observations[:-1], observations[1:], strict=True):
        ligand = infer_input(state, end[:, 1], clock, width, tau_g)
        spans.append(inferred_rounding_span(state, end[:, 1], clock, width, tau_g))
        pred = solve(state, ligand, clock, width, tau_g, "DOP853")
        deltas.append(pred - end)
        fit.append(ligand - params.commit_strength * np.array([memory[row["t"]][a] for a in cohort]))

    inputs = np.array(fit)
    rates = np.array([saved.memory_rate(history, a, DT, params) for a in cohort])
    state = observations[0]
    entered = np.array([memory[START][a] for a in cohort])
    sham = follow(entered, state, inputs, rates, params, clock, width, tau_g, 0., "DOP853")
    local_err = float(np.abs(deltas)[:, :, 0].max())
    sham_error = np.max(np.abs(observations - sham), axis=(0, 1))
    sham_labels = saved.classify(np.swapaxes(sham * SCALE, -2, -1))
    endpoint_label_errors = int(np.sum(sham_labels[-1] != expected_labels[-1]))
    qualified = local_err <= GATE_LOCAL_N and sham_error.max() <= GATE_PATH and endpoint_label_errors == 0
    reports = {}
    for dose in PULSES:
        if float(inputs.min()) + dose < 0.:
            reports[str(dose)] = dict(status="negative delivered input")
            continue
        x = follow(entered, state, inputs, rates, params, clock, width, tau_g, dose, "DOP853")
        y = follow(entered, state, inputs, rates, params, clock, width, tau_g, dose, "RK45")
        labels = saved.classify(np.swapaxes(x * SCALE, -2, -1))
        marker_diff = float(np.max(np.abs(x - y)))
        same_labels = np.array_equal(labels[-1], saved.classify((y[-1] * SCALE).T))
        reports[str(dose)] = dict(
            qualified=bool(qualified and marker_diff <= GATE_SOLVER and same_labels),
            replay_solver_max_difference=marker_diff, replay_solver_endpoint_labels_agree=bool(same_labels),
            change_at_stop_from_sham=np.mean(x[-1] - sham[-1], axis=0).tolist(),
            marker_counts_at_stop={str(value): int(np.sum(labels[-1] == value)) for value in (1, 0, -1)},
            differing_addresses=[a for a, real, base in zip(cohort, labels[-1], sham_labels[-1], strict=True)
                                 if real != base],
            endpoint_markers=x[-1].tolist(),
        )
    return dict(seed=history, source=str(path), source_sha256=sha256(raw).hexdigest(), cohort=cohort,
                qualified=bool(qualified), local_heldout_nanog_max_error=local_err,
                sham_marker_max_difference=sham_error.tolist(), sham_endpoint_label_errors=endpoint_label_errors,
                sham_all_frame_label_errors=int(np.sum(sham_labels != expected_labels)),
                inferred_external_input_range=[float(inputs.min()), float(inputs.max())],
                rounding_corner_input_full_width_max=float(np.max(spans)),
                rounding_corner_input_full_width_median=float(np.median(spans)),
                modeled_external_input=inputs.tolist(), pulses=reports)


def main(source, out):
    scores = dict(scope="Short pulse susceptibility using inferred input from rounded GATA6. Neither the input nor the sham is a recorded live restart.",
                  start=START, stop=STOP, dt=DT, doses=PULSES, pulse_units="additive after external gain, before memory",
                  gates=dict(local_heldout_nanog_normalized=GATE_LOCAL_N, sham_trajectory_normalized=GATE_PATH,
                             sham_endpoint_labels="exact", two_solver_normalized=GATE_SOLVER),
                  histories={str(h): screen(source / f"control_fine-{h}.json", h) for h in HISTORIES})
    out.mkdir(parents=True, exist_ok=True)
    scores["script_sha256"] = sha256(Path(__file__).read_bytes()).hexdigest()
    temporary = out / "summary.tmp"
    temporary.write_text(json.dumps(scores, indent=2, allow_nan=False) + "\n")
    temporary.replace(out / "summary.json")
    for history, result in scores["histories"].items():
        print(history, "qualified", result["qualified"], "cohort", len(result["cohort"]),
              "held-out N error", result["local_heldout_nanog_max_error"], "sham", result["sham_marker_max_difference"],
              "endpoint counts by pulse", {k: v.get("marker_counts_at_stop") for k, v in result["pulses"].items()})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=SOURCE)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    main(args.source, args.out)
