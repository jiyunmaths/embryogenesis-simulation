"""Measure acute inner-cell response to signed pulses on a recorded native input tape."""

import argparse
import gzip
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline

from benchmarks import coupled_lead_cavity_pulse_screen as screen, coupled_lead_confirmation as lead
from benchmarks import cavity_growth_saved_response as saved
from benchmarks.cavity_growth_rescue import save
from benchmarks.coupled_lead_cavity_icm import digest
from embryo import live_cavity as lc, reference_model as rm


DURATION = .5
MARKER_TOL = 1e-5
SOLVER_TOL = 2e-7


def replay(steps, initial, cells, params, pulse, method):
    config = lead.CONFIG
    state = initial.copy()
    memory = np.asarray(steps[0]["offset"])[cells[0]] / params.commit_strength
    outcomes = []
    for step, index in zip(steps, cells, strict=True):
        times = step["time"]
        dt = times[-1] - times[0]
        external = CubicSpline(times, np.asarray(step["delivered"])[:, index], axis=0, extrapolate=False)
        if np.min(np.asarray(step["delivered"])[:, index]) + pulse < 0.:
            raise ValueError("The prescribed pulse would produce negative delivered ligand")
        offset = pulse + params.commit_strength * memory
        tau_g = lc.CFG["tau_g"] * params.gene_time_scale

        def rhs(t, markers):
            return screen.derivative(markers.reshape(-1, 2), external(t) + offset, config["clock"],
                                     config["clock_z"], tau_g).ravel()

        result = solve_ivp(rhs, (times[0], times[-1]), state.ravel(), t_eval=[times[-1]],
                           method=method, rtol=1e-10, atol=1e-12, max_step=dt / 8.)
        if not result.success or not np.isfinite(result.y).all():
            raise RuntimeError(f"Recorded pulse solver failed at {times[-1]}")
        state = result.y[:, -1].reshape(-1, 2)
        rate = np.array([saved.memory_rate(params.seed, step["addresses"][i], dt, params) for i in index])
        g4 = (state[:, 1] * screen.SCALE[1]) ** 4
        memory = memory + rate * (g4 / (params.commit_threshold ** 4 + g4) - memory)
        outcomes.append(state)
    return np.stack(outcomes)


def labels(states):
    return saved.classify(np.moveaxis(states * screen.SCALE, -1, -2))


def analyze(folder, duration):
    control_path = folder / "control.json"
    tape_path = folder / "control-ligand.json.gz"
    control = json.loads(control_path.read_text())
    if control["status"] != [] or control["error"] is not None or digest(tape_path) != control["tape_sha256"]:
        raise ValueError("Use only a qualified control tape with its registered digest")
    with gzip.open(tape_path, "rt") as file:
        native = json.load(file)
    baseline = control["rows"][0]
    start, stop, dt = baseline["t"], baseline["t"] + duration, control["dt"]
    keys = np.arange(start, stop, dt)
    if not len(keys) or keys[-1] + dt != stop:
        raise ValueError("Pulse duration must span an integer number of native steps")
    steps = [native[f"{key:.9f}"] for key in keys]
    rows = {row["t"]: row for row in control["rows"]}
    roots = sorted(set(control["cohort"]).intersection(*(set(step["addresses"]) for step in steps)))
    if not roots:
        raise ValueError("No eligible checkpoint cells remain undivided through the acute pulse")
    initial = np.asarray([baseline["ng"][baseline["addresses"].index(address)] for address in roots])
    positions = [[step["addresses"].index(a) for a in roots] for step in steps]
    expected, expected_labels = [], []
    for step in steps:
        row = rows[step["end"]]
        order = [row["addresses"].index(a) for a in roots]
        expected.append(np.asarray(row["ng"])[order])
        expected_labels.append(np.asarray(row["labels"])[order])
    settings = {**lead.et.SETTINGS, **lead.MODEL}
    params = rm.params(control["seed"], dt=dt, **settings)
    sham, comparison = [replay(steps, initial, positions, params, 0., method) for method in ("DOP853", "RK45")]
    reference_error = float(np.max(np.abs(sham - expected)))
    sham_solver_error = float(np.max(np.abs(sham - comparison)))
    sham_label_changes = int(np.count_nonzero(labels(sham) != expected_labels))
    qualified = reference_error <= MARKER_TOL and sham_solver_error <= SOLVER_TOL and sham_label_changes == 0
    pulses = {}
    if qualified:
        for dose in screen.PULSES[1:]:
            first, second = [replay(steps, initial, positions, params, dose, method) for method in ("DOP853", "RK45")]
            error = float(np.max(np.abs(first - second)))
            first_labels = labels(first)
            pulses[str(dose)] = dict(
                mean_marker_changes=np.mean(first[-1] - sham[-1], axis=0).tolist(),
                endpoint_switches=int(np.count_nonzero(first_labels[-1] != labels(sham)[-1])),
                solver_error=error, qualified=error <= SOLVER_TOL and np.array_equal(first_labels, labels(second)),
            )
    return dict(qualified=qualified, seed=control["seed"], dt=dt, start=start, stop=stop, addresses=roots,
                excluded_dividing_roots=sorted(set(control["cohort"]) - set(roots)),
                sham_marker_error=reference_error, sham_solver_error=sham_solver_error,
                sham_label_changes=sham_label_changes, input_hashes={str(p): digest(p) for p in (control_path, tape_path)},
                interpolation="Cubic spline selected on the short preflight; original PCHIP preflight missed the marker tolerance",
                script_sha256=digest(Path(__file__)),
                scope="Direct extracellular reading pulse for undivided eligible cells on a common recorded tape.",
                pulses=pulses)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("control_folder", type=Path)
    parser.add_argument("--duration", type=float, default=DURATION)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    result = analyze(args.control_folder, args.duration)
    save(args.out, result)
    print(json.dumps({key: value for key, value in result.items() if key not in ("pulses", "input_hashes")}))
