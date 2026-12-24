"""Separate cavity capacity from cavity ligand amount on the recorded moving operators."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import gzip
import json
from pathlib import Path
from unittest.mock import patch

import numpy as np
from scipy.integrate import solve_ivp

from benchmarks import late_fgf4_commitment_replay as replay
from benchmarks.stage_response.benchmark import digest, read, write_new
from embryo import live_cavity as lc, pocket_body as pb


ROOT = replay.late.half.ROOT
SOURCE = ROOT / "output/coupled-lead-cavity-withdrawal-v1"
OUT = replay.late.half.BENCH / "frozen-lead-cpu-checks-v1"
PROTOCOL = ROOT / "docs/frozen_lead_coverage_and_cavity_cpu_protocol.md"
PANELS = ("1501-0.0625", "1501-0.03125", "1502-0.0625", "1502-0.03125")
ARMS = {"native": (False, False), "volume_only": (True, False), "amount_only": (False, True), "both": (True, True)}
CAP = 150.
SCALE = replay.mechanics.UNIFORM_MARKERS


def lineage_transfer(left, right):
    old, new = left["addresses"], right["addresses"]
    indices = replay.exposure.parent_indices(old, new)
    ratios = np.asarray(right["volumes"]) / np.asarray(left["volumes"])[indices]
    newborn = np.isin(new, old, invert=True)
    fractions = {a[:-1]: float(f) for a, f, new_cell in zip(new, ratios, newborn, strict=True) if new_cell and a.endswith("0")}
    if any(not .485 - 1e-12 <= value <= .515 + 1e-12 for value in fractions.values()):
        raise ValueError("Recorded daughter fractions leave the original clipping range")
    np.testing.assert_allclose(np.bincount(indices, weights=ratios, minlength=len(old)), 1., atol=1e-12, rtol=0.)
    measured = np.asarray(left["ligand_end"])
    mapped = np.r_[measured[indices] * ratios, measured[-1]]
    np.testing.assert_allclose(right["ligand_start"], mapped, atol=1e-12, rtol=0.)
    return indices, ratios, newborn, fractions


def network(step, params, capacity, offset):
    volumes = np.asarray(step["volumes"])
    caps = np.asarray(step["capacities"]).copy()
    caps[-1] *= capacity
    conductance = -np.asarray(step["transport"])
    np.fill_diagonal(conductance, 0.)
    cfg = lc.CFG
    net = pb.RoutedNetwork(volumes, caps, conductance, np.arange(len(volumes)), step["source"], step["uptake"],
                           step["bulk_decay"], cfg["length_squared"], alpha=cfg["alpha"], K=cfg["K"],
                           tau_g=cfg["tau_g"] * params.gene_time_scale, tau_f=cfg["tau_f"])
    net.with_route(step["route"], step["sense"], step["receptor"])
    net.gain = np.asarray(step["gain"])
    net.offset = offset
    return net


def integrate(net, state, step, clock, method):
    """Run the saved two-marker and amount system with the original maturation multiplier."""
    core_rhs, core_jacobian = net.rhs, net.jacobian
    n = net.n
    cells = np.arange(n)

    def rhs(y):
        values = core_rhs(y)
        speed, _, _ = replay.mechanics.maturation_clock(y, net.volumes, clock)
        values[:2*n] *= np.tile(speed, 2)
        return values

    def jacobian(y):
        values = core_jacobian(y)
        speed, d_n, d_g = replay.mechanics.maturation_clock(y, net.volumes, clock)
        values[:2*n] *= np.tile(speed, 2)[:, None]
        rate_n, rate_g = core_rhs(y)[:2*n].reshape(2, n)
        values[cells, cells] += rate_n * d_n
        values[cells, cells+n] += rate_n * d_g
        values[cells+n, cells] += rate_g * d_n
        values[cells+n, cells+n] += rate_g * d_g
        return values

    times = (step["time"][0], step["end"])
    with patch.object(net, "rhs", rhs), patch.object(net, "jacobian", jacobian):
        solution = solve_ivp(lambda _, y: pb.ref.augmented_rhs(net, y), times, state, t_eval=[times[-1]],
                             method=method, jac=lambda _, y: pb.ref.augmented_jacobian(net, y), rtol=2e-10, atol=2e-12)
    if not solution.success or not np.isfinite(solution.y).all() or np.min(solution.y[:-3]) < -1e-12:
        raise RuntimeError(f"Invalid {method} solution through t={times[-1]}: {solution.message}")
    return solution.y[:, -1]


def simulate(steps, transfers, params, options, arm, method):
    lower_volume, lower_amount = ARMS[arm]
    first = steps[0]
    m = np.asarray(first["offset"]) / params.commit_strength
    native_q = np.array(first["ligand_start"])
    removed = native_q[-1] * (1. - CAP / first["body_volume_pl"]) if lower_amount else 0.
    q = native_q.copy()
    q[-1] -= removed
    concentrations = np.asarray(first["identity_state_start"]).reshape(2, -1) / np.asarray(first["volumes"])
    budgets = np.zeros(3)
    rows = []
    result = dict(rows=rows, ligand_removed=float(removed), max_amount_residual=0.)
    with patch.object(replay.mechanics, "MATURATION_IMBALANCE", options["clock_z"]):
        for i, step in enumerate(steps):
            names = step["addresses"]
            if i:
                indices, ratios, newborn, fractions = transfers[i-1]
                concentrations = replay.divided_markers(concentrations, steps[i-1]["addresses"], names,
                                                        indices, params.seed, options["part"], .5, fractions)
                m = m[indices] * np.where(newborn, 1. - params.commit_dilution, 1.)
                q = np.r_[q[indices] * ratios, q[-1]]
            v = np.asarray(step["volumes"])
            cap_ratio = min(CAP / step["body_volume_pl"], 1.) if lower_volume else 1.
            net = network(step, params, cap_ratio, params.commit_strength * m)
            start = np.r_[(concentrations * v).ravel(), q, budgets]
            if i == 0:
                result["initial_cavity_concentration"] = float(q[-1] / net.capacities[-1])
            end = integrate(net, start, step, options["clock"], method)
            n = len(v)
            concentrations = end[:2*n].reshape(2, n) / v
            q, budgets = end[2*n:-3], end[-3:]
            g4 = concentrations[1]**4
            dt = step["end"] - step["time"][0]
            rates = [replay.lens.seed_deviate(f"commit|{params.seed}", (address, "")) for address in names]
            times = params.commit_time * np.exp(params.commit_spread * np.asarray(rates))
            m += -np.expm1(-dt / times) * (g4 / (params.commit_threshold**4 + g4) - m)
            residual = abs(float(q.sum() - native_q.sum() + removed - budgets[0] + budgets[1] + budgets[2]))
            result["max_amount_residual"] = max(result["max_amount_residual"], residual)
            rows.append(dict(t=step["end"], labels=replay.exposure.classify(concentrations).tolist(),
                             ng=(concentrations.T / SCALE).tolist(), raw=(net.sense @ (q / net.capacities)).tolist(),
                             ligand=q.tolist(), cavity_volume_pl=step["body_volume_pl"] * cap_ratio))
    return result


def compare(source, control, steps):
    by_time = {row["t"]: row for row in control["rows"]}
    errors = np.zeros(3)
    switches = 0
    for a, step in zip(source["rows"], steps, strict=True):
        b = by_time[a["t"]]
        if b["addresses"] != step["addresses"]:
            raise ValueError("Control and operator lineage mismatch")
        target = (b["ng"], step["raw"][-1], step["ligand_end"])
        for i, (key, x) in enumerate(zip(("ng", "raw", "ligand"), target, strict=True)):
            errors[i] = max(errors[i], float(np.max(np.abs(np.asarray(a[key]) - x))))
        switches += int(np.count_nonzero(np.asarray(a["labels"]) != b["labels"]))
    return dict(marker_error=float(errors[0]), raw_signal_error=float(errors[1]), ligand_amount_error=float(errors[2]),
                label_differences=switches)


def outcomes(run, baseline, steps, roots):
    raw, n, g = [], [], []
    differences = 0
    for a, b, step in zip(run["rows"], baseline["rows"], steps, strict=True):
        mask = np.asarray([address.startswith(roots) for address in step["addresses"]])
        raw.append(float(np.mean(np.asarray(a["raw"])[mask])))
        n_value, g_value = np.asarray(a["ng"])[mask].mean(axis=0)
        n.append(float(n_value))
        g.append(float(g_value))
        differences += int(np.count_nonzero((np.asarray(a["labels"]) != b["labels"]) & mask))
    last = run["rows"][-1]
    selected = [(address, label, base) for address, label, base in zip(steps[-1]["addresses"], last["labels"],
                baseline["rows"][-1]["labels"], strict=True) if address.startswith(roots)]
    return dict(mean_raw_signal=float(np.mean(raw)), endpoint_mean_nanog=n[-1], endpoint_mean_gata6=g[-1],
                cell_frames_changed=differences, endpoint_counts={str(s): sum(label == s for _, label, _ in selected) for s in (1, -1, 0)},
                endpoint_switches=[dict(address=a, label=l, sham=b) for a, l, b in selected if l != b])


def panel(name):
    folder = SOURCE / name
    control_path = folder / "control.json"
    tape_path = folder / "control-ligand.json.gz"
    control = read(control_path)
    if control["error"] is not None or control["status"] or control["tape_sha256"] != digest(tape_path):
        raise ValueError(f"Unqualified native tape for {name}")
    with gzip.open(tape_path, "rt") as f:
        tape = json.load(f)
    steps = [tape[k] for k in sorted(tape, key=float)]
    if steps[0]["time"][0] != 17. or steps[-1]["end"] != 20. or any(len(x["capacities"]) != len(x["addresses"])+1 for x in steps):
        raise ValueError(f"Unexpected clock or cavity count for {name}")
    transfers = [lineage_transfer(a, b) for a, b in zip(steps[:-1], steps[1:], strict=True)]
    model = replay.late.native.build(control["seed"], control["dt"], 20., "cpu", None)
    params, options = model.p, model.o
    if params.commit_strength <= 0. or params.commit_lock_nanog or options["clock_spread"] or options["part_from"] > len(steps[0]["addresses"]):
        raise ValueError(f"Unexpected frozen model options in {name}")
    records = {}
    for arm in ARMS:
        bdf, radau = [simulate(steps, transfers, params, options, arm, method) for method in ("BDF", "Radau")]
        errors = [np.max(np.abs(np.asarray(a["ng"]) - b["ng"])) for a, b in zip(bdf["rows"], radau["rows"], strict=True)]
        if (max(errors) > 1e-6 or max(bdf["max_amount_residual"], radau["max_amount_residual"]) > 1e-9
                or any(a["labels"] != b["labels"] for a, b in zip(bdf["rows"], radau["rows"], strict=True))):
            raise ValueError(f"Solver or conservation gate failed in {name}/{arm}")
        if arm == "native":
            sham = compare(bdf, control, steps)
            if sham["marker_error"] > 1e-5 or max(sham["raw_signal_error"], sham["ligand_amount_error"]) > 1e-6 or sham["label_differences"]:
                raise ValueError(f"Native replay mismatch in {name}: {sham}")
            baseline = bdf
        records[arm] = dict(outcomes=outcomes(bdf, baseline, steps, tuple(control["cohort"])),
                            solver_marker_error=float(max(errors)), **bdf)
        print(name, arm, 'switches', len(records[arm]["outcomes"]["endpoint_switches"]), flush=True)
    return name, dict(cohort=control["cohort"], sham=sham, arms=records)


def run(out, workers):
    inputs = [Path(__file__), PROTOCOL, Path(replay.__file__), *(SOURCE / name / file for name in PANELS
                                                              for file in ("control.json", "control-ligand.json.gz"))]
    pins = {str(path.resolve()): digest(path) for path in inputs}
    write_new(out / "cavity_registration.json", dict(inputs=pins, arms=ARMS, cap_pl=CAP, start=17., stop=20., panels=PANELS))
    with ProcessPoolExecutor(workers) as pool:
        panels = dict(pool.map(panel, PANELS))
    if any(digest(path) != expected for path, expected in pins.items()):
        raise ValueError("Cavity replay inputs changed")
    summary = {}
    for name, data in panels.items():
        write_new(out / f"cavity-{name}.json", data)
        summary[name] = dict(sham=data["sham"], cohort=data["cohort"],
                             arms={arm: {key: val for key, val in record.items() if key != "rows"}
                                   for arm, record in data["arms"].items()})
    write_new(out / "cavity_factorial.json", summary)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path, default=OUT)
    cli.add_argument("--workers", type=int, default=4)
    args = cli.parse_args()
    run(args.out, args.workers)
