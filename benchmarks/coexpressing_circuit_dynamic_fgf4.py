"""CPU dose comparison for the coexpressing circuit with endogenous FGF4."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import importlib.util
import json
from pathlib import Path

import numpy as np
from scipy.integrate import simpson, solve_ivp
from scipy.sparse import lil_matrix

ROOT = Path(__file__).resolve().parents[1]
RECONSTRUCTION = ROOT / "reviews/2026-12-18-claude-circuit-screen/bess.py"
PROTOCOL = ROOT / "docs/coexpressing_circuit_dynamic_fgf4_protocol.md"
OUT = Path("/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/coexpressing-circuit-dynamic-fgf4-v1")

spec = importlib.util.spec_from_file_location("coexpression_reconstruction", RECONSTRUCTION)
circuit = importlib.util.module_from_spec(spec)
spec.loader.exec_module(circuit)

SEEDS = tuple(range(6101, 6121))
AUDIT_SEEDS = SEEDS[:2]
PANELS = {
    "native": (1.0, "sensitivity", (1., .5, 0.)),
    "first_fluctuation": (1.0, "stock", (1., .5)),
    "higher_gain": (1.5, "sensitivity", (1., .5)),
    "uniform": (1.0, "none", (1., .5)),
}
HORIZONS = (100., 200.)
STEP = .1
HIGH_G, HIGH_N = 1.887012, 1.844183
COEXPRESSION_TARGET = 15.
THRESHOLDS = (.15, .20, .25)
FIXED_BRANCH = (.05751, .06628)


def jobs():
    return [(panel, dose, seed) for panel, (_, _, doses) in PANELS.items()
            for dose in doses for seed in (SEEDS if panel != "uniform" else SEEDS[:1])]


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def write_json(path, value):
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")
    tmp.replace(path)


def register(out):
    out.mkdir(parents=True, exist_ok=True)
    registration = dict(study=OUT.name, seeds=SEEDS, audit_seeds=AUDIT_SEEDS, panels=PANELS,
                        horizons=HORIZONS, sample_step=STEP, thresholds=THRESHOLDS,
                        threshold_references=dict(gata6=HIGH_G, nanog=HIGH_N),
                        coexpression_majority_duration=COEXPRESSION_TARGET,
                        scores=dict(majority=(circuit.n + 1) // 2, final_hold=5., min_cells_per_profile=2,
                                    relative_ligand_budget=1e-5, audit_marker_atol=2e-5, audit_dwell_atol=.2),
                        sources={str(path.relative_to(ROOT)): digest(path)
                                 for path in (Path(__file__).resolve(), RECONSTRUCTION, PROTOCOL)})
    path = out / "registration.json"
    if path.exists():
        if json.loads(path.read_text()) != json.loads(json.dumps(registration)):
            raise ValueError("Existing registration differs")
    else:
        write_json(path, registration)


def preparation(panel, seed):
    gain, variation, _ = PANELS[panel]
    rng = np.random.default_rng(seed)
    gradient = rng.uniform(-.10, .10, circuit.n)
    sensitivity = gain * (1. + gradient) if variation == "sensitivity" else np.full(circuit.n, gain)
    stock = np.full(circuit.n, .07)
    if variation == "stock":
        offsets = gradient - gradient.mean()
        stock *= 1. + .001 * offsets / np.max(np.abs(offsets))
    initial = np.vstack((np.zeros((2, circuit.n)), np.full(circuit.n, 2.8),
                         np.full(circuit.n, .25), stock))
    return initial, sensitivity


def sparse_jacobian():
    sparsity = lil_matrix(np.kron(np.ones((5, 5), dtype=bool), np.eye(circuit.n, dtype=bool)))
    sparsity[3*circuit.n:4*circuit.n, 4*circuit.n:] = circuit.NB > 0.
    return sparsity.tocsr()


def longest_runs(mask):
    """Length in circuit units between the first and last consecutive passing samples."""
    longest = np.zeros(mask.shape[1], dtype=int)
    active = np.zeros_like(longest)
    for row in mask:
        active = (active + 1) * row
        longest = np.maximum(longest, active)
    return np.maximum(longest - 1, 0) * STEP


def observe(times, states, perceived):
    g, n = states[:, :2].transpose(1, 0, 2)
    stages = {}
    for threshold in THRESHOLDS:
        positive = (g >= threshold * HIGH_G) & (n >= threshold * HIGH_N)
        majority = (positive.sum(axis=1) >= (circuit.n + 1) // 2)
        duration = float(longest_runs(majority[:, None])[0])
        occupied = times[majority]
        stages[str(threshold)] = dict(peak_fraction=float(positive.mean(axis=1).max()),
                                      majority_first=float(occupied[0]) if len(occupied) else None,
                                      majority_last=float(occupied[-1]) if len(occupied) else None,
                                      longest_majority=duration,
                                      majority_pass=duration >= COEXPRESSION_TARGET,
                                      median_cell_dwell=float(np.median(longest_runs(positive))))
    epi = (n >= .2 * HIGH_N) & (n >= 10. * g)
    pre = (g >= .2 * HIGH_G) & (g >= 10. * n)
    recent = slice(-round(5. / STEP) - 1, None)
    end = dict(epi=int(epi[-1].sum()), pre=int(pre[-1].sum()),
               double_positive=int(((n[-1] >= .2 * HIGH_N) & (g[-1] >= .2 * HIGH_G)).sum()),
               persistent_epi=int(epi[recent].all(axis=0).sum()),
               persistent_pre=int(pre[recent].all(axis=0).sum()))
    end["both_persistent"] = min(end["persistent_epi"], end["persistent_pre"]) >= 2
    ligand = dict(end_mean=float(perceived[-1].mean()), end_min=float(perceived[-1].min()),
                  end_max=float(perceived[-1].max()),
                  share_in_stable_clamped_interval=float(np.mean(
                      (perceived >= FIXED_BRANCH[0]) & (perceived <= FIXED_BRANCH[1]))))
    return dict(coexpression=stages, endpoint=end, read_ligand=ligand)


def simulate(job, method):
    panel, dose, seed = job
    initial, sensitivity = preparation(panel, seed)
    params = dict(circuit.P, vsf=dose * circuit.P["vsf"])
    times = np.arange(round(HORIZONS[-1] / STEP) + 1) * STEP
    solver = {"jac_sparsity": sparse_jacobian()} if method == "Radau" else {}
    result = solve_ivp(circuit.rhs, (0., times[-1]), initial.ravel(), args=(params, sensitivity - 1.),
                       method=method, t_eval=times, rtol=2e-9, atol=2e-11, **solver)
    if not result.success or len(result.t) != len(times):
        raise ValueError(f"Failed integration {job}/{method}: {result.message}")
    values = result.y.T.reshape(-1, *initial.shape)
    if not np.all(np.isfinite(values)) or values.min() < -1e-8 or values[:, 3].max() > 1. + 1e-8:
        raise ValueError(f"Nonphysical concentration {job}/{method}")
    markers = values[:, :2]
    produced = params["vsf"] * (markers[:, 1] ** params["z"]) / (
        params["Kaf"] ** params["z"] + markers[:, 1] ** params["z"]) + params["vex"]
    stock = values[:, 4]
    read = (stock @ circuit.NB.T) * sensitivity
    record = {}
    for horizon in HORIZONS:
        end = round(horizon / STEP) + 1
        t, f = times[:end], stock[:end].sum(axis=1)
        input_total = float(simpson(produced[:end].sum(axis=1), x=t))
        losses_total = float(params["kdf"] * simpson(f, x=t))
        residual = float(f[-1] - f[0] - input_total + losses_total)
        if abs(residual) > 1e-5 * max(1., f[0] + input_total):
            raise ValueError(f"FGF4 budget mismatch {job}/{method}/{horizon}: {residual}")
        score = observe(t, values[:end], read[:end])
        score["ligand_budget"] = dict(initial=float(f[0]), final=float(f[-1]), secretion=input_total,
                                      decay=losses_total, residual=residual)
        score["max_marker_cell_range"] = float(np.ptp(markers[:end], axis=2).max())
        record[str(horizon)] = score
    return record, times, values, read


def run_case(job):
    primary, times, states, read = simulate(job, "LSODA")
    panel, dose, seed = job
    audit = None
    if seed in AUDIT_SEEDS:
        checked, _, alternate, _ = simulate(job, "Radau")
        error = float(np.abs(states - alternate).max())
        times_match = all(
            abs(primary[t]["coexpression"][q]["longest_majority"]
                - checked[t]["coexpression"][q]["longest_majority"]) <= .2 + 1e-12
            for t in primary for q in primary[t]["coexpression"])
        labels_match = all(primary[t]["endpoint"] == checked[t]["endpoint"] for t in primary)
        audit = dict(max_state_error=error, dwell_agreement=times_match, endpoint_agreement=labels_match,
                     passed=error <= 2e-5 and times_match and labels_match)
    record = dict(panel=panel, dose=dose, seed=seed, solver_audit=audit, horizons=primary)
    # Save full trajectories for the two independently checked histories of each arm.
    trace = dict(t=times, states=states, read_ligand=read) if audit is not None else None
    return record, trace


def aggregate(rows):
    table = {}
    for panel, (_, _, doses) in PANELS.items():
        table[panel] = {}
        for key in map(str, doses):
            selected = [row["horizons"] for row in rows if row["panel"] == panel and str(row["dose"]) == key]
            table[panel][key] = {}
            for t in map(str, HORIZONS):
                scores = [item[t] for item in selected]
                ends = [item["endpoint"] for item in scores]
                stages = [item["coexpression"]["0.2"] for item in scores]
                table[panel][key][t] = dict(
                    histories=len(scores), both_profiles=sum(x["both_persistent"] for x in ends),
                    mean_pre_fraction=float(np.mean([x["pre"] for x in ends]) / circuit.n),
                    mean_epi_fraction=float(np.mean([x["epi"] for x in ends]) / circuit.n),
                    endpoint_pre_range=[min(x["pre"] for x in ends), max(x["pre"] for x in ends)],
                    endpoint_epi_range=[min(x["epi"] for x in ends), max(x["epi"] for x in ends)],
                    mean_endpoint_double_positive=float(np.mean([x["double_positive"] for x in ends]) / circuit.n),
                    end_median_read_ligand=float(np.median([x["read_ligand"]["end_mean"] for x in scores])),
                    median_peak_double_positive=float(np.median([x["peak_fraction"] for x in stages])),
                    median_cell_dwell=float(np.median([x["median_cell_dwell"] for x in stages])),
                    median_majority_duration=float(np.median([x["longest_majority"] for x in stages])),
                    majority_duration_range=[min(x["longest_majority"] for x in stages),
                                             max(x["longest_majority"] for x in stages)],
                    majority_duration_passes=sum(x["majority_pass"] for x in stages))
    return table


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=OUT)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    register(args.out)
    if (args.out / "summary.json").exists():
        raise FileExistsError("A completed output already exists")
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        rows = []
        for record, trace in pool.map(run_case, jobs()):
            rows.append(record)
            if trace is not None:
                suffix = f'{record["panel"]}-{record["dose"]:g}-{record["seed"]}'
                np.savez_compressed(args.out / f"trace-{suffix}.npz", **trace)
    if any(digest(ROOT / path) != sha for path, sha in json.loads(
            (args.out / "registration.json").read_text())["sources"].items()):
        raise ValueError("Pinned inputs changed during the study")
    audits = [r["solver_audit"] for r in rows if r["solver_audit"] is not None]
    summary = dict(runs=len(rows), solver_audits=len(audits), passed_solver_audits=sum(x["passed"] for x in audits),
                   results=aggregate(rows), histories=rows)
    write_json(args.out / "summary.json", summary)
    print(json.dumps({k: v for k, v in summary.items() if k != "histories"}, indent=2))


if __name__ == "__main__":
    main()
