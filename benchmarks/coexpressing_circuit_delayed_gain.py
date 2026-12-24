"""Test a delayed gain step without resetting the evolving half-dose FGF4 stock."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

import numpy as np
from scipy.integrate import simpson, solve_ivp

from benchmarks import coexpressing_circuit_dynamic_fgf4 as base

OUT = base.OUT.with_name("coexpressing-circuit-delayed-gain-v1")
PROTOCOL = base.ROOT / "docs/coexpressing_circuit_delayed_gain_protocol.md"
SWITCHES = (*np.arange(0., 20.5, .5).tolist(), 24., 32., 48., None)
TIMES = np.arange(round(base.HORIZONS[-1] / base.STEP) + 1) * base.STEP
PARAMS = dict(base.circuit.P, vsf=.5 * base.circuit.P["vsf"])
POSITIONS = {t: round(t / base.STEP) for t in SWITCHES if t is not None}


def input_paths():
    return (Path(__file__).resolve(), PROTOCOL, Path(base.__file__).resolve(), base.RECONSTRUCTION,
            base.OUT / "registration.json", base.OUT / "summary.json")


def register(path):
    path.mkdir(parents=True, exist_ok=True)
    evidence = dict(study=OUT.name, switches=SWITCHES, seeds=base.SEEDS, audit_seeds=base.AUDIT_SEEDS,
                    horizons=base.HORIZONS, half_production_factor=.5, high_gain=1.5,
                    sample_step=base.STEP, thresholds=base.THRESHOLDS, minimum_first_phase=15.,
                    sources={str(p): base.digest(p) for p in input_paths()})
    registration = path / "registration.json"
    if registration.exists():
        if json.loads(registration.read_text()) != json.loads(json.dumps(evidence)):
            raise ValueError("Existing registration differs")
    else:
        base.write_json(registration, evidence)
    return evidence


def integrate(initial, sensitivity, times, method):
    options = {"jac_sparsity": base.sparse_jacobian()} if method == "Radau" else {}
    result = solve_ivp(base.circuit.rhs, (times[0], times[-1]), initial.ravel(),
                       args=(PARAMS, sensitivity - 1.), method=method, t_eval=times,
                       rtol=2e-9, atol=2e-11, **options)
    if not result.success or not np.array_equal(result.t, times):
        raise ValueError(f"{method} failed from t={times[0]}: {result.message}")
    values = result.y.T.reshape(-1, *initial.shape)
    # The interpolated initial sample can differ from the solver input by a few ulps.
    np.testing.assert_allclose(values[0], initial, rtol=0., atol=3e-15)
    values[0] = initial
    return values


def branch(prefix, sensitivity, switch, method):
    if switch is None:
        return prefix
    start = POSITIONS[switch]
    continuation = integrate(prefix[start], 1.5 * sensitivity, TIMES[start:], method)
    return np.concatenate((prefix[:start], continuation), axis=0)


def first_episode(mask):
    beginnings = np.flatnonzero(mask & ~np.r_[False, mask[:-1]])
    if not len(beginnings):
        return dict(start=None, end=None, duration=0., episodes=0)
    start = int(beginnings[0])
    stops = np.flatnonzero(mask & ~np.r_[mask[1:], False])
    end = int(stops[0])
    return dict(start=float(TIMES[start]), end=float(TIMES[end]),
                duration=(end - start) * base.STEP, episodes=len(beginnings))


def score(states, sensitivity, switch):
    g, n, _, erk, stock = states.transpose(1, 0, 2)
    if not np.isfinite(states).all() or states.min() < -1e-8 or erk.max() > 1. + 1e-8:
        raise ValueError("Nonphysical state in delayed-gain integration")
    native_read = (stock @ base.circuit.NB.T) * sensitivity
    signal = native_read.copy()
    if switch is not None:
        signal[POSITIONS[switch]:] *= 1.5
    production = (PARAMS["vsf"] * n ** PARAMS["z"]
                  / (PARAMS["Kaf"] ** PARAMS["z"] + n ** PARAMS["z"])) + PARAMS["vex"]
    records = {}
    for horizon in base.HORIZONS:
        k = round(horizon / base.STEP) + 1
        snapshot = base.observe(TIMES[:k], states[:k], signal[:k])
        episodes = {}
        for q in base.THRESHOLDS:
            positive = (g[:k] >= q * base.HIGH_G) & (n[:k] >= q * base.HIGH_N)
            episodes[str(q)] = first_episode(positive.sum(axis=1) >= (base.circuit.n + 1) // 2)
        total = stock[:k].sum(axis=1)
        secreted = float(simpson(production[:k].sum(axis=1), x=TIMES[:k]))
        lost = float(PARAMS["kdf"] * simpson(total, x=TIMES[:k]))
        residual = float(total[-1] - total[0] - secreted + lost)
        scaled_error = abs(residual) / max(1., total[0] + secreted)
        if scaled_error > 1e-5:
            raise ValueError(f"FGF4 budget failed at onset {switch}, horizon {horizon}: {residual}")
        snapshot.update(first_majority=episodes,
                        joint_pass=(episodes["0.2"]["duration"] >= 15. and snapshot["endpoint"]["both_persistent"]),
                        ligand_budget=dict(secreted=secreted, lost=lost, residual=residual,
                                           relative_error=scaled_error))
        records[str(horizon)] = snapshot
    event = None
    if switch is not None:
        k = POSITIONS[switch]
        event = dict(time=switch, mean_raw_ligand=float(native_read[k].mean()),
                     mean_read_after=float(signal[k].mean()), total_stock=float(stock[k].sum()),
                     double_positive=int(np.sum((g[k] >= .2 * base.HIGH_G) & (n[k] >= .2 * base.HIGH_N))))
    return dict(switch=switch, horizons=records, switch_state=event)


def audit(primary, alternate, states, checked):
    error = float(np.abs(states - checked).max())
    pa, qa = primary["horizons"], alternate["horizons"]
    endpoints = all(pa[t]["endpoint"] == qa[t]["endpoint"] for t in pa)
    durations = all(abs(pa[t]["first_majority"][q]["duration"] - qa[t]["first_majority"][q]["duration"]) <= .2 + 1e-12
                    for t in pa for q in pa[t]["first_majority"])
    joint = all(pa[t]["joint_pass"] == qa[t]["joint_pass"] for t in pa)
    return dict(max_state_error=error, endpoint_agreement=endpoints, duration_agreement=durations,
                joint_score_agreement=joint, passed=error <= 2e-5 and endpoints and durations and joint)


def history(seed):
    initial, sensitivity = base.preparation("native", seed)
    untreated = integrate(initial, sensitivity, TIMES, "LSODA")
    other = integrate(initial, sensitivity, TIMES, "Radau") if seed in base.AUDIT_SEEDS else None
    records = []
    for switch in SWITCHES:
        states = branch(untreated, sensitivity, switch, "LSODA")
        scored = score(states, sensitivity, switch)
        check = None
        if other is not None:
            checked = branch(other, sensitivity, switch, "Radau")
            check = audit(scored, score(checked, sensitivity, switch), states, checked)
        records.append(dict(scored, seed=seed, solver_audit=check))
    print(f"Finished {seed}, {len(records)} switches and controls", flush=True)
    return records


def control_recount(rows):
    source = json.loads((base.OUT / "summary.json").read_text())
    expected = {(r["seed"], r["panel"]): r["horizons"] for r in source["histories"] if r["dose"] == .5}
    for record in rows:
        if record["switch"] not in (None, 0.):
            continue
        panel = "native" if record["switch"] is None else "higher_gain"
        reference = expected[record["seed"], panel]
        for k, row in record["horizons"].items():
            if row["endpoint"] != reference[k]["endpoint"] or row["coexpression"] != reference[k]["coexpression"]:
                raise ValueError(f"Constant-gain control failed for {record['seed']}/{panel}/t{str(k)}")


def summarize(rows):
    output = {}
    for switch in SWITCHES:
        group = [record for record in rows if record["switch"] == switch]
        name = "never" if switch is None else str(switch)
        output[name] = {}
        for t in map(str, base.HORIZONS):
            records = [row["horizons"][t] for row in group]
            duration = [r["first_majority"]["0.2"]["duration"] for r in records]
            output[name][t] = dict(
                histories=len(records), median_first_majority=float(np.median(duration)),
                range_first_majority=[min(duration), max(duration)],
                first_majority_passes=sum(d >= 15. for d in duration),
                reentry_histories=sum(r["first_majority"]["0.2"]["episodes"] > 1 for r in records),
                later_longest_passes=sum(r["coexpression"]["0.2"]["majority_pass"]
                                          and r["first_majority"]["0.2"]["duration"] < 15. for r in records),
                mixed=sum(r["endpoint"]["both_persistent"] for r in records),
                joint=sum(r["joint_pass"] for r in records),
                mean_terminal_pre_fraction=float(np.mean([r["endpoint"]["pre"] for r in records]) / base.circuit.n))
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=OUT)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    registration = register(args.out)
    if (args.out / "summary.json").exists():
        raise FileExistsError("A completed output already exists")
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        rows = [record for group in pool.map(history, base.SEEDS) for record in group]
    control_recount(rows)
    if any(base.digest(Path(path)) != sha for path, sha in registration["sources"].items()):
        raise ValueError("Registered inputs changed during integration")
    checks = [row["solver_audit"] for row in rows if row["solver_audit"] is not None]
    table = summarize(rows)
    summary = dict(trajectories=len(rows), controls_reproduced=True, audits=len(checks),
                   audits_passed=sum(r["passed"] for r in checks), schedules=table, histories=rows)
    base.write_json(args.out / "summary.json", summary)
    for switch, schedule in table.items():
        print(switch, schedule[str(base.HORIZONS[-1])], flush=True)


if __name__ == "__main__":
    main()
