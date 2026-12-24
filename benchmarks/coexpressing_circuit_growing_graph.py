"""Divide the delayed-gain circuit on the periodic material contact tiling."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import json
from pathlib import Path
from unittest.mock import patch

import numpy as np
from scipy.integrate import simpson, solve_ivp

from benchmarks import coexpressing_circuit_delayed_gain as delayed
from embryo.extracellular_amount import transfer_amount

base = delayed.base
OUT = delayed.OUT.with_name("coexpressing-circuit-growing-graph-v1")
PROTOCOL = base.ROOT / "docs/coexpressing_circuit_growing_graph_protocol.md"
EARLY = (6, 12)
GAIN_START, LATE, END = 8, 200, 220
SHAPES = ((5, 5), (10, 5), (10, 10))
PARAMS = delayed.PARAMS
TIMES = np.arange(round(END / base.STEP) + 1) * base.STEP


@lru_cache(None)
def graph(shape):
    """Face-length reception on periodic rectangles within a fixed 5-by-5 domain."""
    nx, ny = shape
    cells = np.arange(nx * ny).reshape(shape)
    dx, dy = 5. / nx, 5. / ny
    weights = np.zeros((cells.size, cells.size))
    for axis, face in ((0, dy), (1, dx)):
        for shift in (-1, 1):
            weights[cells.ravel(), np.roll(cells, shift, axis=axis).ravel()] = face
    np.fill_diagonal(weights, weights.sum(axis=1) / 4.)
    weights /= weights.sum(axis=1, keepdims=True)
    np.testing.assert_allclose(weights.sum(axis=1), 1., atol=1e-14, rtol=0.)
    return weights


def bounds(start, stop):
    return TIMES[round(start / base.STEP):round(stop / base.STEP) + 1]


def integrate(state, sensitivity, shape, start, stop, method):
    weights = graph(shape)
    times = bounds(start, stop)
    with patch.multiple(base.circuit, n=len(weights), NB=weights):
        options = {"jac_sparsity": base.sparse_jacobian()} if method == "Radau" else {}
        result = solve_ivp(base.circuit.rhs, (start, stop), state.ravel(),
                           args=(PARAMS, sensitivity - 1.), method=method, t_eval=times,
                           rtol=2e-9, atol=2e-11, **options)
    if not result.success or not np.array_equal(result.t, times):
        raise ValueError(f"{method} failed t={start}–{stop}: {result.message}")
    values = result.y.T.reshape(-1, *state.shape)
    # At late boundaries the interpolant may differ from the exact transfer by roundoff.
    np.testing.assert_allclose(values[0], state, rtol=0., atol=5e-12)
    values[0] = state
    return values


def divide(state, sensitivity, level):
    """Return the new state, sensitivities, mother index and transfer audit."""
    nx, ny = SHAPES[level]
    axis = level
    child_shape = SHAPES[level + 1]
    parent = np.repeat(np.arange(nx * ny).reshape(nx, ny), 2, axis=axis).ravel()
    transfer = np.zeros((parent.size, nx * ny))
    transfer[np.arange(parent.size), parent] = .5
    old_volume = 25. / len(sensitivity)
    new_volume = old_volume / 2.
    extensive = (0, 1, 2, 4)
    values = state[:, parent].copy()
    for variable in extensive:
        amounts = transfer_amount(old_volume * state[variable], transfer)
        np.testing.assert_array_equal(values[variable], amounts / new_volume)
    error = float(np.max(abs(new_volume * values[list(extensive)].sum(axis=1)
                             - old_volume * state[list(extensive)].sum(axis=1))))
    np.testing.assert_allclose(error, 0., atol=1e-12)
    # A graph-preserving clone of the maternal contexts must commute with the RHS.
    maternal = graph(SHAPES[level])
    clone = maternal[parent][:, parent] / 2.
    np.testing.assert_allclose(clone.sum(axis=1), 1., atol=1e-14, rtol=0.)
    with patch.multiple(base.circuit, n=len(maternal), NB=maternal):
        reference = base.circuit.rhs(0., state.ravel(), PARAMS, sensitivity - 1.).reshape(5, -1)
    with patch.multiple(base.circuit, n=len(clone), NB=clone):
        lifted = base.circuit.rhs(0., values.ravel(), PARAMS, sensitivity[parent] - 1.).reshape(5, -1)
    np.testing.assert_allclose(lifted, reference[:, parent], rtol=0., atol=1e-12)
    raw_before = (maternal @ state[4])[parent]
    raw_after = graph(child_shape) @ values[4]
    audit = dict(amount_error=error,
                 max_clone_rhs_error=float(abs(lifted - reference[:, parent]).max()),
                 max_contact_read_change=float(abs(raw_after - raw_before).max()))
    return values, sensitivity[parent], parent, audit


def inventory(phase, times):
    if not np.isfinite(phase).all() or phase.min() < -1e-8 or phase[:, 3].max() > 1. + 1e-8:
        raise ValueError("Nonphysical circuit state")
    volume = 25. / phase.shape[2]
    n, stock = phase[:, 1], phase[:, 4]
    potential = n ** PARAMS["z"]
    source = PARAMS["vsf"] * potential / (PARAMS["Kaf"] ** PARAMS["z"] + potential) + PARAMS["vex"]
    produced = volume * simpson(source.sum(axis=1), x=times)
    amount = volume * stock.sum(axis=1)
    decay = PARAMS["kdf"] * simpson(amount, x=times)
    scale = max(1., amount[0] + produced)
    error = float(abs(amount[-1] - amount[0] - produced + decay) / scale)
    if error > 1e-5:
        raise ValueError(f"Ligand inventory mismatch: {error}")
    return error


def half_trajectory(seed, early, increase, method):
    state, sensitivity = base.preparation("native", seed)
    before, after, errors = [], [], []
    events = sorted((0, early, GAIN_START, LATE))
    for start, stop in zip(events[:-1], events[1:], strict=True):
        if start == early:
            # Reassign the volume and amount on the two sides of abscission.
            active = sensitivity * (1.5 if increase and start >= GAIN_START else 1.)
            state, _, parent, birth = divide(state, active, 0)
            sensitivity = sensitivity[parent]
        level = int(start >= early)
        active = sensitivity * (1.5 if increase and start >= GAIN_START else 1.)
        phase = integrate(state, active, SHAPES[level], start, stop, method)
        errors.append(inventory(phase, bounds(start, stop)))
        phases = before if level == 0 else after
        phases.append(phase if not phases else phase[1:])
        state = phase[-1]
    return np.concatenate(before), np.concatenate(after), sensitivity, parent, birth, max(errors)


def labels(states):
    g, n = states[..., 0, :], states[..., 1, :]
    return np.where((n >= .2 * base.HIGH_N) & (n >= 10. * g), 1,
                    np.where((g >= .2 * base.HIGH_G) & (g >= 10. * n), -1, 0))


def dp(states, threshold):
    return (states[..., 0, :] >= threshold * base.HIGH_G) & (states[..., 1, :] >= threshold * base.HIGH_N)


def coexpression(before, after, early, parent):
    result = {}
    for q in base.THRESHOLDS:
        pre, post = dp(before, q), dp(after, q)
        np.testing.assert_array_equal(pre[-1, parent], post[0])
        majority = np.r_[2 * pre[:-1].sum(axis=1) > pre.shape[1],
                         2 * post.sum(axis=1) > post.shape[1]]
        episode = delayed.first_episode(majority)
        covers_birth = episode["start"] is not None and episode["start"] <= early <= episode["end"]
        end = round((episode["end"] - early) / base.STEP) + 1 if covers_birth else 0
        per_cell = int(np.sum(base.longest_runs(post[:end]) >= 15.))
        result[str(q)] = dict(episode, covers_birth=covers_birth, passed=covers_birth and episode["duration"] >= 15.,
                              daughters_with_15_units=per_cell)
    return result


def marker_counts(states):
    final = labels(states)
    both = {name: int(np.sum((final == kind).all(axis=0))) for name, kind in (("epi", 1), ("pre", -1))}
    return dict(both, present=min(both.values()) >= 2)


def inheritance(qualified, daughter_path, parent, uncut_path, horizon):
    roster = labels(qualified)
    maternal = roster[-1]
    eligible = (roster == maternal).all(axis=0) & (maternal != 0)
    last = round((horizon - LATE) / base.STEP) + 1
    daughters = labels(daughter_path[:last])
    held = labels(uncut_path[:last])
    np.testing.assert_array_equal(daughters[0], maternal[parent])
    stayed = (daughters == maternal[parent]).all(axis=0)
    mother_stayed = (held == maternal).all(axis=0)
    paired = np.bincount(parent, weights=stayed, minlength=len(maternal))
    result = {}
    for name, kind in (("epi", 1), ("pre", -1)):
        use = eligible & (maternal == kind)
        result[name] = dict(eligible=int(use.sum()), both=int((use & (paired == 2)).sum()),
                            one=int((use & (paired == 1)).sum()), neither=int((use & (paired == 0)).sum()),
                            uncut_retained=int((use & mother_stayed).sum()))
    result["both_assessable"] = min(result[name]["eligible"] for name in ("epi", "pre")) >= 2
    result["both_inherited"] = min(result[name]["both"] for name in ("epi", "pre")) >= 2
    return result


def simulate(seed, early, increase, method):
    before, after, sensitivity, parent, early_birth, budget = half_trajectory(seed, early, increase, method)
    active = sensitivity * (1.5 if increase else 1.)
    values, daughter_sensitivity, mother, late_birth = divide(after[-1], active, 1)
    divided = integrate(values, daughter_sensitivity, SHAPES[2], LATE, END, method)
    uncut = integrate(after[-1], active, SHAPES[1], LATE, END, method)
    budget = max(budget, inventory(divided, bounds(LATE, END)), inventory(uncut, bounds(LATE, END)))
    marker = {}
    for t in (100, LATE):
        last = round((t - early) / base.STEP) + 1
        marker[str(t)] = marker_counts(after[last - 51:last])
    phases = coexpression(before, after, early, parent)
    persistence = {str(t): inheritance(after[-51:], divided, mother, uncut, t) for t in (210, END)}
    result = dict(seed=seed, early=early, gain_switch=increase, dp=phases, marker_counts=marker,
                  inheritance=persistence, max_ligand_budget_error=budget,
                  early_birth=early_birth, late_birth=late_birth,
                  joint=phases["0.2"]["passed"] and persistence["210"]["both_inherited"])
    return result, (before, after, divided, uncut)


def worker(seed):
    rows = []
    for early in EARLY:
        for increase in (False, True):
            row, paths = simulate(seed, early, increase, "LSODA")
            audit = None
            if seed in base.AUDIT_SEEDS:
                alternate, checks = simulate(seed, early, increase, "Radau")
                error = max(float(abs(a - b).max()) for a, b in zip(paths, checks, strict=True))
                scores = all(row[key] == alternate[key] for key in ("marker_counts", "inheritance", "joint"))
                dwell = all(abs(a["duration"] - alternate["dp"][q]["duration"]) <= .2 + 1e-12
                            and a["passed"] == alternate["dp"][q]["passed"] for q, a in row["dp"].items())
                audit = dict(max_error=error, scores_match=scores, duration_match=dwell,
                             passed=error <= 2e-5 and scores and dwell)
            rows.append(dict(row, audit=audit))
    print(f"Finished {seed}", flush=True)
    return rows


def summarize(rows):
    table = {}
    for early in EARLY:
        for increase in (False, True):
            group = [row for row in rows if row["early"] == early and row["gain_switch"] == increase]
            dp_runs = [row["dp"]["0.2"] for row in group]
            family = {}
            for t in ("210", str(END)):
                family[t] = {
                    name: {k: sum(row["inheritance"][t][name][k] for row in group)
                           for k in ("eligible", "both", "one", "neither", "uncut_retained")}
                    for name in ("epi", "pre")}
            table[f"{early}-{'switch' if increase else 'constant'}"] = dict(
                histories=len(group), dp_passes=sum(row["passed"] for row in dp_runs),
                dp_median=float(np.median([row["duration"] for row in dp_runs])),
                dp_range=[min(row["duration"] for row in dp_runs), max(row["duration"] for row in dp_runs)],
                individual_dp_15_range=[min(row["daughters_with_15_units"] for row in dp_runs),
                                        max(row["daughters_with_15_units"] for row in dp_runs)],
                both_profiles_100=sum(row["marker_counts"]["100"]["present"] for row in group),
                both_profiles_200=sum(row["marker_counts"][str(LATE)]["present"] for row in group),
                both_fates_inherited_210=sum(row["inheritance"]["210"]["both_inherited"] for row in group),
                both_fates_inherited_220=sum(row["inheritance"][str(END)]["both_inherited"] for row in group),
                joint=sum(row["joint"] for row in group), families=family)
    return table


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=OUT)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    np.testing.assert_allclose(graph(SHAPES[0]), base.circuit.NB, atol=1e-14, rtol=0.)
    sources = (Path(__file__).resolve(), PROTOCOL, Path(delayed.__file__).resolve(), Path(base.__file__).resolve(),
               base.RECONSTRUCTION, Path(transfer_amount.__code__.co_filename).resolve(),
               delayed.OUT / "registration.json", delayed.OUT / "summary.json")
    registered = dict(seeds=base.SEEDS, audit_seeds=base.AUDIT_SEEDS, early_split=EARLY, gain_step=GAIN_START,
                      late_split=LATE, stop=END, shapes=SHAPES, read_interval=base.STEP,
                      pins={str(path): base.digest(path) for path in sources})
    args.out.mkdir(parents=True, exist_ok=True)
    path = args.out / "registration.json"
    if path.is_file() and json.loads(path.read_text()) != json.loads(json.dumps(registered)):
        raise ValueError("Existing registration differs")
    if (args.out / "summary.json").exists():
        raise FileExistsError("Completed result already exists")
    base.write_json(path, registered)
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        rows = [row for batch in pool.map(worker, base.SEEDS) for row in batch]
    if any(base.digest(Path(path)) != sha for path, sha in registered["pins"].items()):
        raise ValueError("A pinned input changed")
    audits = [row["audit"] for row in rows if row["audit"] is not None]
    table = summarize(rows)
    result = dict(histories=len(base.SEEDS), arms=len(rows), audits=len(audits),
                  passed_audits=sum(a["passed"] for a in audits), table=table, records=rows)
    base.write_json(args.out / "summary.json", result)
    print(json.dumps({k: v for k, v in result.items() if k != "records"}, indent=2), flush=True)


if __name__ == "__main__":
    main()
