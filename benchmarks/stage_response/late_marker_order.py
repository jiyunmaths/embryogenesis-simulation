"""Test within-cell crossing order against fixed-embryo late-pulse endpoints."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import root

from embryo.network_formation import MeanLigandCircuit
from benchmarks.stage_response import stage_inhibition_pulse as source


STATES = ["GATA6_only", "both", "NANOG_only", "neither"]
G, BOTH, N, NEITHER = range(4)
GROUPS = {"start": ("Fig. 2C", "t=6h", 50, 57),
          "vehicle": source.TEST["late_vehicle"],
          "pulse": ("Fig. 4C", "FGF/ERK inhibition-b", 19, 25)}
PUBLISHED = source.ROOT / "docs/published_circuit_config.json"
FRESH = source.ROOT / "docs/fresh_identity_protocol.json"
PROTOCOL = source.ROOT / "docs/late_marker_order_protocol.md"


def simulate_flow(flow, hours, nanog_first):
    """Exact occupancy of each start/end cohort for the declared crossing clocks."""
    if not 0 <= hours <= 2 or not 0 <= nanog_first <= 1:
        raise ValueError("Invalid time or route fraction")
    occupancy = np.zeros_like(flow)
    for origin, end in zip(*np.nonzero(flow)):
        mass = flow[origin, end]
        if origin == end:
            occupancy[origin, origin] += mass
        elif (origin, end) == (G, N):
            first = min(hours, 1.)
            second = max(hours - 1., 0.)
            middle = mass * (first - second)
            occupancy[G] += [mass * (1 - first), nanog_first * middle,
                             mass * second, (1 - nanog_first) * middle]
        elif (origin, end) in ((N, BOTH), (BOTH, G)):
            changed = hours / 2
            occupancy[origin, origin] += mass * (1 - changed)
            occupancy[origin, end] += mass * changed
        else:
            raise ValueError(f"No registered route for {origin} to {end}")
    np.testing.assert_allclose(occupancy.sum(axis=1), flow.sum(axis=1), atol=1e-14, rtol=0)
    return occupancy


def population_test(workbook):
    groups = source.read_groups(workbook, GROUPS)
    fractions = {arm: rows[:, [1, 2, 0]] / rows[:, 3, None] for arm, rows in groups.items()}
    means = {arm: np.r_[values.mean(axis=0), 0.] for arm, values in fractions.items()}
    start, vehicle = means["start"], means["vehicle"]
    fits = {}
    for arm in ("vehicle", "pulse"):
        end = means[arm]
        flow = np.zeros((4, 4))
        flow[G, N] = end[N] - vehicle[N]
        flow[G, G] = start[G] - flow[G, N]
        flow[BOTH, G] = end[G] - flow[G, G]
        flow[BOTH, BOTH] = start[BOTH] - flow[BOTH, G]
        flow[N, N] = vehicle[N]
        flow[N, BOTH] = start[N] - vehicle[N]
        if np.min(flow) < 0:
            raise ValueError("No feasible flows for this construction")
        np.testing.assert_allclose(flow.sum(axis=0), end, atol=1e-14, rtol=0)
        np.testing.assert_allclose(flow.sum(axis=1), start, atol=1e-14, rtol=0)
        paths = {}
        for route, mix in (("NANOG_first", 1.), ("GATA6_loss_first", 0.)):
            snapshots = []
            for t in (0., .5, 1., 1.5, 2.):
                occupancy = simulate_flow(flow, t, mix)
                snapshots.append({"hour": t, "all": occupancy.sum(axis=0).tolist(),
                                  "tagged_G_only": (occupancy[G] / start[G]).tolist()})
            paths[route] = snapshots
        errors = []
        for mix in np.linspace(0., 1., 101):
            endpoint = simulate_flow(flow, 2., mix).sum(axis=0)
            errors.append(float(np.max(np.abs(endpoint - end))))
        if max(errors) > 1e-14:
            raise ValueError("Endpoint reconstruction failed")
        # Sharp marginal bounds P(G at start and N at end), normalized by P(G).
        bounds = [max(0., start[G] + end[N] - 1.) / start[G], min(start[G], end[N]) / start[G]]
        fits[arm] = {"flow_start_by_end": flow.tolist(), "profiles": paths,
                     "tagged_conversion_fraction": float(flow[G, N] / start[G]),
                     "tagged_conversion_bounds_from_margins": bounds,
                     "worst_endpoint_fraction_error_for_101_mixtures": max(errors)}
    rng = np.random.default_rng(20261121)
    draws = {}
    for arm, values in fractions.items():
        indices = rng.integers(len(values), size=(10000, len(values)))
        draws[arm] = values[:, BOTH][indices].mean(axis=1)
    contrasts = {}
    for comparator in ("start", "vehicle"):
        error = 100 * (draws["pulse"] - draws[comparator])
        contrasts["pulse_minus_" + comparator] = {
            "both_difference_pp": 100 * (means["pulse"][BOTH] - means[comparator][BOTH]),
            "whole_embryo_bootstrap_95_pp": np.quantile(error, [.025, .975]).tolist()}
    return {"state_order": STATES, "embryos": {k: len(v) for k, v in groups.items()},
            "pooled_counts_G_only_both_N_only_ICM": {k: v[:, [1, 2, 0, 3]].sum(axis=0).tolist()
                                                    for k, v in groups.items()},
            "embryo_mean_fractions": {k: v.tolist() for k, v in means.items()},
            "arms": fits, "double_positive_contrasts": contrasts}


def reference_equilibria(model, cfg):
    roots = []
    for label in ("G_dominant", "N_dominant"):
        def fixed_rhs(t, state):
            return model.cell.rhs(state, cfg["signal"])

        run = solve_ivp(fixed_rhs, (0., cfg["duration"]), cfg["starts"][label],
                        method="Radau", rtol=1e-10, atol=1e-12)
        if not run.success:
            raise RuntimeError(run.message)
        polished = root(lambda x: fixed_rhs(0., x), run.y[:, -1], tol=1e-11)
        if not polished.success or max(abs(polished.fun)) > 1e-10:
            raise RuntimeError("Fixed-input reference equilibrium failed")
        roots.append(polished.x)
    if not (roots[0][0] > roots[1][0] and roots[0][1] < roots[1][1]):
        raise ValueError("Reference states are not distinct and oppositely ordered")
    return roots


def crossing(channel, threshold, direction):
    def event(t, state):
        return state[channel] - threshold
    event.direction = direction
    return event


def circuit_test():
    cfg, parent = (json.loads(path.read_text()) for path in (PUBLISHED, FRESH))
    model = MeanLigandCircuit(cfg["parameters"], parent["ligand_parameters"], 1, cfg["signal"])
    g_state, n_state = reference_equilibria(model, cfg)
    y0 = np.r_[g_state, cfg["signal"], 0., 0.]
    supply = model.ligand["kdf"] * cfg["signal"] - model.production(y0)[0]
    if supply < 0:
        raise ValueError("Vehicle reference requires negative external supply")
    fractions = np.array([.25, .5, .75])
    g_thresholds = n_state[0] + fractions * (g_state[0] - n_state[0])
    n_thresholds = g_state[1] + fractions * (n_state[1] - g_state[1])
    events = [crossing(0, g, -1) for g in g_thresholds] + [crossing(1, n, 1) for n in n_thresholds]
    arms = {}
    for arm in ("vehicle", "ideal_blockade"):
        def rhs(t, y):
            rates = model.augmented_rhs(t, y)
            if arm == "ideal_blockade":
                # At zero effective input the receptor can no longer activate ERK.
                rates[3] = model.cell.rhs(y[:4], 0.)[3]
            rates[4] += supply
            return rates

        if arm == "vehicle":
            np.testing.assert_allclose(rhs(0., y0)[:5], 0., atol=1e-10)
        runs = []
        for method in ("BDF", "Radau"):
            run = solve_ivp(rhs, (0., 20.), y0, method=method, dense_output=True,
                            rtol=1e-10, atol=1e-12, max_step=.1, events=events)
            if not run.success:
                raise RuntimeError(run.message)
            if np.min(run.y[:5]) < -1e-9 or np.max(run.y[:4] - model.cell.upper_bounds[:, None]) > 1e-9:
                raise ValueError("Circuit left physical bounds")
            np.testing.assert_allclose(run.y[4] - y0[4], run.y[5] - run.y[6] + supply * run.t,
                                       atol=1e-9, rtol=0)
            runs.append(run)
        grid = np.linspace(0., 20., 401)
        discrepancy = float(np.max(np.abs(runs[0].sol(grid) - runs[1].sol(grid))))
        if discrepancy > 1e-6:
            raise ValueError("Solvers disagree on circuit trajectory")
        first_times = []
        for t_bdf, t_radau in zip(runs[0].t_events, runs[1].t_events, strict=True):
            np.testing.assert_allclose(t_bdf, t_radau, rtol=0, atol=1e-6)
            first_times.append(float(t_radau[0]) if len(t_radau) else None)
        g_times, n_times = first_times[:3], first_times[3:]
        orders = []
        for tg in g_times:
            row = []
            for tn in n_times:
                if tg is None or tn is None:
                    order = "neither_crossed" if tg is None and tn is None else (
                        "NANOG_crossed_only" if tg is None else "GATA6_crossed_only")
                elif abs(tg - tn) <= 1e-6:
                    order = "unresolved"
                else:
                    order = "NANOG_first" if tn < tg else "GATA6_loss_first"
                row.append(order)
            orders.append(row)
        arms[arm] = {"G_loss_model_times": g_times, "N_gain_model_times": n_times,
                     "orders_rows_G_cols_N": orders, "two_model_unit_state": runs[1].sol(2.)[:5].tolist(),
                     "end_state": runs[1].y[:5, -1].tolist(), "max_solver_difference": discrepancy}
    return {"G_ref": g_state.tolist(), "N_ref": n_state.tolist(), "initial_F": cfg["signal"],
            "external_supply": supply, "threshold_fractions": fractions.tolist(),
            "G_thresholds": g_thresholds.tolist(), "N_thresholds": n_thresholds.tolist(),
            "model_time_horizon": 20., "arms": arms}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workbook", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    if source.sha(args.workbook) != source.WORKBOOK_SHA:
        raise ValueError("Unexpected workbook revision")
    inputs = (args.workbook, Path(__file__), Path(source.__file__), PROTOCOL, PUBLISHED, FRESH,
              *(source.ROOT / "embryo" / name for name in ("tristable.py", "network_formation.py", "spatial_ligand.py")))
    result = {"sha256": {p.name: source.sha(p) for p in inputs},
              "population": population_test(args.workbook), "circuit": circuit_test()}
    args.output.parent.mkdir(exist_ok=True, parents=True)
    with args.output.open("x") as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write("\n")
