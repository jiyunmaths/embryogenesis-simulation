"""Forecast Saiz MEKi responses with the well-mixed ICM reduction of the lead circuit.

Only the prepared split metadata and the four early calibration litters are read.
The early outcomes are used for diagnostics, with no fitting of the core circuit.
"""

import argparse
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

from benchmarks import blastocyst_dividing_zygote_cavitation as reference
from benchmarks import coupled_lead_confirmation as lead
from benchmarks.stage_response import benchmark
from embryo import lens_hydraulics, live_cavity, reference_model
from embryo.regulation import RegulatoryNetwork


OUT = benchmark.REPO / "output/late-meki-contest-v1/work/core.json"
HOURS_PER_UNIT = 1.6
FIRST_ICM = 9.
LATE_START = {"R4": 21.5, "R6": 24.5}
LATE_HOURS = {"R4": 20., "R6": 15.}
ICM_CELLS = 22  # Existing live-image ICM count target near 64 total cells.
PARAMETERS = reference.REG_CFG
MARKERS = RegulatoryNetwork(np.eye(ICM_CELLS), **{
    key: PARAMETERS[key] for key in ("alpha", "K", "tau_g", "tau_f")
})
N_STAR, G_STAR = MARKERS.uniform()[[0, ICM_CELLS]]
CAPACITY = PARAMETERS["eta"] * reference.V_CELLS_TOT
SECRETION_PER_SITE = reference.Q_TOT / ICM_CELLS
LOSS_RATE = PARAMETERS["theta"] + reference.U_TOT / CAPACITY
COMMIT = {**reference_model.SETTINGS, **lead.MODEL}


def initial_state(seed):
    """Fixed ICM prior at 32 total cells, with a small centered NANOG fluctuation."""
    perturbation = np.random.default_rng(seed).standard_normal(ICM_CELLS)
    perturbation -= perturbation.mean()
    perturbation *= COMMIT["seed_spread"] / perturbation.std()
    nanog = N_STAR * (1. + perturbation)
    gata6 = np.full(ICM_CELLS, G_STAR)
    # Start the pool at the secretion/loss balance for the initialized mean NANOG.
    ligand_concentration = SECRETION_PER_SITE * nanog.sum() / (CAPACITY * LOSS_RATE)
    return np.r_[nanog, gata6, ligand_concentration, 0., 0.]


def integrate(seed, state, memory, start, end, inhibited, dt, solver, rtol, atol):
    """Integrate the ligand stock and both markers, with the lead memory update per step."""
    n = ICM_CELLS
    memory_times = COMMIT["commit_time"] * np.exp(COMMIT["commit_spread"] * np.array([
        lens_hydraulics.seed_deviate(f"commit|{seed}", (f"icm:{site}", "")) for site in range(n)
    ]))
    decay = LOSS_RATE / PARAMETERS["tau_f"]
    production = SECRETION_PER_SITE / (CAPACITY * PARAMETERS["tau_f"])
    rate_floor = 1. / lead.CONFIG["clock"]
    bias_scale = lead.CONFIG["clock_z"] ** 2
    initial_stock = state[2*n]
    initial_budget = state[-2:].copy()
    while start < end - 1e-12:
        right = min(end, start + dt)
        if start < lead.T_GAIN < right:
            right = lead.T_GAIN
        gain = 0. if inhibited else (lead.GAIN if start >= lead.T_GAIN else 1.)
        offset = COMMIT["commit_strength"] * memory

        def rhs(_, x):
            nanog, gata6, ligand = x[:n], x[n:2*n], x[2*n]
            sensed = gain * ligand + offset
            z = sensed * gata6 / PARAMETERS["K"] ** 2
            bias_sq = (nanog / N_STAR - gata6 / G_STAR) ** 2
            speed = rate_floor + (1. - rate_floor) * bias_sq / (bias_scale + bias_sq)
            secretion = production * nanog.sum()
            loss = decay * ligand
            return np.r_[speed * (PARAMETERS["alpha"] / (1. + z*z) - nanog),
                         speed * (sensed / (1. + nanog*nanog) - gata6) / PARAMETERS["tau_g"],
                         secretion - loss, secretion, loss]

        sol = solve_ivp(rhs, (start, right), state, method=solver, rtol=rtol, atol=atol)
        if not sol.success or not np.all(np.isfinite(sol.y)) or np.any(sol.y < 0.):
            raise RuntimeError(f"Core chemistry failed for {seed} over [{start}, {right}]: {sol.message}")
        state = sol.y[:, -1]
        activation = (state[n:2*n] / COMMIT["commit_threshold"]) ** 4
        memory = memory - np.expm1(-(right - start) / memory_times) * (activation / (1. + activation) - memory)
        start = right
    budget = state[-2:] - initial_budget
    residual = abs(state[2*n] - initial_stock - budget[0] + budget[1]) * CAPACITY
    if residual > 1e-9:
        raise RuntimeError(f"Core extracellular balance exceeded 1e-9 amount units: {residual:g}")
    return state, memory, float(residual)


def score_state(state):
    n = ICM_CELLS
    label = MARKERS.classify(np.r_[state[:2*n], np.full(n, state[2*n])])
    return {name: int(np.count_nonzero(label == code)) for name, code in (("EPI", 1), ("PRE", -1), ("unresolved", 0))}


def run_windows(windows, dt, solver, rtol, atol):
    results = defaultdict(dict)
    controls = {}
    for seed in lead.SEEDS:
        schedule = live_cavity.division_schedule(seed, 1)[1]
        count = 1
        crossings = {}
        for when, (_, mothers) in schedule.items():
            count += len(mothers)
            for nominal in (32, 104, 128):
                if count >= nominal:
                    crossings.setdefault(nominal, when)
        if crossings != {32: FIRST_ICM, 104: LATE_START['R4'], 128: LATE_START['R6']}:
            raise ValueError(f"Full lead stage clock changed: {crossings}")
        state = initial_state(seed)
        memory = np.zeros(ICM_CELLS)
        when = FIRST_ICM
        for mark in sorted({point for interval in windows.values() for point in interval}):
            state, memory, residual = integrate(seed, state, memory, when, mark, False, dt, solver, rtol, atol)
            controls[seed, mark] = state, memory, residual
            when = mark
        for key, (start, end) in windows.items():
            state, memory, _ = controls[seed, start]
            treated, _, residual = integrate(seed, state, memory, start, end, True, dt, solver, rtol, atol)
            control, _, control_residual = controls[seed, end]
            results[key][seed] = {"initial": score_state(state), "Control": score_state(control),
                                  "PD03_1": score_state(treated),
                                  "starting_FGF4": float(state[2*ICM_CELLS]),
                                  "endpoint_FGF4": {"Control": float(control[2*ICM_CELLS]),
                                                    "PD03_1": float(treated[2*ICM_CELLS])},
                                  "end_amount_residual": max(residual, control_residual)}
    return results


def generate(out):
    config = benchmark.read(benchmark.PROTOCOL)
    prepared = Path(config["root"]) / "prepared"
    preparation = benchmark.read(prepared / "preparation.json")
    if (preparation["protocol_sha256"] != benchmark.digest(benchmark.PROTOCOL)
            or preparation["source_sha256"] != config["source_sha256"]):
        raise ValueError("Prepared metadata protocol or provenance changed")
    filenames = ("split.json", "calibration_embryos.json")
    hashes = {name: benchmark.digest(prepared / name) for name in filenames}
    if any(hashes[name] != preparation["artifacts"][name] for name in filenames):
        raise ValueError("Prepared metadata or earlier calibration file changed")
    records = benchmark.read(prepared / "split.json")["records"]
    training = benchmark.read(prepared / "calibration_embryos.json")
    if any(row["Embryo_ID"] in training for row in records if row["split"] == "evaluation"):
        raise ValueError("Evaluation outcomes leaked into the early calibration file")
    windows = {}
    for row in records:
        if row["split"] == "calibration":
            start = lead.LITTERS[row["Experiment"]]
        else:
            start = LATE_START[row["Regime"]]
            if row["exposure_hours"] != LATE_HOURS[row["Regime"]]:
                raise ValueError("Evaluation metadata exposure disagrees with the locked schedule")
        window = (start, start + row["exposure_hours"] / HOURS_PER_UNIT)
        if windows.setdefault(row["Experiment"], window) != window:
            raise ValueError("This comparison requires one exposure duration per litter")

    production = run_windows(windows, .0625, "BDF", 1e-9, 1e-11)
    audit = run_windows(windows, .03125, "Radau", 1e-10, 1e-12)

    def arm_mean(result, litter, arm):
        counts = [row[arm]["EPI"] for row in result[litter].values()]
        return float(np.mean(counts) / ICM_CELLS)

    def prediction(row):
        return arm_mean(production, row["Experiment"], row["Treatment"])

    numerical_fraction_difference = max(abs(prediction(row) - arm_mean(audit, row["Experiment"], row["Treatment"]))
                                        for row in records)
    calibration = [r for r in records if r["split"] == "calibration"]
    observed = benchmark.effects(calibration, {k: v["p_epi"] for k, v in training.items()}, "Control", "PD03_1")
    predicted = benchmark.effects(calibration, {r["Embryo_ID"]: prediction(r) for r in calibration}, "Control", "PD03_1")
    calibration_checks = [dict(experiment=o["experiment"], observed=o, predicted=p,
                               errors={k: p[k] - o[k] for k in ("control", "treated", "effect")})
                          for o, p in zip(observed, predicted, strict=True)]
    max_error = max(abs(v) for row in calibration_checks for v in row["errors"].values())
    dependencies = (lead.__file__, reference.__file__, reference_model.__file__, lens_hydraulics.__file__,
                    live_cavity.__file__, benchmark.__file__, Path(__file__))
    result = dict(
        model="core_circuit", protocol_sha256=preparation["protocol_sha256"], source_sha256=preparation["source_sha256"],
        code_sha256=benchmark.digest(Path(__file__)), input_hashes=hashes,
        implementation_hashes={str(Path(p).relative_to(benchmark.REPO)): benchmark.digest(p) for p in dependencies},
        hours_per_unit=HOURS_PER_UNIT, stage_starts=LATE_START, windows=windows, histories=lead.SEEDS,
        formulation="Fixed equal-volume ICM, dynamic common FGF4 stock with secretion, decay and uptake. "
        "Lead NANOG/GATA6 kinetics and graded GATA6 memory, without division, geometry or a lumen compartment.",
        initialization="22 unlabeled ICM sites at the first 32-cell event, initialized at the reference uniform marker "
        "levels with a centered 3% RMS seed-specific NANOG perturbation. FGF4 stock balances initial secretion and loss. "
        "No fitted or stage-specific cell states.",
        pharmacology="The PD03_1 arm blocks extracellular ligand sensing only. Production, uptake, bulk loss and "
        "the intracellular GATA6 commitment term continue.",
        observation="EPI-like count divided by all model ICM sites, including unresolved, via RegulatoryNetwork.classify.",
        configuration=dict(kinetics=PARAMETERS, commitment={k: COMMIT[k] for k in
                           ("commit_time", "commit_strength", "commit_threshold", "commit_spread", "seed_spread")},
                           clock=lead.CONFIG["clock"], clock_width=lead.CONFIG["clock_z"],
                           ligand_gain_transition=(lead.T_GAIN, lead.GAIN), icm_cells=ICM_CELLS),
        numerics=dict(primary=("BDF", .0625, 1e-9, 1e-11), audit=("Radau", .03125, 1e-10, 1e-12),
                      maximum_endpoint_epi_fraction_difference=numerical_fraction_difference,
                      endpoint_scores_agree=numerical_fraction_difference == 0., audit_histories=audit),
        calibration=dict(details=calibration_checks, maximum_absolute_error=max_error,
                         all_arm_and_effect_errors_within_0p10=max_error <= .1, fitted_parameters=0),
        simulated_histories=production,
        predictions=[{"Embryo_ID": row["Embryo_ID"], "p_epi": prediction(row)}
                     for row in records if row["split"] == "evaluation"],
    )
    if len({row["Embryo_ID"] for row in result["predictions"]}) != 21:
        raise ValueError("Expected 21 unique evaluation predictions")
    benchmark.write_new(out, result)
    print(f"Core SHA256 {benchmark.digest(out)}. Numeric EPI-fraction discrepancy {numerical_fraction_difference:g}. "
          f"Maximum early-litter arm/effect error {max_error:g}.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=OUT)
    generate(parser.parse_args().out)
