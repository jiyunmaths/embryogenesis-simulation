"""Prospective late MEK-inhibition forecasts from the frozen live coupled lead.

This runner consumes only endpoint design metadata and simulated trajectories.
It has no accessors for Saiz marker outcomes or the external benchmark scorer.
"""

import argparse
from dataclasses import replace
import gzip
import json
from pathlib import Path
import pickle
import time

import numpy as np

from benchmarks import coupled_lead_cavity_icm as pilot
from benchmarks import coupled_lead_confirmation as lead
from benchmarks import explore_retention as explore
from benchmarks import trophectoderm_layer as layer
from benchmarks.stage_response.benchmark import PROTOCOL, digest, read, write_new
from embryo import live_cavity, reference_model


HOURS_PER_UNIT = 1.6
STAGES = {"R4": 104, "R6": 128}
ARMS = {"Control": "control", "PD03_1": "inhibited"}
MODEL = "coupled-lead-confirmation-v1 live ExploreCavity"


def make_plan(split_path, seeds, dt, checkpoint_path=None):
    """Freeze the stage and exposure map using only the prepared split metadata."""
    if dt not in (lead.DT, lead.FINE, lead.FINE / 2):
        raise ValueError("Use the registered lead timestep or an exact refinement")
    if not seeds or len(set(seeds)) != len(seeds) or set(seeds) - set(lead.SEEDS):
        raise ValueError("Choose distinct histories from the frozen confirmation cohort")
    if split_path.name != "split.json":
        raise ValueError("Only the prepared split metadata is accepted")
    preparation = read(split_path.with_name("preparation.json"))
    split_sha256, protocol_sha256 = digest(split_path), digest(PROTOCOL)
    source_sha256 = read(PROTOCOL)["source_sha256"]
    if (preparation["artifacts"][split_path.name] != split_sha256 or preparation["protocol_sha256"] != protocol_sha256
            or preparation["source_sha256"] != source_sha256 or preparation["evaluation_outcomes_opened"] is not False):
        raise ValueError("The endpoint metadata are unverified or the preparation had already opened outcomes")
    records = [record for record in read(split_path)["records"]
               if record["split"] == "evaluation" and record["Regime"] in STAGES]
    windows, design = {}, {}
    for regime, cells in STAGES.items():
        selected = [record for record in records if record["Regime"] == regime]
        hours = {float(record["exposure_hours"]) for record in selected}
        if set(ARMS) != {record["Treatment"] for record in selected} or len(hours) != 1:
            raise ValueError(f"Missing matched arms or unequal exposure hours in {regime}")
        hours = hours.pop()
        design[regime] = dict(cells=cells, hours=hours,
                              n={arm: sum(record["Treatment"] == arm for record in selected) for arm in ARMS})
        for seed in seeds:
            count = 1
            schedule = live_cavity.division_schedule(seed, extra_rounds=1)[1]
            for start, (_, batch) in sorted(schedule.items()):
                count += len(batch)
                if count >= cells:
                    break
            stop = start + hours / HOURS_PER_UNIT
            if count != cells or not all(np.isclose(t / dt, round(t / dt)) for t in (start, stop)):
                raise ValueError(f"Clock does not hit the nominated stage and endpoint in {seed}/{regime}")
            windows.setdefault(str(seed), {})[regime] = dict(start=start, stop=stop, cells=cells)
    pins = dict(lead.pins())
    pins.update({str(path): digest(path) for path in (Path(__file__).resolve(), Path(pilot.__file__))})
    plan = dict(model=MODEL, design=design, dt=dt, hours_per_unit=HOURS_PER_UNIT, seeds=list(seeds), windows=windows,
                split_sha256=split_sha256, protocol_sha256=protocol_sha256, source_sha256=source_sha256,
                preparation_sha256=digest(split_path.with_name("preparation.json")),
                control_signal_gain=lead.GAIN, inhibited_signal_gain=0.,
                max_cells=128, start_rule="stage reached at scheduled cleavage; treatment starts in the ensuing interval",
                r6_proxy="128 cells is a lower-bound representative for the open-ended late-stage bin",
                selection="geometric inner cells at endpoint, including unresolved labels in the denominator",
                aggregation="mean of per-history marker fractions",
                pins=pins)
    if checkpoint_path is not None:
        folder = checkpoint_path.parent
        control = read(folder / "control.json")
        status = read(folder / "status.json")
        if (checkpoint_path.name != "checkpoint.pkl.gz" or status["state"] != "prepared" or status["smoke"] is not False
                or control["error"] is not None or control["seed"] not in seeds or control["dt"] != dt
                or control["checkpoint_sha256"] != digest(checkpoint_path)
                or control["registration_sha256"] != digest(folder.parent / "registration.json")):
            raise ValueError("The supplied checkpoint does not match a completed native control prefix")
        plan["initial_checkpoint"] = dict(path=str(checkpoint_path.resolve()), sha256=control["checkpoint_sha256"],
                                          seed=control["seed"], time=control["rows"][0]["t"],
                                          backend=control["backend"])
    return plan


def build(seed, dt, stop, device, progress):
    options = lead.options("control")
    settings = dict(explore.et.SETTINGS, extra_division_rounds=1, body_enclosed=options["enclosed"])
    settings.update(options["settings"])
    params = reference_model.params(seed, dt=dt, end=stop, gradient_device=device, **settings)
    model = explore.ExploreCavity(params, beta=options["beta"], inherit=explore.et.CH["inherit"],
                                 **{name: value for name, value in options.items() if name != "beta"})
    model.fgf = bool(options.get("fgf", False))
    model.progress = progress
    return model


def restore(model, path, start, expected_hash):
    if digest(path) != expected_hash:
        raise ValueError(f"Checkpoint changed after registration: {path}")
    with gzip.open(path, "rb") as stream:
        fields, loop = pickle.load(stream)
    params = model.p
    archived = replace(fields["p"], end=params.end, gradient_device=params.gradient_device)
    if archived != params or fields["o"] != model.o or loop["t"] != start:
        raise ValueError("The restart does not match the native model, timestep, or stage clock")
    progress = model.progress
    vars(model).update(fields)
    model.p, model.progress, model.began, model.last_note = params, progress, time.monotonic(), 0.
    model.allocator.active = lambda: model.angle_switched
    model.allocator.age = lambda: model.net.age if model.net is not None else model.lens_age
    return loop


def reading(model, result, timepoint):
    index = next(index for index, snapshot in enumerate(result["snapshots"]) if snapshot["t"] == timepoint)
    snapshot, state = result["snapshots"][index], model.layer_trace[index]
    classes = layer.classes(state["u"], state["v"])
    labels = np.asarray(snapshot["labels"])
    if snapshot["n"] != 128 or snapshot["t"] != state["t"] or len(classes) != len(labels):
        raise ValueError("The endpoint lineage and marker arrays do not align")
    inner = np.asarray(snapshot["inner"], dtype=bool)
    selected = labels[inner]
    if not len(selected) or set(selected) - {-1, 0, 1}:
        raise ValueError("No interpretable inner-cell marker fractions at the requested endpoint")
    counts = dict(zip(("nanog_high", "gata6_high", "unresolved"),
                      (int(np.count_nonzero(selected == label)) for label in (1, -1, 0)), strict=True))
    return dict(time=timepoint, n_total=len(labels), n_inner=len(selected), n_icm_marker_class=int(np.sum(classes == -1)),
                n_inner_and_icm_marker_class=int(np.sum(inner & (classes == -1))), counts=counts,
                fractions={name: value / len(selected) for name, value in counts.items()},
                water_pl=float(snapshot["water"] * model.water_pl))


def validate_run(model, result, stop, windows):
    if result["snapshots"][-1]["t"] != stop or model.x_part != 96:
        raise ValueError("The model did not complete the stated clock and all planned divisions")
    if (result["max_ligand_error"] > lead.T["ligand"]
            or abs(result["lens_ledger_pl"]["residual"]) > lead.T["ledger"]):
        raise ValueError("A conservation residual exceeded the frozen confirmation tolerance")
    for window in windows:
        row = next(snapshot for snapshot in result["snapshots"] if snapshot["t"] > window["start"])
        if row["n"] != window["cells"]:
            raise ValueError("Treatment start was misaligned with the staged cleavage")
    return dict(ligand_residual=result["max_ligand_error"], water_residual_pl=result["lens_ledger_pl"]["residual"],
                cavity_flags=result["lens_status"], crossings=result["max_crossing"], rejected_steps=model.rejected_steps)


class ReachedPrefix(Exception):
    """A pre-step checkpoint is complete and the native trajectory can pause."""


def run_seed(plan_path, folder, seed, device):
    import torch

    torch.set_num_threads(1)
    plan = read(plan_path)
    if plan["model"] != MODEL or plan["pins"] != {name: digest(name) for name in plan["pins"]}:
        raise ValueError("Frozen model source changed after registration")
    windows, dt = plan["windows"][str(seed)], plan["dt"]
    stop = max(window["stop"] for window in windows.values())
    backend = device
    if torch.device(device).type == "cuda":
        properties = torch.cuda.get_device_properties(device)
        backend = str(getattr(properties, "uuid", properties.name))
    folder = folder / str(seed)
    folder.mkdir(parents=True, exist_ok=True)
    registration_sha256 = digest(plan_path)

    def new_model(arm, end=stop):
        return build(seed, dt, end, device, folder / f"{arm}.progress")

    def journal(arm):
        path = folder / f"{arm}.json"
        if not path.exists():
            return None
        data = read(path)
        if data["plan_sha256"] != registration_sha256 or data["backend"] != backend:
            raise ValueError(f"Existing record has different input or backend: {path}")
        return data

    def finish(arm, model, result, regimes, end):
        evidence = dict(seed=seed, arm=arm, backend=backend, plan_sha256=registration_sha256,
                        endpoint={regime: reading(model, result, windows[regime]["stop"]) for regime in regimes},
                        checks=validate_run(model, result, end, (windows[regime] for regime in regimes)),
                        wall_seconds=time.monotonic() - model.began)
        write_new(folder / f"{arm}.json", evidence)

    def snapshot(model, loop, regime):
        path = folder / f"{regime}.pkl.gz"
        if path.exists():
            raise FileExistsError(path)
        pilot.checkpoint(model, loop, path)
        write_new(folder / f"{regime}-checkpoint.json", dict(sha256=digest(path), time=loop["t"],
                  plan_sha256=registration_sha256, backend=backend))

    def restart(model, regime):
        record = journal(f"{regime}-checkpoint")
        return restore(model, folder / f"{regime}.pkl.gz", windows[regime]["start"], record["sha256"])

    if journal("R4-checkpoint") is None:
        model = new_model("prefix")
        prefix, initial = None, plan.get("initial_checkpoint")
        if initial and initial["seed"] == seed:
            if backend != initial["backend"] or initial["time"] >= windows["R4"]["start"]:
                raise ValueError("Native archived prefix requires the same backend and an earlier clock")
            prefix = restore(model, Path(initial["path"]), initial["time"], initial["sha256"])

        def save_prefix(loop):
            snapshot(model, loop, "R4")
            raise ReachedPrefix

        try:
            model.run(restart=prefix, capture=(windows["R4"]["start"], save_prefix))
        except ReachedPrefix:
            pass

    if journal("control") is None:
        model = new_model("control")
        capture = None
        if journal("R6-checkpoint") is None:
            capture = windows["R6"]["start"], lambda loop: snapshot(model, loop, "R6")
        result = model.run(restart=restart(model, "R4" if capture else "R6"), capture=capture)
        finish("control", model, result, STAGES, stop)

    for regime in STAGES:
        arm = f"inhibited-{regime}"
        if journal(arm) is not None:
            continue
        window = windows[regime]
        model = new_model(arm, window["stop"])
        prefix = restart(model, regime)
        model.p = replace(model.p, signal_treatment=lead.windows(window["start"]))
        result = model.run(restart=prefix)
        finish(arm, model, result, (regime,), window["stop"])


def assemble(plan_path, folder, split_path):
    plan = read(plan_path)
    plan_sha256 = digest(plan_path)
    if (split_path.name != "split.json" or digest(split_path) != plan["split_sha256"]
            or digest(PROTOCOL) != plan["protocol_sha256"]
            or digest(split_path.with_name("preparation.json")) != plan["preparation_sha256"]):
        raise ValueError("The prepared split metadata differ from the frozen run design")
    forecasts = {}
    for regime in STAGES:
        forecasts[regime] = {}
        for treatment, arm in ARMS.items():
            name = arm if arm == "control" else f"{arm}-{regime}"
            files = [folder / str(seed) / f"{name}.json" for seed in plan["seeds"]]
            records = [read(path) for path in files]
            if any(record["plan_sha256"] != plan_sha256 or record["seed"] != seed or record["arm"] != name
                   for seed, record in zip(plan["seeds"], records, strict=True)):
                raise ValueError("All forecasts must follow the same frozen run plan")
            endpoint = [item["endpoint"][regime] for item in records]
            fields = endpoint[0]["fractions"]
            forecasts[regime][treatment] = dict(
                fractions={field: float(np.mean([row["fractions"][field] for row in endpoint])) for field in fields},
                by_history=dict(zip(map(str, plan["seeds"]), endpoint, strict=True)),
                run_sha256={str(path): digest(path) for path in files},
            )
    predictions = []
    for record in read(split_path)["records"]:
        regime = record["Regime"]
        if record["split"] == "evaluation" and regime in STAGES:
            p_epi = forecasts[regime][record["Treatment"]]["fractions"]["nanog_high"]
            predictions.append(dict(Embryo_ID=record["Embryo_ID"], p_epi=p_epi))
    return dict(model="full_model", model_description=MODEL, code_sha256=plan["pins"][str(Path(__file__).resolve())],
                protocol_sha256=plan["protocol_sha256"], source_sha256=plan["source_sha256"],
                plan_sha256=plan_sha256, forecasts=forecasts, predictions=predictions)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    freeze = commands.add_parser("plan")
    freeze.add_argument("--split", type=Path, required=True)
    freeze.add_argument("--plan", type=Path, required=True)
    freeze.add_argument("--seed", type=int, nargs="+", default=[1501])
    freeze.add_argument("--dt", type=float, default=lead.FINE)
    freeze.add_argument("--checkpoint", type=Path)
    run = commands.add_parser("run")
    run.add_argument("--plan", type=Path, required=True)
    run.add_argument("--output", type=Path, required=True)
    run.add_argument("--seed", type=int, required=True)
    run.add_argument("--device", required=True)
    collect = commands.add_parser("assemble")
    collect.add_argument("--plan", type=Path, required=True)
    collect.add_argument("--output", type=Path, required=True)
    collect.add_argument("--split", type=Path, required=True)
    collect.add_argument("--forecasts", type=Path, required=True)
    args = parser.parse_args()
    if args.command == "plan":
        write_new(args.plan, make_plan(args.split, args.seed, args.dt, args.checkpoint))
    elif args.command == "run":
        run_seed(args.plan, args.output, args.seed, args.device)
    else:
        write_new(args.forecasts, assemble(args.plan, args.output, args.split))


if __name__ == "__main__":
    main()
