"""Replay saved lumen ligand loss while leaving cavity water dynamics native."""

import argparse
from pathlib import Path
import traceback

from benchmarks import coupled_lead_cavity_icm as pilot
from benchmarks import coupled_lead_cavity_withdrawal as withdrawal
from benchmarks.coupled_lead_cavity_ligand_only import LigandOnlyCavityRestriction
from benchmarks.stage_response.late_meki_contest import json_bytes, save_once


OUT = pilot.ROOT / "output/coupled-lead-cavity-ligand-only-v1"
PROTOCOL = pilot.ROOT / "docs/coupled_lead_cavity_ligand_only_protocol.md"
BASE_ARMS = (*withdrawal.SHAMS, "deflation")
ARM = "ligand-only"


class LigandReplayPilot(LigandOnlyCavityRestriction, pilot.explore.ExploreCavity):
    pass


def build(seed, step, stop, device, progress):
    opt = pilot.lead.options("control")
    settings = dict(pilot.explore.et.SETTINGS, extra_division_rounds=1, body_enclosed=opt["enclosed"])
    settings.update(opt["settings"])
    params = pilot.rm.params(seed, dt=step, end=stop, gradient_device=device, **settings)
    model = LigandReplayPilot(params, beta=opt["beta"], inherit=pilot.explore.et.CH["inherit"],
                              **{name: value for name, value in opt.items() if name != "beta"})
    model.fgf = bool(opt.get("fgf", False))
    model.progress = progress
    return model


def phase_key(seed, step):
    return f"{seed}-{step:g}"


def sources():
    here = Path(__file__).resolve()
    extra = (here, here.with_name("coupled_lead_cavity_ligand_only.py"),
             here.with_name("score_coupled_lead_cavity_ligand_only.py"), PROTOCOL)
    return {**withdrawal.sources(), **{str(path): pilot.digest(path) for path in extra}}


def register(out):
    parent = withdrawal.OUT
    plan, parent_sha = withdrawal.verify(parent)
    panels = {}
    for seed, step in withdrawal.PANELS:
        folder = withdrawal.folder_for(parent, seed, step)
        parents = pilot.read(folder / "score.json")
        control = pilot.read(folder / "control.json")
        if not parents["qualified"] or not control["cohort"]:
            raise ValueError(f"Unqualified source panel: {folder}")
        for arm in BASE_ARMS:
            if withdrawal.saved_run(folder, arm, seed, step, plan["stop"], control["backend"], parent_sha) is None:
                raise ValueError(f"Missing matched parent {arm}: {folder}")
        files = [folder / name for name in ("checkpoint.pkl.gz", "score.json", *(f"{a}.json" for a in BASE_ARMS))]
        panels[phase_key(seed, step)] = dict(folder=str(folder), backend=control["backend"],
                                            device=control["device"], hashes={str(p): pilot.digest(p) for p in files})
    registration = dict(study="coupled-lead-cavity-ligand-only-v1", source_registration_sha256=parent_sha,
                        parent=str(parent), panels=panels, start=plan["start"], stop=plan["stop"],
                        face_cutoff_um2=plan["face_cutoff_um2"], pins=sources())
    save_once(out / "registration.json", json_bytes(registration))


def verify(out):
    path = out / "registration.json"
    plan = pilot.read(path)
    if plan["pins"] != sources():
        raise ValueError("Registered ligand replay code changed")
    if pilot.digest(Path(plan["parent"]) / "registration.json") != plan["source_registration_sha256"]:
        raise ValueError("Source registration changed")
    return plan, pilot.digest(path)


def parent_runs(panel):
    if any(pilot.digest(p) != sha for p, sha in panel["hashes"].items()):
        raise ValueError("A pinned source checkpoint or run changed")
    return {arm: pilot.read(Path(panel["folder"]) / f"{arm}.json") for arm in BASE_ARMS}


def run_arm(output, checkpoint, control, intervention, seed, step, device, backend, registration_sha,
            start=pilot.START, stop=pilot.STOP):
    initial = control["rows"][0]
    model = build(seed, step, stop, device, output / f"{ARM}.progress")
    loop = pilot.restore(model, checkpoint, start, control["checkpoint_sha256"])
    matched = pilot.record_row(model, -1, float(model.body_water.max() * model.water_pl))
    if matched != initial:
        raise ValueError("Ligand-only restart differs from the registered untreated state")
    model.set_ligand_only_restriction(intervention)
    tape = pilot.LigandTape(model, start, stop)
    with tape.installed():
        result = model.run(restart=loop)

    body_volumes = {sample["end"]: sample["body_volume_pl"] for sample in tape.samples.values()}
    rows = [initial] + [pilot.record_row(model, i, body_volumes[row["t"]])
                       for i, row in enumerate(model.snapshots) if start < row["t"] <= stop]
    tape_path = output / f"{ARM}-ligand.json.gz"
    pilot.write_tape(tape_path, tape.samples)
    record = dict(arm=ARM, seed=seed, dt=step, device=device, backend=backend, rows=rows,
                  reached=rows[-1]["t"], error=None, cohort=control["cohort"], registration_sha256=registration_sha,
                  checkpoint_sha256=pilot.digest(checkpoint), status=result["lens_status"],
                  checks={name: result[name] for name in ("lens_ledger_pl", "envelope_vol_error",
                                                         "max_ligand_error", "body_surface_area_max")},
                  intervention=result["cavity_restriction"], transport=tape.summary(),
                  tape_sha256=pilot.digest(tape_path))
    save_once(output / f"{ARM}.json", json_bytes(record))
    return record


def load_run(folder, plan_sha):
    record = pilot.read(folder / f"{ARM}.json")
    if (record["registration_sha256"] != plan_sha
            or pilot.digest(folder / f"{ARM}-ligand.json.gz") != record["tape_sha256"]):
        raise ValueError("The completed ligand-only record or tape does not match its registration")
    return record


def run_panel(out, seed, step, device):
    import torch

    plan, plan_sha = verify(out)
    panel = plan["panels"][phase_key(seed, step)]
    records = parent_runs(panel)
    torch.set_num_threads(1)
    gpu = torch.cuda.get_device_properties(device) if torch.device(device).type == "cuda" else None
    backend = str(getattr(gpu, "uuid", gpu.name)) if gpu is not None else "cpu"
    if (backend, device) != (panel["backend"], panel["device"]):
        raise ValueError("Use the original device for this matched checkpoint")
    folder = withdrawal.folder_for(out, seed, step)
    folder.mkdir(exist_ok=True)
    if (folder / f"{ARM}.json").is_file():
        load_run(folder, plan_sha)
        return
    pilot.save(folder / "status.json", dict(state="running", arm=ARM, backend=backend))
    record = run_arm(folder, Path(panel["folder"]) / "checkpoint.pkl.gz", records["control"],
                     records["deflation"]["intervention"], seed, step, device, backend, plan_sha,
                     start=plan["start"], stop=plan["stop"])
    pilot.save(folder / "status.json", dict(state="complete", arm=ARM, reached=record["reached"], backend=backend))
    print(f"{seed} dt={step:g} {ARM} reached {record['reached']:g}", flush=True)


def score(out):
    from benchmarks.score_coupled_lead_cavity_ligand_only import compare_step_panels, score_panel

    plan, plan_sha = verify(out)
    results = {}
    for seed, step in withdrawal.PANELS:
        folder = withdrawal.folder_for(out, seed, step)
        records = parent_runs(plan["panels"][phase_key(seed, step)])
        records[ARM] = load_run(folder, plan_sha) if (folder / f"{ARM}.json").is_file() else None
        result = score_panel(*(records[arm] for arm in (*BASE_ARMS, ARM)), step=step)
        save_once(folder / "score.json", json_bytes(result))
        results[seed, step] = result
    comparison = {str(seed): compare_step_panels(*(results[seed, step] for step in pilot.STEPS))
                  for seed in pilot.SEEDS}
    save_once(out / "step_comparison.json", json_bytes(comparison))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=("register", "run", "score"))
    parser.add_argument("--out", type=Path, default=OUT)
    parser.add_argument("--seed", type=int, choices=pilot.SEEDS)
    parser.add_argument("--dt", type=float, choices=pilot.STEPS)
    parser.add_argument("--device", default="cuda:0")
    args = parser.parse_args()
    if args.phase == "register":
        register(args.out)
    elif args.phase == "score":
        score(args.out)
    else:
        if args.seed is None or args.dt is None:
            parser.error("Run requires --seed and --dt")
        try:
            run_panel(args.out, args.seed, args.dt, args.device)
        except Exception:
            folder = withdrawal.folder_for(args.out, args.seed, args.dt)
            folder.mkdir(parents=True, exist_ok=True)
            pilot.save(folder / "failure.json", dict(traceback=traceback.format_exc()))
            raise


if __name__ == "__main__":
    main()
