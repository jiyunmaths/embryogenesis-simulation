"""Matched water withdrawal with and without lumen ligand loss."""

import argparse
from pathlib import Path
import traceback

from benchmarks import coupled_lead_cavity_icm as pilot
from benchmarks import score_coupled_lead_cavity_icm as original_score
from benchmarks.coupled_lead_cavity_icm_retained import RetainedLigandCavityRestriction
from benchmarks.stage_response.late_meki_contest import json_bytes, save_once


OUT = pilot.ROOT / "output/coupled-lead-cavity-withdrawal-v1"
PROTOCOL = pilot.ROOT / "docs/coupled_lead_cavity_withdrawal_protocol.md"
SHAMS = ("control", "sham", "sham-repeat")
PERTURBATIONS = ("deflation", "retained")
PANELS = tuple((seed, step) for seed in pilot.SEEDS for step in pilot.STEPS)


class WithdrawalPilot(RetainedLigandCavityRestriction, pilot.explore.ExploreCavity):
    pass


def build(seed, step, stop, device, progress):
    opt = pilot.lead.options("control")
    settings = dict(pilot.explore.et.SETTINGS, extra_division_rounds=1, body_enclosed=opt["enclosed"])
    settings.update(opt["settings"])
    params = pilot.rm.params(seed, dt=step, end=stop, gradient_device=device, **settings)
    model = WithdrawalPilot(params, beta=opt["beta"], inherit=pilot.explore.et.CH["inherit"],
                            **{name: value for name, value in opt.items() if name != "beta"})
    model.fgf = bool(opt.get("fgf", False))
    model.progress = progress
    return model


def folder_for(root, seed, step):
    return root / f"{seed}-{step:g}"


def sources():
    here = Path(__file__).resolve()
    files = (here, here.with_name("coupled_lead_cavity_icm_retained.py"),
             here.with_name("score_coupled_lead_cavity_withdrawal.py"), PROTOCOL)
    return {**pilot.refinement.pins(), **pilot.registered_sources(),
            **{str(f): pilot.digest(f) for f in files}}


def native_control():
    """Pin the exactly matched untreated trajectory produced for the parent panel."""
    prior = folder_for(pilot.OUT, 1501, .0625)
    parent = pilot.OUT / "registration.json"
    control_path = prior / "control.json"
    if not control_path.is_file():
        return None
    control = pilot.read(control_path)
    checks = original_score._audit(control, pilot.STOP)
    files = (control_path, prior / "checkpoint.pkl.gz", prior / "control-ligand.json.gz", parent)
    pins = {str(path): pilot.digest(path) for path in files}
    if (pilot.read(parent)["sources"] != pilot.registered_sources()
            or control["registration_sha256"] != pins[str(parent)]
            or control["checkpoint_sha256"] != pins[str(files[1])]
            or control["tape_sha256"] != pins[str(files[2])]
            or (control["seed"], control["dt"], control["rows"][0]["t"], control["reached"])
            != (1501, .0625, pilot.START, pilot.STOP) or checks["failures"]):
        raise ValueError("Parent control does not match the new panel")
    return dict(folder=str(prior), backend=control["backend"], device=control["device"], files=pins)


def register(out):
    parent = pilot.gate()
    if not parent["ready"]:
        raise ValueError(f"Parent step qualification failed: {parent}")
    plan = dict(panels=PANELS, start=pilot.START, stop=pilot.STOP, cap=pilot.CAP,
                face_cutoff_um2=pilot.FACE, arms=SHAMS + PERTURBATIONS, pins=sources(),
                refinement=parent, imported_control=native_control())
    save_once(out / "registration.json", json_bytes(plan))


def verify(out):
    path = out / "registration.json"
    plan = pilot.read(path)
    if plan["pins"] != sources() or not plan["refinement"]["ready"]:
        raise ValueError("Pinned cavity panel sources changed")
    return plan, pilot.digest(path)


def import_control(folder, prepared, backend, device, registration_sha):
    if (backend, device) != (prepared["backend"], prepared["device"]):
        raise ValueError("Use the original GPU and device index for the prepared control")
    if any(pilot.digest(path) != expected for path, expected in prepared["files"].items()):
        raise ValueError("Prepared control or checkpoint changed after registration")
    source = Path(prepared["folder"])
    for name in ("checkpoint.pkl.gz", "control-ligand.json.gz"):
        save_once(folder / name, (source / name).read_bytes())
    control = pilot.read(source / "control.json")
    save_once(folder / "control.json", json_bytes(dict(control, registration_sha256=registration_sha,
                                                       imported_control=prepared)))


def saved_run(folder, arm, seed, step, stop, backend, registration_sha):
    path = folder / f"{arm}.json"
    if not path.is_file():
        return None
    record = pilot.read(path)
    expected = (arm, seed, step, stop, backend, registration_sha)
    if tuple(record[k] for k in ("arm", "seed", "dt", "reached", "backend", "registration_sha256")) != expected:
        raise ValueError(f"Existing run has another design or backend: {path}")
    if (pilot.digest(folder / "checkpoint.pkl.gz") != record["checkpoint_sha256"]
            or pilot.digest(folder / f"{arm}-ligand.json.gz") != record["tape_sha256"]):
        raise ValueError(f"Existing run input or ligand tape changed: {path}")
    return record


def run_arm(folder, arm, seed, step, device, backend, registration_sha, control=None, *,
            start=pilot.START, stop=pilot.STOP, cap=pilot.CAP):
    checkpoint = folder / "checkpoint.pkl.gz"
    model = build(seed, step, stop, device, folder / f"{arm}.progress")
    tape = pilot.LigandTape(model, start, stop)
    if control is None:
        initial = {}
        if checkpoint.exists():
            raise ValueError("Preserve the orphan checkpoint from the interrupted native control")

        def capture(loop):
            initial.update(pilot.record_row(model, -1, float(model.body_water.max() * model.water_pl)))
            pilot.checkpoint(model, loop, checkpoint)

        with tape.installed():
            result = model.run(capture=(start, capture))
        roots = pilot.cohort(initial)
    else:
        initial, roots = control["rows"][0], control["cohort"]
        loop = pilot.restore(model, checkpoint, start, control["checkpoint_sha256"])
        restored = pilot.record_row(model, -1, float(model.body_water.max() * model.water_pl))
        if restored != initial:
            raise ValueError("Restart observations differ from the common t=17 state")
        if arm in PERTURBATIONS:
            model.set_cavity_restriction(cap, start, stop, retain_ligand=arm == "retained")
        with tape.installed():
            result = model.run(restart=loop)
    body_volumes = {sample["end"]: sample["body_volume_pl"] for sample in tape.samples.values()}
    rows = [initial] + [pilot.record_row(model, i, body_volumes[row["t"]])
                       for i, row in enumerate(model.snapshots) if start < row["t"] <= stop]
    transport = tape.summary()
    tape_path = folder / f"{arm}-ligand.json.gz"
    pilot.write_tape(tape_path, tape.samples)
    record = dict(arm=arm, seed=seed, dt=step, device=device, backend=backend,
                  reached=rows[-1]["t"], error=None, rows=rows, cohort=roots,
                  registration_sha256=registration_sha, checkpoint_sha256=pilot.digest(checkpoint),
                  status=result["lens_status"], convention="normalized_NG",
                  checks={name: result[name] for name in ("lens_ledger_pl", "envelope_vol_error",
                                                         "max_ligand_error", "body_surface_area_max")},
                  intervention=result["cavity_restriction"], transport=transport,
                  tape_sha256=pilot.digest(tape_path))
    save_once(folder / f"{arm}.json", json_bytes(record))
    print(f"{seed} dt={step:g} {arm} reached {record['reached']:g}", flush=True)
    return record


def run_phase(root, seed, step, device, phase):
    import torch

    plan, registration_sha = verify(root)
    torch.set_num_threads(1)
    gpu = torch.cuda.get_device_properties(device) if torch.device(device).type == "cuda" else None
    backend = str(getattr(gpu, "uuid", gpu.name)) if gpu is not None else "cpu"
    folder = folder_for(root, seed, step)
    folder.mkdir(exist_ok=True)
    if (seed, step) == (1501, .0625) and plan["imported_control"] and not (folder / "control.json").exists():
        import_control(folder, plan["imported_control"], backend, device, registration_sha)

    def read_arm(arm):
        return saved_run(folder, arm, seed, step, plan["stop"], backend, registration_sha)

    control = read_arm("control")
    arms = SHAMS if phase == "shams" else PERTURBATIONS
    if phase == "deflate":
        missing = [(s, d) for s, d in PANELS if not (folder_for(root, s, d) / "sham-audit.json").is_file()]
        if missing:
            raise ValueError(f"Complete the untreated phase before deflation: {missing}")
        if not pilot.read(folder / "sham-audit.json")["numerical_ready"]:
            raise ValueError("Untreated controls failed numerical qualification for this panel")
    for arm in arms:
        if read_arm(arm) is not None:
            continue
        pilot.save(folder / "status.json", dict(state="running", phase=phase, arm=arm, backend=backend))
        record = run_arm(folder, arm, seed, step, device, backend, registration_sha, control)
        if arm == "control":
            control = record
    if phase == "shams":
        controls = {arm: read_arm(arm) for arm in SHAMS}
        audits = {arm: original_score._audit(run, plan["stop"]) for arm, run in controls.items()}
        windows = {arm: original_score._window(run, plan["start"], plan["stop"], step)
                   for arm, run in controls.items()}
        matches = {arm: original_score._audit_sham(windows["control"], windows[arm]) for arm in SHAMS[1:]}
        ready = not any(audit["failures"] for audit in audits.values()) and bool(control["cohort"])
        save_once(folder / "sham-audit.json", json_bytes(dict(numerical_ready=ready, strict_sham_passed=
                  all(match["passed"] for match in matches.values()), audits=audits, matches=matches)))
    pilot.save(folder / "status.json", dict(state="shams_complete" if phase == "shams" else "complete",
                                            phase=phase, backend=backend))


def score(root):
    from benchmarks.score_coupled_lead_cavity_withdrawal import compare_step_panels, score_panel

    plan, registration_sha = verify(root)
    results = {}
    for seed, step in PANELS:
        folder = folder_for(root, seed, step)
        backend = pilot.read(folder / "control.json")["backend"]
        records = [saved_run(folder, arm, seed, step, plan["stop"], backend, registration_sha)
                   for arm in SHAMS + PERTURBATIONS]
        result = score_panel(*records, step=step)
        save_once(folder / "score.json", json_bytes(result))
        results[seed, step] = result
    comparison = {str(seed): compare_step_panels(*(results[seed, step] for step in pilot.STEPS))
                  for seed in pilot.SEEDS}
    save_once(root / "step_comparison.json", json_bytes(comparison))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=("register", "shams", "deflate", "score"))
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
            parser.error("Panel phases require --seed and --dt")
        try:
            run_phase(args.out, args.seed, args.dt, args.device, args.phase)
        except Exception:
            folder = folder_for(args.out, args.seed, args.dt)
            folder.mkdir(parents=True, exist_ok=True)
            pilot.save(folder / f"failure-{args.phase}.json", dict(traceback=traceback.format_exc()))
            raise


if __name__ == "__main__":
    main()
