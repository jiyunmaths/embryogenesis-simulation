"""Matched cavity deflation and extracellular ligand replay in the frozen coupled lead."""

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from contextlib import contextmanager
from copy import copy
import gzip
from hashlib import sha256
import json
from pathlib import Path
import pickle
import time
import traceback
from unittest.mock import patch

import numpy as np
from scipy.interpolate import PchipInterpolator

from benchmarks import coupled_lead_confirmation as lead, coupled_lead_step_convergence as refinement
from benchmarks import explore_retention as explore, mouse_blastocyst_mechanics as mechanics
from benchmarks import trophectoderm_layer as layer
from benchmarks.cavity_growth_rescue import save
from benchmarks.coupled_lead_cavity_icm_hydraulics import CavityVolumeRestriction
from embryo import pocket_body as pb, reference_model as rm


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "output/coupled-lead-cavity-icm-v1"
PROTOCOL = ROOT / "docs/coupled_lead_cavity_icm_protocol.md"
SEEDS, STEPS = (1501, 1502), (.0625, .03125)
START, STOP, CAP, FACE = 17., 20., 150., 10.
ARMS = ("control", "sham", "deflation", "rescue")


class CavityPilot(CavityVolumeRestriction, explore.ExploreCavity):
    pass


def read(path):
    return json.loads(path.read_text())


def digest(path):
    return sha256(Path(path).read_bytes()).hexdigest()


def gate():
    folder = refinement.OUT
    files = sorted(p.name for p in (folder / "runs").glob("*.json"))
    results = folder / "summary.json"
    if not results.is_file():
        return dict(ready=False, finished=len(files), total=5, reason="Registered control refinement is incomplete")
    if not refinement.confirmation_code_unchanged():
        return dict(ready=False, finished=len(files), total=5, reason="Frozen confirmation sources differ")
    registration = read(folder / "registration.json")
    if registration["pins"] != refinement.pins() or registration["reference_runs"] != refinement.reference_hashes():
        return dict(ready=False, finished=len(files), total=5, reason="Registered refinement inputs changed")
    table, ref = refinement.load_table(), refinement.load_reference()
    recomputed = refinement.score(table, ref)
    outcomes = read(results)["outcomes"]
    if recomputed["outcomes"] != outcomes:
        return dict(ready=False, finished=len(files), total=5, reason="Refinement result does not match its saved runs")
    pending = [key for key in ("S1", "S2", "S4", "S17") if outcomes.get(key) is not True]
    return dict(ready=not pending, finished=len(files), total=5, missing_gates=pending,
                refinement_sha256=digest(results))


def build(seed, dt, end, device, progress):
    opt = lead.options("control")
    settings = dict(explore.et.SETTINGS, extra_division_rounds=1, body_enclosed=opt["enclosed"])
    settings.update(opt["settings"])
    params = rm.params(seed, dt=dt, end=end, gradient_device=device, **settings)
    model = CavityPilot(params, beta=opt["beta"], inherit=explore.et.CH["inherit"],
                       **{key: value for key, value in opt.items() if key != "beta"})
    model.fgf = bool(opt.get("fgf", False))
    model.progress = progress
    return model


def record_row(model, index, body_volume):
    snapshot = model.snapshots[index]
    state = model.layer_trace[index]
    classes = layer.classes(state["u"], state["v"])
    if snapshot["t"] != state["t"] or len(classes) != snapshot["n"]:
        raise ValueError("Polarity and chemistry readouts lost alignment")
    geometric = model.x_geo[index]
    if geometric["ctr"] is None or len(geometric["ctr"]) != snapshot["n"]:
        raise ValueError("Cavity geometry is unavailable at a scored frame")
    return dict(t=snapshot["t"], n=snapshot["n"], addresses=snapshot["addresses"],
                labels=snapshot["labels"], cls="".join("TUI"[1-int(c)] for c in classes),
                inner="".join("1" if x else "0" for x in snapshot["inner"]),
                ng=(np.asarray(snapshot["state"])[:, :2] / mechanics.UNIFORM_MARKERS).tolist(),
                water_pl=float(snapshot["water"] * model.water_pl), body_volume_pl=body_volume,
                crossing=int(snapshot["crossing"]), out_um2=model.x_out[index],
                cavity_open=model.x_open[index], cavity_depth=model.x_depth[index], **geometric)


def cohort(row):
    return sorted(address for address, cls, inside, label, area in zip(
        row["addresses"], row["cls"], row["inner"], row["labels"], row["cav_face"], strict=True,
    ) if cls == "I" and inside == "1" and label == 0 and area > FACE)


class LigandTape:
    """Sample the delivered signal within each interval, separately from memory."""

    def __init__(self, model, start, end, source=None, roots=()):
        self.model, self.start, self.end, self.source, self.roots = model, start, end, source, tuple(roots)
        self.samples = {}
        self.max_replay_error = 0.

    @contextmanager
    def installed(self):
        native = pb.ref.integrate_grn_interval

        def integrate(net, y0, t, dt, sample_step, clock):
            if self.start <= t < self.end:
                return self.integrate(net, y0, float(t), dt, clock)
            return native(net, y0, t, dt, sample_step, clock)

        with patch.object(pb.ref, "integrate_grn_interval", integrate):
            yield

    def integrate(self, net, y0, start, dt, clock):
        if not isinstance(net, pb.RoutedNetwork):
            raise ValueError("A routed ligand compartment is required")
        end, key = start + dt, f"{start:.9f}"
        addresses = list(self.model.grn_addresses)
        gain = np.broadcast_to(net.gain, (net.n,)).copy()
        offset = np.broadcast_to(net.offset, (net.n,)).copy()
        mask = np.array([a.startswith(self.roots) for a in addresses])
        interpolate = None
        if self.source is not None:
            source = self.source[key]
            if source["end"] != end or source["addresses"] != addresses or not np.array_equal(source["gain"], gain):
                raise ValueError(f"Control input differs in clock, lineage or native gain at {start}")
            interpolate = PchipInterpolator(source["time"], source["raw"], axis=0, extrapolate=False)
            net.gain = np.where(mask, 0., gain)

        def apply_signal(t):
            if interpolate is not None:
                net.offset = offset + np.where(mask, gain * interpolate(t), 0.)

        def rhs(t, y):
            apply_signal(t)
            return pb.ref.augmented_rhs(net, y)

        def jacobian(t, y):
            apply_signal(t)
            return pb.ref.augmented_jacobian(net, y)

        method, rtol, atol = clock
        solution = pb.ref.solve_ivp(rhs, (start, end), y0, t_eval=[start, end],
                                    method=method, jac=jacobian, rtol=rtol, atol=atol, dense_output=True)
        dim = 2 * net.n + net.m
        if not solution.success or not np.isfinite(solution.y).all() or np.min(solution.y[:dim]) < -1e-12:
            raise RuntimeError(f"Invalid chemistry integration at {start}: {solution.message}")
        timepoints = np.linspace(start, end, 65)
        amounts = solution.sol(timepoints)[2 * net.n:dim]
        raw = (net.sense @ (amounts / net.capacities[:, None])).T
        delivered = []
        for i, t in enumerate(timepoints):
            apply_signal(t)
            delivered.append(net.reading(amounts[:, i] / net.capacities) - offset)
        delivered = np.stack(delivered)
        if interpolate is not None:
            expected = np.where(mask, interpolate(timepoints), raw) * gain
            self.max_replay_error = max(self.max_replay_error, float(np.max(np.abs(delivered - expected))))
        self.samples[key] = dict(
            end=end, addresses=addresses, time=timepoints.tolist(), raw=raw.tolist(), gain=gain.tolist(),
            offset=offset.tolist(), delivered=delivered.tolist(), replaced=[a for a, hit in zip(addresses, mask) if hit]
            if interpolate is not None else [], body_volume_pl=float(self.model.body_water.max() * self.model.water_pl),
            identity_state_start=y0[:2*net.n].tolist(), volumes=net.volumes.tolist(), capacities=net.capacities.tolist(),
            ligand_start=amounts[:, 0].tolist(), ligand_end=amounts[:, -1].tolist(),
            transport=net.laplacian.tolist(), source=net.secretion.tolist(), route=net.route.tolist(),
            sense=net.sense.tolist(), uptake=net.uptake.tolist(), receptor=net.receptor.tolist(),
            bulk_decay=net.bulk_decay.tolist(),
        )
        return solution.t, solution.y

    def summary(self):
        expected = int(round((self.end - self.start) / self.model.p.dt))
        if len(self.samples) != expected or min(map(float, self.samples)) != self.start:
            raise ValueError("The recorded ligand window is incomplete")
        if self.source is not None and self.samples.keys() != self.source.keys():
            raise ValueError("Replay did not consume the full control ligand tape")
        return dict(first=self.start, last=self.end, interval_count=len(self.samples), cells=list(self.roots),
                    target_only=self.source is not None, max_replay_error=self.max_replay_error)


def checkpoint(model, loop, path):
    allocator = copy(model.allocator)
    allocator.active = allocator.age = None
    fields = dict(vars(model), allocator=allocator, progress=None)
    tmp = path.with_suffix(".tmp")
    with gzip.open(tmp, "wb", compresslevel=1) as file:
        pickle.dump((fields, loop), file, protocol=5)
    tmp.replace(path)


def restore(model, path, start, expected_hash):
    if digest(path) != expected_hash:
        raise ValueError("Study checkpoint content changed")
    with gzip.open(path, "rb") as file:
        fields, loop = pickle.load(file)
    if model.p != fields["p"] or loop["t"] != start:
        raise ValueError("Matched restart requires identical model parameters and time")
    progress = model.progress
    vars(model).update(fields)
    model.progress, model.began, model.last_note = progress, time.monotonic(), 0.
    model.allocator.active = lambda: model.angle_switched
    model.allocator.age = lambda: model.net.age if model.net is not None else model.lens_age
    return loop


def write_tape(path, data):
    tmp = path.with_suffix(".tmp")
    with gzip.open(tmp, "wt", compresslevel=3) as file:
        json.dump(data, file, allow_nan=False)
    tmp.replace(path)


def run_panel(seed, dt, root, device, start, end, smoke=False, prepare_only=False):
    from benchmarks.score_coupled_lead_cavity_icm import score_panel
    import torch

    torch.set_num_threads(1)
    gpu = torch.cuda.get_device_properties(device) if torch.device(device).type == "cuda" else None
    backend = str(getattr(gpu, "uuid", gpu.name)) if gpu is not None else "cpu"
    folder = root / f"{seed}-{dt:g}"
    folder.mkdir(exist_ok=True)
    state = folder / "checkpoint.pkl.gz"
    initial, roots, records, tape_control = {}, (), {}, None
    status = folder / "status.json"
    if status.exists():
        previous = read(status)
        if previous["state"] != "prepared" or prepare_only:
            raise ValueError("Only a completed prepared control can be reused")
        control = read(folder / "control.json")
        source = folder / "control-ligand.json.gz"
        if ((seed, dt, device, end, backend) != (control["seed"], control["dt"], control["device"],
                                               control["reached"], control["backend"])
                or control["checkpoint_sha256"] != digest(state) or control["tape_sha256"] != digest(source)
                or control["rows"][0]["t"] != start
                or control["registration_sha256"] != digest(root / "registration.json")):
            raise ValueError("Prepared control does not match requested panel or no longer has its pinned contents")
        with gzip.open(source, "rt") as file:
            tape_control = json.load(file)
        initial, roots, records["control"] = control["rows"][0], tuple(control["cohort"]), control
    arms = ("control",) if prepare_only else [arm for arm in ARMS if arm not in records]
    for arm in arms:
        save(folder / "status.json", dict(state="running", arm=arm, finished=list(records),
                                           device=device, backend=backend, prepare_only=prepare_only))
        model = build(seed, dt, end, device, folder / f"{arm}.progress")
        tape = LigandTape(model, start, end, tape_control if arm == "rescue" else None, roots if arm == "rescue" else ())

        def capture(loop):
            initial.update(record_row(model, -1, float(model.body_water.max() * model.water_pl)))
            checkpoint(model, loop, state)

        loop = None if arm == "control" else restore(model, state, start, records["control"]["checkpoint_sha256"])
        if loop is not None:
            restored = record_row(model, -1, float(model.body_water.max() * model.water_pl))
            if restored != initial:
                raise ValueError("Restored checkpoint observations differ from the common branch state")
        cap = 0.8 * initial["body_volume_pl"] if smoke and arm in ("deflation", "rescue") else CAP
        if arm in ("deflation", "rescue"):
            model.set_cavity_restriction(target_pl=cap, start=start, stop=end)
        with tape.installed():
            result = model.run(restart=loop, capture=(start, capture) if arm == "control" else None)
        if arm == "control":
            roots = tuple(cohort(initial))
            if not roots:
                if not smoke:
                    raise ValueError("No unresolved cavity-facing ICM cells eligible at the checkpoint")
                roots = tuple(initial["addresses"][:1])
            tape_control = tape.samples
        body_volumes = {sample["end"]: sample["body_volume_pl"] for sample in tape.samples.values()}
        rows = [initial] + [record_row(model, i, body_volumes[s["t"]])
                            for i, s in enumerate(model.snapshots) if start < s["t"] <= end]
        tape_path = folder / f"{arm}-ligand.json.gz"
        write_tape(tape_path, tape.samples)
        records[arm] = dict(
            rows=rows, seed=seed, dt=dt, arm=arm, reached=rows[-1]["t"], device=device, error=None,
            backend=backend,
            checkpoint_sha256=digest(state), cohort=list(roots), status=result["lens_status"],
            registration_sha256=None if smoke else digest(root / "registration.json"),
            checks={key: result[key] for key in ("lens_ledger_pl", "envelope_vol_error", "max_ligand_error",
                                                 "body_surface_area_max")},
            intervention=model.cavity_restriction if arm in ("deflation", "rescue") else None,
            transport=tape.summary(), tape_sha256=digest(tape_path),
        )
        save(folder / f"{arm}.json", records[arm])
        if arm == "sham":
            first, second = records["control"]["rows"], rows
            if any(a["labels"] != b["labels"] or a["addresses"] != b["addresses"] or a["inner"] != b["inner"]
                   or a["cls"] != b["cls"] or abs(a["water_pl"] - b["water_pl"]) > 1e-6
                   or np.max(np.abs(np.asarray(a["ng"]) - b["ng"])) > 1e-6
                   for a, b in zip(first, second, strict=True)):
                raise ValueError("Restart sham did not reproduce the uninterrupted continuation")
        print(f"{seed} dt={dt:g} {arm} reached {end:g}", flush=True)
    if prepare_only:
        save(status, dict(state="prepared", finished=list(records), smoke=False))
        return
    if not smoke:
        save(folder / "score.json", score_panel(*(records[a] for a in ARMS), step=dt, start=start, stop=end, face_area=FACE))
    save(folder / "status.json", dict(state="complete", finished=list(records), smoke=smoke))


def audit_panel_run(seed, dt, root, device, start, end, smoke=False, prepare_only=False):
    folder = root / f"{seed}-{dt:g}"
    if folder.exists() and (prepare_only or not (folder / "status.json").is_file()
                            or read(folder / "status.json").get("state") != "prepared"):
        raise FileExistsError(folder)
    try:
        run_panel(seed, dt, root, device, start, end, smoke, prepare_only)
    except Exception:
        save(folder / "failure.json", dict(error=traceback.format_exc(), seed=seed, dt=dt, smoke=smoke))
        raise


def registered_sources():
    files = (Path(__file__), Path(explore.__file__), Path(pb.__file__), PROTOCOL,
             ROOT / "benchmarks/coupled_lead_cavity_icm_hydraulics.py", ROOT / "benchmarks/score_coupled_lead_cavity_icm.py",
             ROOT / "benchmarks/coupled_lead_cavity_pulse_screen.py")
    return {str(path): digest(path) for path in files}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("status", "register", "smoke", "prepare", "run"))
    parser.add_argument("--out", type=Path, default=OUT)
    parser.add_argument("--device", default=None)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--seed", type=int, choices=SEEDS, default=SEEDS[0])
    parser.add_argument("--dt", type=float, choices=STEPS, default=STEPS[0])
    args = parser.parse_args()
    if args.mode == "status":
        print(json.dumps(gate()))
        return
    args.out.mkdir(parents=True, exist_ok=True)
    registration = args.out / "registration.json"
    if args.mode == "register":
        if registration.exists():
            raise FileExistsError(registration)
        save(registration, dict(seeds=SEEDS, timesteps=STEPS, branch=START, endpoint=STOP, target_pl=CAP,
                                cohort_face_um2=FACE, arms=ARMS, sources=registered_sources(),
                                initial_parent_gate=gate(), registered_at=time.time()))
        return
    if args.mode == "smoke":
        audit_panel_run(args.seed, args.dt, args.out, args.device or "cpu", 9.5, 9.625, smoke=True)
        return
    if read(registration)["sources"] != registered_sources() or not refinement.confirmation_code_unchanged():
        raise ValueError("Study or frozen confirmation source hashes changed")
    if args.mode == "prepare":
        audit_panel_run(args.seed, args.dt, args.out, args.device or lead.cs.device(), START, STOP, prepare_only=True)
        return
    decision = gate()
    if not decision["ready"]:
        raise SystemExit(json.dumps(decision))
    device = args.device or lead.cs.device()
    save(args.out / "launch.json", dict(parent=decision, device=device, launched_at=time.time()))
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        jobs = [pool.submit(audit_panel_run, seed, dt, args.out, device, START, STOP) for seed in SEEDS for dt in STEPS]
        for job in as_completed(jobs):
            job.result()
    from benchmarks.score_coupled_lead_cavity_icm import compare_step_panels
    save(args.out / "step_comparison.json", {str(seed): compare_step_panels(*(
        read(args.out / f"{seed}-{dt:g}" / "score.json") for dt in STEPS)) for seed in SEEDS})


if __name__ == "__main__":
    main()
