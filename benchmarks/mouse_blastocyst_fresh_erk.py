"""Freeze the hybrid and run matched fresh-zygote histories from its snapshot."""

import argparse
from copy import copy
from dataclasses import asdict
import gzip
from hashlib import sha256
from importlib.metadata import version
import json
from pathlib import Path
import pickle
import shutil
import sys
import time
import traceback
from unittest.mock import patch

import numpy as np

from benchmarks import explore_retention as hybrid
from benchmarks.cavity_growth_rescue import save
from benchmarks.mouse_blastocyst_erk_bidirectional import CheckpointReady, largest_inside
from benchmarks.mouse_blastocyst_hybrid_erk_record import DenseLigand, compile_frames
from benchmarks.mouse_blastocyst_live_erk import LiveERK
from embryo import pocket_body as pb, reference_model as rm

SEEDS, ARMS = (1401, 1402), ("native", "erk")
START, END, DT = 9.125, 20., .125
ROOT = Path(__file__).resolve().parents[1]
PROTOCOL = ROOT / "docs/mouse_blastocyst_fresh_erk_protocol.md"
OPTIONS = dict(k=1.5, k_from=9.125, lock=True, enclosed=False, seal=100., relax_n=4,
               beta=.8, coh=.5, clock=3., clock_z=.4)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def build(seed, device, end, progress=None):
    if OPTIONS != hybrid.BATCHES["m2"]["lead"] or DT != hybrid.DT:
        raise ValueError("Hybrid no longer matches the registered model")
    settings = dict(hybrid.et.SETTINGS, extra_division_rounds=1,
                    body_enclosed=OPTIONS["enclosed"])
    options = OPTIONS.copy()
    beta = options.pop("beta")
    model = hybrid.ExploreCavity(rm.params(seed, dt=DT, end=end, gradient_device=device, **settings),
                                 beta=beta, inherit=hybrid.et.CH["inherit"], **options)
    model.fgf = False
    model.progress = progress
    return model


def freeze(out):
    snapshot = out / "frozen_source"
    if snapshot.exists():
        raise FileExistsError(snapshot)
    if not (ROOT / "benchmarks/mouse_blastocyst_fresh_erk_score.py").is_file():
        raise ValueError("Complete the registered scorer before freezing")
    for package in ("embryo", "benchmarks"):
        shutil.copytree(ROOT / package, snapshot / package,
                        ignore=shutil.ignore_patterns("__pycache__", "*.pyc", "*.nbc", "*.nbi"))
    (snapshot / "docs").mkdir()
    shutil.copyfile(PROTOCOL, snapshot / "docs" / PROTOCOL.name)
    files = {str(path.relative_to(snapshot)): digest(path) for path in sorted(snapshot.rglob("*"))
             if path.is_file()}
    environment = dict(python=sys.version, executable=sys.executable,
                       versions={name: version(name) for name in ("numpy", "scipy", "torch", "numba")})
    save(out / "source_manifest.json", dict(files=files, environment=environment))
    spec = dict(seeds=SEEDS, branches=ARMS, dt=DT, end=END, branch_time=START,
                exposure_time=1., hybrid_options=OPTIONS,
                parameters=asdict(build(SEEDS[0], "cuda:0", END).p),
                protocol_sha256=digest(PROTOCOL), source_manifest_sha256=digest(out / "source_manifest.json"))
    save(out / "registration.json", spec)
    print(f"Frozen {len(files)} files, configuration {spec['source_manifest_sha256']}", flush=True)


def verify(out):
    if ROOT != (out / "frozen_source").resolve():
        raise ValueError("Run the study from the frozen source directory")
    registration = json.loads((out / "registration.json").read_text())
    manifest = out / "source_manifest.json"
    if (digest(manifest) != registration["source_manifest_sha256"]
            or digest(PROTOCOL) != registration["protocol_sha256"]):
        raise ValueError("Frozen configuration or protocol fingerprint differs")
    inventory = json.loads(manifest.read_text())
    if any(digest(ROOT / name) != stated for name, stated in inventory["files"].items()):
        raise ValueError("A snapshotted source file changed")
    if (inventory["environment"]["python"] != sys.version
            or any(version(name) != prior for name, prior in inventory["environment"]["versions"].items())):
        raise ValueError("Frozen runtime package versions differ")
    return registration


def checkpoint_path(out, seed):
    return out / f"{seed}-zygote-t{START:g}.pkl"


def prepare(out, seed, device, end):
    model = build(seed, device, end)
    capture = DenseLigand(model)
    path = checkpoint_path(out, seed)
    if path.exists():
        raise FileExistsError(path)

    def capture_prefix(loop):
        if len(loop["addresses"]) != 32:
            raise ValueError("Shared prefix must end at 32 cells")
        allocator = copy(model.allocator)
        allocator.active = allocator.age = None
        fields = dict(vars(model), allocator=allocator, progress=None)
        temporary = path.with_suffix(".tmp")
        temporary.write_bytes(pickle.dumps((fields, loop, capture.intervals), protocol=5))
        temporary.replace(path)
        raise CheckpointReady

    try:
        with patch.object(pb.ref, "integrate_grn_interval", capture.integrate):
            model.run(capture=(START, capture_prefix))
    except CheckpointReady:
        print(f"{seed} zygote reached the shared 32-cell state at {START}", flush=True)
        return
    raise RuntimeError("Missing shared state")


def run_arm(out, seed, arm, device, end, registration):
    folder = out / f"{seed}-{arm}"
    folder.mkdir(exist_ok=False)
    began = time.monotonic()
    status = folder / "status.json"
    save(status, dict(state="running", seed=seed, arm=arm, end=end))
    try:
        path = checkpoint_path(out, seed)
        payload = path.read_bytes()
        fields, loop, dense = pickle.loads(payload)
        model = build(seed, device, end, folder / "progress.json")
        if fields["p"] != model.p or loop["t"] != START:
            raise ValueError("Checkpoint differs from the frozen hybrid")
        progress = model.progress
        vars(model).update(fields)
        model.progress, model.began, model.last_note = progress, time.monotonic(), 0.
        model.allocator.active = lambda: model.angle_switched
        model.allocator.age = lambda: model.net.age if model.net is not None else model.lens_age
        capture = DenseLigand(model)
        capture.intervals = dense
        exposure = LiveERK(model, START)
        geometry = []
        signal_native = model.signal

        def signal(sites, fit, volumes, graph, unit, fluids):
            # This call follows the regraph and readout on the current step.
            observed = dict(largest_inside=largest_inside(fit), cavity_depth=None, cavity_open=0.)
            if model.nb:
                full = model.full_fit
                wall = full["walls"][len(sites):].sum()
                area = full["areas"][len(sites):, :len(sites)].sum()
                observed["cavity_open"] = float(wall/(wall+area)) if wall+area > 0. else 0.
                lead = len(sites) + int(np.argmax(model.body_water))
                observed["cavity_depth"] = float(np.linalg.norm(full["vol_ctrs"][lead])/full["r_env"])
            geometry.append(observed)
            return signal_native(sites, fit, volumes, graph, unit, fluids)

        print(f"Started {seed} {arm} at the common prefix", flush=True)
        with patch.object(model, "signal", signal), patch.object(
                pb.ref, "integrate_grn_interval", capture.integrate):
            if arm == "erk":
                with exposure.installed():
                    result = model.run(restart=loop)
            else:
                result = model.run(restart=loop)
        frames = compile_frames(model, result, capture.intervals)
        last = {row["t"]: row["exposure"] for row in exposure.trace}
        tail = iter(geometry)
        for f, snap in zip(frames, result["snapshots"], strict=True):
            observed = next(tail) if f["t"] > START else {}
            f["geometry"] = dict(observed, water_pl=float(snap["water"]*model.water_pl), share=snap["share"],
                                 axis=snap["env_axis"], cell_axis=snap["cell_axis"],
                                 strict_inside=sum(f["inner"]), icm_count=sum(f["icm"]),
                                 lead_clearance=snap["lead_clearance"], crossing=snap["crossing"])
            if f["t"] in last:
                f["exposure"] = last[f["t"]]
        if next(tail, None) is not None:
            raise ValueError("Saved geometry and time arrays do not align")
        ledger = result["lens_ledger_pl"]
        throughput = abs(ledger["influx"]) + abs(ledger["efflux"])
        qualified = (frames[-1]["t"] == end and result["clock"] == ["BDF", 1e-9, 1e-11]
                     and not result["lens_status"] and result["envelope_vol_error"] < 1e-9
                     and result["max_ligand_error"] < 1e-7
                     and ledger["residual_abs"] <= 1e-5 * throughput + 1e-9)
        if end == END:
            stage = [f for f in frames if 64 <= len(f["addresses"]) <= 89]
            qualified &= len(stage) == 28 and stage[0]["t"] == 16.625 and stage[-1]["t"] == END
        wall = time.monotonic()-began
        dense_path = folder / "dense_ligand.json.gz"
        tmp = dense_path.with_suffix(".tmp")
        with gzip.open(tmp, "wt", compresslevel=3) as handle:
            json.dump(capture.intervals, handle, allow_nan=False)
        tmp.replace(dense_path)
        save(folder / "result.json", dict(seed=seed, arm=arm, qualified=bool(qualified),
                                         protocol_sha256=registration["protocol_sha256"],
                                         source_manifest_sha256=registration["source_manifest_sha256"],
                                         checkpoint_sha256=sha256(payload).hexdigest(),
                                         dense_sha256=digest(dense_path), params=asdict(model.p), frames=frames,
                                         max_crossing=result["max_crossing"], hydraulic_status=result["lens_status"],
                                         water_ledger=ledger, body_surface_area_max=result["body_surface_area_max"],
                                         ligand_error=result["max_ligand_error"],
                                         geometry_error=result["envelope_vol_error"], wall=wall))
        save(status, dict(state="completed" if qualified else "unqualified", seed=seed, arm=arm,
                          end=end, wall=wall))
        print(f"Finished {seed} {arm}, qualified={qualified}, wall={wall:.1f} s", flush=True)
        if not qualified:
            raise RuntimeError("Branch missed the registered numerical or stage checks")
    except Exception as err:
        save(folder / "failure.json", dict(error=repr(err), traceback=traceback.format_exc()))
        if not (folder / "result.json").exists():
            save(status, dict(state="failed", seed=seed, arm=arm, error=repr(err)))
        raise


def main():
    import torch

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--mode", choices=("freeze", "prepare", *ARMS), required=True)
    parser.add_argument("--seed", type=int)
    parser.add_argument("--device", default="cuda:0")
    parser.add_argument("--preflight", action="store_true")
    args = parser.parse_args()
    torch.set_num_threads(1)
    args.out.mkdir(parents=True, exist_ok=True)
    if args.mode == "freeze":
        freeze(args.out)
        return
    if args.preflight:
        if args.seed != 1313:
            raise ValueError("Use the known history 1313 for preflight")
        end = 9.5
        reg = dict(protocol_sha256=digest(PROTOCOL), source_manifest_sha256="preflight")
    else:
        reg = verify(args.out)
        if args.seed not in reg["seeds"]:
            raise ValueError("Seed is outside the registered cohort")
        end = reg["end"]
    if args.mode == "prepare":
        prepare(args.out, args.seed, args.device, end)
    else:
        run_arm(args.out, args.seed, args.mode, args.device, end, reg)


if __name__ == "__main__":
    main()
