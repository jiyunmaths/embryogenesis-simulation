"""Restart a common live ERK state with endogenous or reference mechanical drive."""

import argparse
from contextlib import contextmanager, nullcontext
from copy import copy
from dataclasses import asdict
import fcntl
import gzip
from hashlib import sha256
import json
from pathlib import Path
import pickle
import time
import traceback
from unittest.mock import patch

import numpy as np
from scipy.sparse.csgraph import connected_components

from benchmarks import mouse_blastocyst_hybrid_erk_record as record
from benchmarks.cavity_growth_rescue import save
from benchmarks.mouse_blastocyst_erk_exposure import SCALE
from benchmarks.mouse_blastocyst_live_erk import LiveERK
from embryo import pocket_body as pb

START, BRANCH = 9.125, 9.25
ARMS = ("live", "reference")
PROTOCOL = record.PROTOCOL.with_name("mouse_blastocyst_erk_bidirectional_protocol.md")


class CheckpointReady(Exception):
    pass


def checkpoint_path(out, seed):
    return out / f"{seed}-shared-t{BRANCH:g}.pkl"


def archive_path(seed):
    return record.hybrid.OUT.parent / "mouse-blastocyst-hybrid-erk-v1" / f"{seed}-record.json.gz"


def native_tape(seed):
    path = archive_path(seed)
    with gzip.open(path, "rt") as fh:
        archive = json.load(fh)
    if not archive["qualified"] or archive["seed"] != seed or archive["dt"] != record.STEP:
        raise ValueError("A qualified faster-clock capture is required for the reference force")
    tape = {}
    for key, row in archive["dense"].items():
        markers = np.asarray(row["pre_markers"])
        contrast = np.log(np.maximum(markers, 1e-12) / SCALE)
        tape[float(key)] = (row["addresses"], np.tanh(contrast[:, 0]-contrast[:, 1]))
    return path, tape


def prepare(seed, device, out, end):
    model, archived = record.build(seed, device, end, None)
    capture = record.DenseLigand(model)
    erk = LiveERK(model, START)
    path = checkpoint_path(out, seed)
    if path.exists():
        raise FileExistsError(path)

    def write_checkpoint(loop):
        # Keep the model and loop together to preserve their shared arrays.
        allocator = copy(model.allocator)
        allocator.active = allocator.age = None
        fields = dict(vars(model), allocator=allocator, progress=None)
        prefix = dict(dense=capture.intervals, exposure=erk.trace, previous=erk.previous,
                      last_end=erk.last_end, archived_path=str(archived.resolve()),
                      protocol_sha256=sha256(PROTOCOL.read_bytes()).hexdigest())
        temporary = path.with_suffix(".tmp")
        temporary.write_bytes(pickle.dumps((fields, loop, prefix), protocol=5))
        temporary.replace(path)
        raise CheckpointReady

    try:
        with patch.object(pb.ref, "integrate_grn_interval", capture.integrate), erk.installed():
            model.run(capture=(BRANCH, write_checkpoint))
    except CheckpointReady:
        print(f"Shared state ready for {seed} at t={BRANCH}", flush=True)
        return
    raise RuntimeError("The run never reached the common branch point")


def restore(model, payload):
    # The paired coordinator generates this checkpoint in the prepare step.
    fields, loop, prefix = pickle.loads(payload)
    params, progress = model.p, model.progress
    if fields["p"] != params or loop["t"] != BRANCH or prefix["last_end"] != BRANCH:
        raise ValueError("Inconsistent hybrid and ERK state at restart")
    vars(model).update(fields)
    model.p, model.progress = params, progress
    model.allocator.active = lambda: model.angle_switched
    model.allocator.age = lambda: model.net.age if model.net is not None else model.lens_age
    return loop, prefix


def largest_inside(fit):
    inside = np.flatnonzero(fit["walls"] <= 1e-7)
    if inside.size == 0:
        return 0
    contacts = fit["areas"][np.ix_(inside, inside)] > 1e-7
    _, labels = connected_components(contacts, directed=False)
    return int(np.bincount(labels).max())


@contextmanager
def mechanical_drive(model, tape):
    """Substitute the native reference contrast at both force consumers."""
    move_native, contact_native = model.move, model.contact_contrast
    used, shape = {}, {}

    def replacement(rho):
        start = model.snapshots[-1]["t"]
        addresses, baseline = tape[start]
        if addresses != model.addr or len(baseline) != len(rho):
            raise ValueError(f"Unmatched reference force at t={start}")
        return start, baseline

    def contact(rho, graph):
        _, baseline = replacement(rho)
        return contact_native(baseline, graph)

    def move(sites, volume, fit, affine, strain, graph, fluid, rho, pol, dt, dry_volume):
        start, baseline = replacement(rho)
        actual = baseline if model.reference_drive else rho
        used[start] = dict(rho=actual.tolist(), endogenous=rho.tolist(), reference=baseline.tolist())
        step = move_native(sites, volume, fit, affine, strain, graph, fluid, actual, pol, dt, dry_volume)
        shape[round(start + dt, 8)] = largest_inside(step[1])
        return step

    scope = patch.object(model, "contact_contrast", contact) if model.reference_drive else nullcontext()
    with patch.object(model, "move", move), scope:
        yield used, shape


def write_record(seed, arm, device, out, end):
    folder = out / f"{seed}-{arm}"
    folder.mkdir(exist_ok=False)
    status = folder / "status.json"
    save(status, dict(state="running", seed=seed, arm=arm, end=end))
    began = time.monotonic()
    try:
        path, tape = native_tape(seed)
        model, archived = record.build(seed, device, end, folder / "progress.json")
        payload = checkpoint_path(out, seed).read_bytes()
        loop, prefix = restore(model, payload)
        model.began = time.monotonic()
        model.last_note = 0.
        model.reference_drive = arm == "reference"
        capture = record.DenseLigand(model)
        capture.intervals = prefix["dense"]
        erk = LiveERK(model, START)
        erk.trace, erk.previous, erk.last_end = prefix["exposure"], prefix["previous"], prefix["last_end"]
        print(f"Started {seed} {arm} at t={BRANCH}", flush=True)
        with mechanical_drive(model, tape) as (used, shape), patch.object(
                pb.ref, "integrate_grn_interval", capture.integrate), erk.installed():
            result = model.run(restart=loop)
        frames = record.compile_frames(model, result, capture.intervals)
        exposure = {}
        for item in erk.trace:
            exposure[item["t"]] = item["exposure"]
        for i, (frame, snapshot) in enumerate(zip(frames, result["snapshots"], strict=True)):
            frame["geometry"] = dict(water_pl=snapshot["water"]*model.water_pl, share=snapshot["share"],
                                     axis=snapshot["env_axis"], cavity_depth=model.x_depth[i],
                                     strict_inside=int(sum(frame["inner"])), icm_count=int(sum(frame["icm"])),
                                     cavity_open=model.x_open[i], largest_inside=shape.get(frame["t"]))
            if frame["t"] in exposure:
                frame["exposure"] = exposure[frame["t"]]
        ledger = result["lens_ledger_pl"]
        throughput = abs(ledger["influx"]) + abs(ledger["efflux"])
        qualified = (frames[-1]["t"] == end and result["clock"] == ["BDF", 1e-9, 1e-11]
                     and not result["lens_status"] and result["envelope_vol_error"] < 1e-9
                     and result["max_ligand_error"] < 1e-7
                     and ledger["residual_abs"] <= 1e-5 * throughput + 1e-9)
        if end == record.END:
            staged = [f for f in frames if 64 <= len(f["addresses"]) <= 89]
            qualified &= len(staged) == 28 and staged[0]["t"] == 16.625 and staged[-1]["t"] == end
        initial = capture.intervals[f"{START:.9f}"]["values"][0][0]
        output = folder / f"{seed}-record.json.gz"
        temporary = output.with_suffix(".tmp")
        wall = time.monotonic()-began
        data = dict(seed=seed, arm=arm, dt=record.STEP, params=asdict(model.p), qualified=bool(qualified),
                    archived_path=str(archived.resolve()), checkpoint_sha256=sha256(payload).hexdigest(),
                    reference_sha256=sha256(path.read_bytes()).hexdigest(), initial_exposure=initial,
                    protocol_sha256=prefix["protocol_sha256"], frames=frames, dense=capture.intervals,
                    mechanical_drive=used, hydraulic_status=result["lens_status"], water_ledger=ledger,
                    ligand_error=result["max_ligand_error"], geometry_error=result["envelope_vol_error"],
                    max_crossing=result["max_crossing"], wall=wall)
        with gzip.open(temporary, "wt", compresslevel=3) as fh:
            json.dump(data, fh, allow_nan=False)
        temporary.replace(output)
        save(status, dict(state="completed" if qualified else "unqualified", seed=seed, arm=arm,
                          end=end, wall=wall, output=output.name))
        print(f"Finished {seed} {arm}, qualified={qualified}, wall={wall:.1f} s", flush=True)
        if not qualified:
            raise RuntimeError("Live arm failed its qualification checks")
    except Exception as exc:
        save(folder / "failure.json", dict(seed=seed, arm=arm, error=repr(exc), traceback=traceback.format_exc()))
        if not (folder / f"{seed}-record.json.gz").exists():
            save(status, dict(state="failed", seed=seed, arm=arm, error=repr(exc)))
        raise


def main():
    import torch

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seed", type=int, choices=record.HISTORIES, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--device", default="cpu")
    parser.add_argument("--mode", choices=("prepare", *ARMS), required=True)
    parser.add_argument("--preflight", action="store_true")
    args = parser.parse_args()
    torch.set_num_threads(1)
    args.out.mkdir(parents=True, exist_ok=True)
    end = 9.5 if args.preflight else record.END
    # A coordinator and a separately scheduled worker may request the same
    # run. Hold the lock through its final atomic output.
    with (args.out / f".{args.seed}-{args.mode}.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if args.mode == "prepare":
            path = checkpoint_path(args.out, args.seed)
            if path.exists():
                model, _ = record.build(args.seed, args.device, end, None)
                restore(model, path.read_bytes())
                print(f"Using completed shared state for {args.seed}", flush=True)
            else:
                prepare(args.seed, args.device, args.out, end)
        else:
            folder = args.out / f"{args.seed}-{args.mode}"
            status_path = folder / "status.json"
            if status_path.exists():
                status = json.loads(status_path.read_text())
                if (status["state"] != "completed" or status["end"] != end
                        or not (folder / status["output"]).is_file()):
                    raise RuntimeError(f"Existing run is incomplete or has a different stop time: {folder}")
                print(f"Using completed {args.seed} {args.mode}", flush=True)
            else:
                write_record(args.seed, args.mode, args.device, args.out, end)


if __name__ == "__main__":
    main()
