"""Extend the pinned fresh-zygote model from its original shared checkpoint."""

import argparse
from copy import copy
from dataclasses import asdict, replace
import gzip
from hashlib import sha256
import json
from pathlib import Path
import pickle
import time
import traceback
from unittest.mock import patch

import numpy as np

from benchmarks import mouse_blastocyst_fresh_erk as fresh
from embryo import pocket_body as pb

END, MIDDLE, FIRST_128 = 25.625, 20., 24.625
PROTOCOL = Path(__file__).resolve().parents[1] / "docs/mouse_blastocyst_frozen_128_protocol.md"


def register(previous, out, prior):
    path = out / "registration.json"
    if path.exists():
        raise FileExistsError(path)
    parent = json.loads((previous / "summary.json").read_text())
    if not parent["all_pairs_qualified"] or prior["end"] != MIDDLE:
        raise ValueError("Expected the qualified frozen early cohort")
    source = {str(s): fresh.digest(fresh.checkpoint_path(previous, s)) for s in prior["seeds"]}
    for history in parent["histories"]:
        for branch, row in history["status"].items():
            record = previous / f"{history['seed']}-{branch}" / "result.json"
            if (row["sha256"] != fresh.digest(record)
                    or json.loads(record.read_text())["checkpoint_sha256"] != source[str(history["seed"])]):
                raise ValueError("Old result or restart state differs from the qualified early run")
    registration = dict(prior, end=END, parameters=dict(prior["parameters"], end=END),
                        first_128=FIRST_128, previous=str(previous.resolve()), checkpoint_sha256=source,
                        parent_registration_sha256=fresh.digest(previous / "registration.json"),
                        parent_summary_sha256=fresh.digest(previous / "summary.json"),
                        protocol_sha256=fresh.digest(PROTOCOL), adapter_sha256=fresh.digest(Path(__file__)))
    fresh.save(path, registration)
    print(f"Registered frozen extension through t={END}", flush=True)


def geometry_snapshot(model, sites, fit):
    observed = dict(largest_inside=fresh.largest_inside(fit), cavity_depth=None, cavity_open=0.)
    n = len(sites)
    if model.nb:
        body = model.full_fit
        wall = body["walls"][n:].sum()
        area = body["areas"][n:, :n].sum()
        observed["cavity_open"] = float(wall/(wall+area)) if wall+area > 0. else 0.
        lead = n + int(np.argmax(model.body_water))
        observed["cavity_depth"] = float(np.linalg.norm(body["vol_ctrs"][lead])/body["r_env"])
    return observed


def recorded_frames(model, result, dense, geometry, exposure):
    frames = fresh.compile_frames(model, result, dense)
    tail = iter(geometry)
    exposure_by_time = {row["t"]: row["exposure"] for row in exposure}
    for frame, snap in zip(frames, result["snapshots"], strict=True):
        observed = next(tail) if frame["t"] > fresh.START else {}
        frame["geometry"] = dict(observed, water_pl=float(snap["water"]*model.water_pl),
                                 share=snap["share"], axis=snap["env_axis"], cell_axis=snap["cell_axis"],
                                 strict_inside=sum(frame["inner"]), icm_count=sum(frame["icm"]),
                                 lead_clearance=snap["lead_clearance"], crossing=snap["crossing"])
        if frame["t"] in exposure_by_time:
            frame["exposure"] = exposure_by_time[frame["t"]]
    if next(tail, None) is not None:
        raise ValueError("Step geometry and frames are misaligned")
    return frames


def overlap(old, frames):
    now = [frame for frame in frames if frame["t"] <= old[-1]["t"]]
    if [(a["t"], a["addresses"]) for a in old] != [(a["t"], a["addresses"]) for a in now]:
        raise ValueError("Extended division schedule differs from the frozen early run")
    pairs = list(zip(old, now, strict=True))
    def differences(key, rows):
        return sum(int(np.count_nonzero(np.asarray(a[key]) != b[key])) for a, b in rows)
    def maximum(key, rows):
        return max(float(np.max(abs(np.asarray(a[key])-b[key]))) for a, b in rows)
    return dict(through=old[-1]["t"], frames=len(old), exact=old==now,
                label_differences=differences("labels", pairs), inside_differences=differences("inner", pairs),
                icm_differences=differences("icm", pairs), max_marker_change=maximum("markers", pairs),
                max_ligand_change=maximum("raw", pairs),
                max_volume_change=max(abs(a["geometry"]["water_pl"]-b["geometry"]["water_pl"]) for a,b in pairs),
                endpoint_label_differences=differences("labels", pairs[-1:]),
                endpoint_inside_differences=differences("inner", pairs[-1:]))


def run_arm(previous, out, reg, seed, arm, device, resume=False, smoke=False):
    folder = out / f"{seed}-{arm}"
    folder.mkdir(exist_ok=resume)
    start = time.monotonic()
    status_file = folder / "status.json"
    if resume and (folder / "result.json").exists():
        raise FileExistsError("Refusing to replace completed output")
    end = reg["end"]
    boundary = 9.25 if smoke else MIDDLE
    checkpoint = folder / f"restart-t{boundary:g}.pkl.gz"
    fresh.save(status_file, dict(state="running", seed=seed, arm=arm, end=end, resumed=resume))
    try:
        old_path = previous / f"{seed}-{arm}" / "result.json"
        old = json.loads(old_path.read_text())
        source = fresh.checkpoint_path(previous, seed)
        original_hash = fresh.digest(source)
        if original_hash != old["checkpoint_sha256"] or original_hash != reg["checkpoint_sha256"][str(seed)]:
            raise ValueError("Original 32-cell checkpoint hash changed")
        model = fresh.build(seed, device, end, folder / "progress.json")
        geometry, exposure_trace, exposure_previous, exposure_end = [], [], {}, None
        if resume:
            with gzip.open(checkpoint, "rb") as handle:
                state = pickle.load(handle)
            fields, loop, dense, geometry, exposure_trace, exposure_previous, exposure_end, origin = state
            if loop["t"] != boundary or origin != original_hash:
                raise ValueError("Incompatible extension restart")
        else:
            fields, loop, dense = pickle.loads(source.read_bytes())
            if loop["t"] != fresh.START or len(loop["addresses"]) != 32:
                raise ValueError("Expected original 32-cell restart")
        if replace(fields["p"], end=end) != model.p:
            raise ValueError("Extension may change only the registered stop time")
        params, progress = model.p, model.progress
        vars(model).update(fields)
        model.p, model.progress = params, progress
        model.began, model.last_note = time.monotonic(), 0.
        model.allocator.active = lambda: model.angle_switched
        model.allocator.age = lambda: model.net.age if model.net is not None else model.lens_age
        recorder, erk = fresh.DenseLigand(model), fresh.LiveERK(model, fresh.START)
        recorder.intervals = dense
        erk.trace, erk.previous, erk.last_end = exposure_trace, exposure_previous, exposure_end
        native_signal = model.signal

        def signal(sites, fit, volumes, graph, unit, fluids):
            geometry.append(geometry_snapshot(model, sites, fit))
            return native_signal(sites, fit, volumes, graph, unit, fluids)

        def save_restart(current):
            allocator = copy(model.allocator)
            allocator.active = allocator.age = None
            fields = {k: v for k, v in vars(model).items() if k != "signal"}
            fields.update(allocator=allocator, progress=None)
            state = (fields, current, recorder.intervals, geometry, erk.trace, erk.previous,
                     erk.last_end, original_hash)
            temporary = checkpoint.with_suffix(".tmp")
            with gzip.open(temporary, "wb", compresslevel=1) as handle:
                pickle.dump(state, handle, protocol=5)
            temporary.replace(checkpoint)
            if not smoke:
                prefix = recorded_frames(model, dict(snapshots=current["snapshots"]),
                                         recorder.intervals, geometry, erk.trace)
                fresh.save(folder / "overlap-t20.json", overlap(old["frames"], prefix))
            print(f"{seed} {arm} saved restart at {boundary:g}", flush=True)

        checkpoint_at = None if resume else (boundary, save_restart)
        print(f"Started {seed} {arm} from t={loop['t']} through {end}", flush=True)
        with patch.object(model, "signal", signal), patch.object(
                pb.ref, "integrate_grn_interval", recorder.integrate):
            if arm == "erk":
                with erk.installed():
                    result = model.run(restart=loop, capture=checkpoint_at)
            else:
                result = model.run(restart=loop, capture=checkpoint_at)
        frames = recorded_frames(model, result, recorder.intervals, geometry, erk.trace)
        ledger = result["lens_ledger_pl"]
        throughput = abs(ledger["influx"]) + abs(ledger["efflux"])
        qualified = (frames[-1]["t"] == end and result["clock"] == ["BDF", 1e-9, 1e-11]
                     and not result["lens_status"] and result["envelope_vol_error"] < 1e-9
                     and result["max_ligand_error"] < 1e-7
                     and ledger["residual_abs"] <= 1e-5 * throughput + 1e-9)
        first_128 = next((f["t"] for f in frames if len(f["addresses"]) == 128), None)
        if not smoke:
            qualified &= first_128 == FIRST_128 and len(frames[-1]["addresses"]) == 128
        dense_path = folder / "dense_ligand.json.gz"
        temporary = dense_path.with_suffix(".tmp")
        with gzip.open(temporary, "wt", compresslevel=3) as handle:
            json.dump(recorder.intervals, handle, allow_nan=False)
        temporary.replace(dense_path)
        wall = time.monotonic()-start
        fresh.save(folder / "result.json", dict(
            seed=seed, arm=arm, qualified=bool(qualified), protocol_sha256=reg["protocol_sha256"],
            source_manifest_sha256=reg["source_manifest_sha256"], checkpoint_sha256=original_hash,
            dense_sha256=fresh.digest(dense_path), restart_sha256=fresh.digest(checkpoint),
            params=asdict(model.p), frames=frames, max_crossing=result["max_crossing"],
            hydraulic_status=result["lens_status"], water_ledger=ledger,
            body_surface_area_max=result["body_surface_area_max"], ligand_error=result["max_ligand_error"],
            geometry_error=result["envelope_vol_error"], first_128=first_128, wall=wall))
        fresh.save(status_file, dict(state="completed" if qualified else "unqualified",
                                     seed=seed, arm=arm, end=end, first_128=first_128, wall=wall))
        print(f"Finished {seed} {arm}, qualified={qualified}, wall={wall:.1f}s", flush=True)
        if not qualified:
            raise RuntimeError("Extension failed a registered gate")
    except Exception as exc:
        fresh.save(folder/"failure.json", dict(error=repr(exc), traceback=traceback.format_exc()))
        if not (folder/"result.json").exists():
            fresh.save(status_file, dict(state="failed", seed=seed, arm=arm, error=repr(exc)))
        raise


def main():
    import torch

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--previous", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--mode", required=True, choices=("register", *fresh.ARMS))
    parser.add_argument("--seed", type=int)
    parser.add_argument("--device", default="cuda:0")
    parser.add_argument("--resume", action="store_true")
    parser.add_argument("--smoke", action="store_true")
    args = parser.parse_args()
    torch.set_num_threads(1)
    args.out.mkdir(parents=True, exist_ok=True)
    prior = fresh.verify(args.previous)
    if args.mode == "register":
        register(args.previous, args.out, prior)
        return
    reg = json.loads((args.out / "registration.json").read_text())
    if (reg["source_manifest_sha256"] != prior["source_manifest_sha256"]
            or reg["adapter_sha256"] != fresh.digest(Path(__file__))
            or reg["protocol_sha256"] != fresh.digest(PROTOCOL) or args.seed not in reg["seeds"]):
        raise ValueError("Extension code, protocol, source tree or seed differs from registration")
    if args.smoke:
        reg = dict(reg, end=9.5)
    run_arm(args.previous, args.out, reg, args.seed, args.mode, args.device, args.resume, args.smoke)


if __name__ == "__main__":
    main()
