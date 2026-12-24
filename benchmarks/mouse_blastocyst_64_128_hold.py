"""Apply the native zero-net-pumping hold across the final cleavage wave."""

import argparse
from copy import copy
from dataclasses import asdict, replace
import gzip
from importlib.util import module_from_spec, spec_from_file_location
import json
from pathlib import Path
import pickle
import time
import traceback
from unittest.mock import patch

import numpy as np

from benchmarks import mouse_blastocyst_fresh_erk as fresh
from embryo import pocket_body as pb

ROOT = Path(__file__).resolve().parents[1]
PROTOCOL = ROOT / "docs/mouse_blastocyst_64_128_hold_protocol.md"
HOLD, TOLERANCE_PL = 16.625, .05
LATE_PATH = Path(__file__).with_name("mouse_blastocyst_frozen_128.py")
spec = spec_from_file_location("frozen_128_adapter", LATE_PATH)
late = module_from_spec(spec)
spec.loader.exec_module(late)


def register(out, previous, fill, prior):
    target = out / "registration.json"
    if target.exists():
        raise FileExistsError(target)
    reference = json.loads((fill / "registration.json").read_text())
    results = json.loads((fill / "summary.json").read_text())
    if (reference["source_manifest_sha256"] != prior["source_manifest_sha256"]
            or reference["adapter_sha256"] != fresh.digest(LATE_PATH)
            or reference["end"] != late.END or results["qualified_pairs"] != len(prior["seeds"])):
        raise ValueError("Expected the qualified filling comparison on the pinned model")
    fresh.save(target, dict(
        reference, hold_start=HOLD, hold_water_tolerance_pl=TOLERANCE_PL,
        fill_summary_sha256=fresh.digest(fill / "summary.json"),
        fill_registration_sha256=fresh.digest(fill / "registration.json"),
        prior_registration_sha256=fresh.digest(previous / "registration.json"),
        parent_adapter_sha256=fresh.digest(LATE_PATH),
        adapter_sha256=fresh.digest(Path(__file__)), protocol_sha256=fresh.digest(PROTOCOL)))
    print(f"Registered hold from t={HOLD} through t={late.END}", flush=True)


def water(model, fluid):
    body = model.body_water * model.water_pl
    free = float(fluid[:, 0].sum()*model.water_pl) if fluid is not None else 0.
    return dict(total=float(body.sum()+free), bodies=body.tolist(), free=free, ids=list(model.body_ids))


def held_water(initial, trace, t, tol):
    lead_id = initial["target_body_id"]
    drift_total = max(abs(row["total"]-initial["target_total_pl"]) for row in trace)
    drift_body, other = 0., 0.
    same = True
    for row in trace:
        if lead_id not in row["ids"]:
            same = False
            dominant = 0.
        else:
            dominant = row["bodies"][row["ids"].index(lead_id)]
            same &= dominant == max(row["bodies"])
        drift_body = max(drift_body, abs(dominant-initial["target_body_pl"]))
        other = max(other, row["total"]-dominant)
    return dict(initial, start_t=t, max_total_drift_pl=drift_total, max_body_drift_pl=drift_body,
                max_other_water_pl=other, same_body_every_frame=same,
                qualified=bool(same and max(drift_total, drift_body, other) <= tol))


def run_arm(previous, fill, out, reg, seed, arm, device, smoke=False):
    end, boundary = (10., 9.5) if smoke else (late.END, HOLD)
    folder = out / f"{seed}-{arm}"
    folder.mkdir(exist_ok=False)
    status = folder / "status.json"
    fresh.save(status, dict(state="running", seed=seed, arm=arm, end=end))
    began = time.monotonic()
    try:
        source = fresh.checkpoint_path(previous, seed)
        packet = source.read_bytes()
        origin = fresh.sha256(packet).hexdigest()
        if origin != reg["checkpoint_sha256"][str(seed)]:
            raise ValueError("Original 32-cell checkpoint changed")
        fields, loop, dense = pickle.loads(packet)
        model = fresh.build(seed, device, end, folder / "progress.json")
        if replace(fields["p"], end=end) != model.p or loop["t"] != fresh.START:
            raise ValueError("Only stop time may differ from the original saved parameters")
        params, progress = model.p, model.progress
        vars(model).update(fields)
        model.p, model.progress = params, progress
        model.began, model.last_note = time.monotonic(), 0.
        model.allocator.active = lambda: model.angle_switched
        model.allocator.age = lambda: model.net.age if model.net is not None else model.lens_age
        recorder, erk = fresh.DenseLigand(model), fresh.LiveERK(model, fresh.START)
        recorder.intervals = dense
        geometry, cuts, trace = [], [], []
        initial = {}
        signal_native, hydraulics_native = model.signal, model.hydraulics
        checkpoint = folder / f"hold-start-t{boundary:g}.pkl.gz"

        def checkpoint_start(current):
            observed = water(model, current["fluids"])
            if not observed["ids"]:
                raise ValueError("The hold requires an existing cavity")
            if not smoke and len(current["addresses"]) != 64:
                raise ValueError("The hold must begin in the first 64-cell state")
            lead = int(np.argmax(observed["bodies"]))
            initial.update(target_total_pl=observed["total"], target_body_pl=observed["bodies"][lead],
                           target_body_id=observed["ids"][lead])
            trace.append(dict(t=boundary, stage="start", **observed))
            allocator = copy(model.allocator)
            allocator.active = allocator.age = None
            fields = {k: v for k, v in vars(model).items() if k not in ("signal", "hydraulics")}
            fields.update(allocator=allocator, progress=None)
            state = (fields, current, recorder.intervals, geometry, erk.trace, erk.previous, erk.last_end, origin)
            temporary = checkpoint.with_suffix(".tmp")
            with gzip.open(temporary, "wb", compresslevel=1) as handle:
                pickle.dump(state, handle, protocol=5)
            temporary.replace(checkpoint)
            frames = late.recorded_frames(model, dict(snapshots=current["snapshots"]),
                                          recorder.intervals, geometry, erk.trace)
            base = json.loads((fill/f"{seed}-{arm}"/"result.json").read_text())
            comparison = late.overlap([f for f in base["frames"] if f["t"] <= boundary], frames)
            fresh.save(folder/"hold-start.json", dict(t=boundary, **initial, prefix_replay=comparison))
            print(f"{seed} {arm} holding {initial['target_body_pl']:.8f} pL at t={boundary}", flush=True)

        def step(t, normals, offsets, graph, fluid, stress, supply, load, rho, seal, dt):
            args = (t, normals, offsets, graph, fluid, stress, supply, load, rho, seal, dt)
            if t < boundary:
                return hydraulics_native(*args)
            with patch.object(model, "pump_capacity", lambda: lambda seconds: 0.):
                value = hydraulics_native(*args)
            trace.append(dict(t=t+dt, stage="post_hydraulics", **water(model, value[0])))
            return value

        def signal(sites, fit, volumes, graph, unit, fluid):
            t_end = fresh.DT + model.snapshots[-1]["t"]
            observed = late.geometry_snapshot(model, sites, fit)
            if t_end >= boundary:
                reading = water(model, fluid)
                observed.update(dominant_body_pl=max(reading["bodies"], default=0.),
                                body_ids=reading["ids"], free_water_pl=reading["free"])
                if t_end > boundary:
                    trace.append(dict(t=t_end, stage="post_regraph", **reading))
            geometry.append(observed)
            return signal_native(sites, fit, volumes, graph, unit, fluid)

        def record_cut(t, addresses, fit):
            if t >= boundary:
                cuts.append(dict(t=t, addresses=list(addresses), inner=(fit["walls"] <= 1e-7).tolist()))

        print(f"Started {seed} {arm} from t={fresh.START}, hold at t={boundary}", flush=True)
        with (patch.object(model, "signal", signal), patch.object(model, "hydraulics", step),
              patch.object(pb.ref, "integrate_grn_interval", recorder.integrate)):
            if arm == "erk":
                with erk.installed():
                    result = model.run(restart=loop, capture=(boundary, checkpoint_start), after_division=record_cut)
            else:
                result = model.run(restart=loop, capture=(boundary, checkpoint_start), after_division=record_cut)
        frames = late.recorded_frames(model, result, recorder.intervals, geometry, erk.trace)
        if len(trace) != 1 + 2*round((end-boundary)/fresh.DT):
            raise ValueError("Incomplete fixed-water records")
        hold = held_water(initial, trace, boundary, TOLERANCE_PL)
        ledger = result["lens_ledger_pl"]
        throughput = abs(ledger["influx"]) + abs(ledger["efflux"])
        qualified = (frames[-1]["t"] == end and result["clock"] == ["BDF", 1e-9, 1e-11]
                     and not result["lens_status"] and result["envelope_vol_error"] < 1e-9
                     and result["max_ligand_error"] < 1e-7
                     and ledger["residual_abs"] <= 1e-5 * throughput + 1e-9)
        first_128 = next((f["t"] for f in frames if len(f["addresses"]) == 128), None)
        if not smoke:
            qualified &= first_128 == late.FIRST_128 and len(frames[-1]["addresses"]) == 128
        dense_path = folder / "dense_ligand.json.gz"
        temporary = dense_path.with_suffix(".tmp")
        with gzip.open(temporary, "wt", compresslevel=3) as handle:
            json.dump(recorder.intervals, handle, allow_nan=False)
        temporary.replace(dense_path)
        wall = time.monotonic()-began
        fresh.save(folder/"result.json", dict(
            seed=seed, arm=arm, qualified=bool(qualified), hold=hold, fixed_water_trace=trace,
            cut_geometry=cuts, protocol_sha256=reg["protocol_sha256"],
            source_manifest_sha256=reg["source_manifest_sha256"], checkpoint_sha256=origin,
            hold_checkpoint_sha256=fresh.digest(checkpoint), dense_sha256=fresh.digest(dense_path),
            params=asdict(model.p), frames=frames, max_crossing=result["max_crossing"],
            hydraulic_status=result["lens_status"], water_ledger=ledger,
            body_surface_area_max=result["body_surface_area_max"], ligand_error=result["max_ligand_error"],
            geometry_error=result["envelope_vol_error"], first_128=first_128, wall=wall))
        success = qualified and hold["qualified"]
        fresh.save(status, dict(state="completed" if success else "unqualified", seed=seed, arm=arm,
                                end=end, first_128=first_128, wall=wall, hold=hold))
        print(f"Finished {seed} {arm}, numerical={qualified}, hold={hold['qualified']}", flush=True)
        if not success:
            raise RuntimeError("The branch missed its numerical or volume-hold check")
    except Exception as exc:
        fresh.save(folder/"failure.json", dict(error=repr(exc), traceback=traceback.format_exc()))
        if not (folder/"result.json").exists():
            fresh.save(status, dict(state="failed", seed=seed, arm=arm, error=repr(exc)))
        raise


def main():
    import torch
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--previous", required=True, type=Path)
    parser.add_argument("--fill", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--mode", required=True, choices=("register", *fresh.ARMS))
    parser.add_argument("--seed", type=int)
    parser.add_argument("--device", default="cuda:0")
    parser.add_argument("--smoke", action="store_true")
    args = parser.parse_args()
    torch.set_num_threads(1)
    args.out.mkdir(parents=True, exist_ok=True)
    prior = fresh.verify(args.previous)
    if args.mode == "register":
        register(args.out, args.previous, args.fill, prior)
        return
    reg = json.loads((args.out/"registration.json").read_text())
    if (reg["source_manifest_sha256"] != prior["source_manifest_sha256"]
            or reg["adapter_sha256"] != fresh.digest(Path(__file__))
            or reg["parent_adapter_sha256"] != fresh.digest(LATE_PATH)
            or reg["protocol_sha256"] != fresh.digest(PROTOCOL)
            or args.seed not in reg["seeds"]):
        raise ValueError("Hold code, protocol, source tree or seed differs from registration")
    run_arm(args.previous, args.fill, args.out, reg, args.seed, args.mode, args.device, args.smoke)


if __name__ == "__main__":
    main()
