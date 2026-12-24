"""Continue exact 64-cell states with full filling and two cavity-volume holds."""

import argparse
from copy import copy
from dataclasses import replace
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

from benchmarks import mouse_blastocyst_fresh_erk as fresh
from embryo import pocket_body as pb

START, FORK, END, LAST_CUT = 16.625, 22., 25.625, 24.5
STEPS = (.125, .0625)
ARMS = ("fill", "hold199", "hold350", "fill_repeat")
TOLERANCE = .05
CAP_EPS = 1e-7
EXTERIOR_CUTOFF = 1e-7
MID_TARGET = 350.
SCORER = Path(__file__).with_name("mouse_blastocyst_exposure_volume_score.py")


def source_checkpoint(previous, seed):
    return previous / f"{seed}-native" / f"hold-start-t{START:g}.pkl.gz"


def run_dir(out, seed, dt, arm):
    return out / f"{seed}-{dt:g}-{arm}"


def register(out, frozen, previous, protocol):
    parent = json.loads((previous / "registration.json").read_text())
    comparison = json.loads((previous / "summary.json").read_text())
    if comparison["qualified_pairs"] != len(fresh.SEEDS) or parent["hold_start"] != START:
        raise ValueError("The archived 64-cell checkpoints must come from the qualified hold study")
    selected = {}
    for history in comparison["histories"]:
        seed = history["seed"]
        original = previous / f"{seed}-native" / "result.json"
        record = json.loads(original.read_text())
        digest = fresh.digest(source_checkpoint(previous, seed))
        if not record["qualified"] or digest != record["hold_checkpoint_sha256"]:
            raise ValueError(f"Unverified native checkpoint {seed}")
        founders = history["outcomes"]["native"]["hold"]["inner_retention"]["founders"]
        if not founders or any(len(a) != 5 for a in founders):
            raise ValueError(f"Expected the 32-cell founder addresses for {seed}")
        selected[seed] = dict(sha256=digest, founders=founders)
    target = out / "registration.json"
    if target.exists():
        raise FileExistsError(target)
    fresh.save(target, dict(
        source_manifest_sha256=frozen["source_manifest_sha256"],
        parent_summary_sha256=fresh.digest(previous / "summary.json"),
        adapter_sha256=fresh.digest(Path(__file__)), protocol_sha256=fresh.digest(protocol),
        scorer_sha256=fresh.digest(SCORER),
        checkpoint=selected, start=START, fork=FORK, end=END, steps=STEPS,
        arms=ARMS, tolerance_pl=TOLERANCE, middle_target_pl=MID_TARGET))
    print(f"Registered {len(selected)} histories at both steps, {START:g}–{END:g}", flush=True)


def inventory(model, fluid):
    bodies = model.body_water * model.water_pl
    free = float(fluid[:, 0].sum() * model.water_pl)
    lead = int(np.argmax(bodies)) if len(bodies) else None
    return dict(
        water_pl=float(bodies.sum() + free), free_water_pl=free,
        bodies_pl=bodies.tolist(), body_ids=list(model.body_ids),
        dominant_body_pl=float(bodies[lead]) if lead is not None else 0.,
        dominant_body_id=model.body_ids[lead] if lead is not None else None)


def covered_group(fit, selected):
    inside = np.flatnonzero(selected & (fit["walls"] <= EXTERIOR_CUTOFF))
    if not len(inside):
        return 0
    adjacency = fit["areas"][np.ix_(inside, inside)] > EXTERIOR_CUTOFF
    _, labels = connected_components(adjacency, directed=False)
    return int(np.bincount(labels).max())


def observe(model, fit, fluid, addresses, founders, length_um):
    n = len(addresses)
    exterior = fit["walls"][:n]
    inside = exterior <= EXTERIOR_CUTOFF
    outer = ~inside
    icm = model.icm(n)
    original = np.asarray([a[:5] in founders for a in addresses])
    water = inventory(model, fluid)
    lead = water["dominant_body_id"]
    pressure = None
    exposed_cavity_area = None
    if lead is not None:
        lead_index = model.body_ids.index(lead)
        pressure = float(model.body_pressure()[lead_index])
        exposed_cavity_area = float(model.full_fit["walls"][n:].sum() * length_um**2)
    geometry = dict(
        **water, pressure_pa=pressure,
        exposed_cavity_area_um2=exposed_cavity_area,
        thickness_median_um=float(np.median(
            fit["volumes"][:n][outer] / exterior[outer]) * length_um) if outer.any() else None,
        largest_inside=fresh.largest_inside(fit),
        largest_inside_icm=covered_group(fit, icm),
        largest_inside_original=covered_group(fit, original),
        original_inside=int(np.count_nonzero(original & inside)))
    return dict(addresses=list(addresses), outside_area=(exterior * length_um**2).tolist(),
                icm=icm.tolist(), geometry=geometry)


def write_checkpoint(path, model, loop, frames, cuts, initial, source_sha):
    allocator = copy(model.allocator)
    allocator.active = allocator.age = None
    fields = {key: value for key, value in vars(model).items()
              if key not in ("signal", "hydraulics")}
    fields.update(allocator=allocator, progress=None)
    tmp = path.with_suffix(".tmp")
    with gzip.open(tmp, "wb", compresslevel=1) as handle:
        pickle.dump((fields, loop, frames, cuts, initial, source_sha), handle, protocol=5)
    tmp.replace(path)


def run_arm(out, previous, registration, seed, dt, arm, device, smoke=False):
    folder = run_dir(out, seed, dt, arm)
    folder.mkdir()
    status = folder / "status.json"
    config = dict(seed=seed, dt=dt, arm=arm, device=device, end=START+.25 if smoke else END)
    fresh.save(status, dict(state="running", **config))
    began = time.monotonic()
    try:
        registered = registration["checkpoint"][str(seed)]
        founders = set(registered["founders"])
        source = source_checkpoint(previous, seed)
        source_sha = fresh.digest(source)
        if source_sha != registered["sha256"]:
            raise ValueError("64-cell checkpoint differs from registration")
        fork_sha = None
        if arm == "hold350" and not smoke:
            fork = run_dir(out, seed, dt, "fill") / "common-t22.pkl.gz"
            fork_sha = fresh.digest(fork)
            with gzip.open(fork, "rb") as handle:
                fields, loop, frames, cuts, initial, origin = pickle.load(handle)
            if origin != source_sha or loop["t"] != FORK or fields["p"].dt != dt:
                raise ValueError("Intermediate restart differs from the matched full-fill branch")
        else:
            with gzip.open(source, "rb") as handle:
                fields, loop, *_ = pickle.load(handle)
            if loop["t"] != START or len(loop["addresses"]) != 64:
                raise ValueError("Expected the first 64-cell state")
            frames, cuts, initial = [], [], None
        end = config["end"]
        model = fresh.build(seed, device, end, folder / "progress.json")
        original_params = replace(fields["p"], dt=fresh.DT, end=end, gradient_device=device)
        if original_params != model.p or tuple(loop["clock"]) != ("BDF", 1e-9, 1e-11):
            raise ValueError("Continuation has changed a parameter other than the mechanical step")
        params, progress = replace(model.p, dt=dt), model.progress
        vars(model).update(fields)
        model.p, model.progress = params, progress
        model.small = params.dt * params.hydraulic_fraction
        model.began, model.last_note = time.monotonic(), 0.
        model.allocator.active = lambda: model.angle_switched
        model.allocator.age = lambda: model.net.age if model.net is not None else model.lens_age
        length_um = params.length_um_per_unit(loop["dry_volume"]) / pb.R0
        prefix_count = len(loop["snapshots"])
        if initial is None:
            initial = observe(model, loop["fit"], loop["fluids"], loop["addresses"], founders, length_um)
            frames.append(dict(initial, t=START, labels=loop["snapshots"][-1]["labels"]))
        target = None
        if arm == "hold199":
            target = initial["geometry"]["dominant_body_pl"]
        if arm == "hold350":
            target = MID_TARGET if not smoke else initial["geometry"]["water_pl"] + .1
            if inventory(model, loop["fluids"])["water_pl"] >= target:
                raise ValueError("The shared prefix already exceeds the intermediate hold")
        trace, observed = [], []
        hold_start = None
        native_signal, native_step = model.signal, model.hydraulics
        start_timestamp = loop["t"]
        last_record = began

        def signal(sites, fit, vols, graph, unit, fluids):
            nonlocal last_record
            now = time.monotonic()
            if not smoke and now-last_record >= 45.:
                saved = [*frames, *as_frames(model.snapshots[prefix_count:])]
                saved_cuts = [row for row in cuts if row["t"] < saved[-1]["t"]]
                fresh.save(folder / "partial.json", dict(
                    **config, founders=sorted(founders), frames=saved, cut_geometry=saved_cuts,
                    native_outside_area_um2=EXTERIOR_CUTOFF * length_um**2, wall=now-began))
                last_record = now
            value = native_signal(sites, fit, vols, graph, unit, fluids)
            observed.append(observe(model, fit, fluids, model.addr, founders, length_um))
            return value

        def record_cut(t, addresses, fit):
            cuts.append(dict(t=t, addresses=list(addresses),
                             outside_area=(fit["walls"][:len(addresses)] * length_um**2).tolist()))

        def hydraulic_step(t, normals, offsets, graph, fluid, stress, supply, load, rho, seal, step_dt):
            nonlocal hold_start
            args = (t, normals, offsets, graph, fluid, stress, supply, load, rho, seal, step_dt)
            if target is None:
                return native_step(*args)
            before = inventory(model, fluid)["water_pl"]
            native_supply = model.pump_capacity()
            if native_supply is None:
                raise ValueError("Volume hold needs the registered finite pump capacity")
            remaining = target - before
            if hold_start is None and remaining <= CAP_EPS:
                hold_start = t
            limit = 0. if hold_start is not None else remaining*1000. / (step_dt*model.clock)
            with patch.object(model, "pump_capacity", lambda: lambda seconds: min(native_supply(seconds), limit)):
                result = native_step(*args)
            trace.append(dict(t=t+step_dt, **inventory(model, result[0])))
            return result

        def as_frames(snapshots):
            rows = []
            for shape, snap in zip(observed, snapshots, strict=True):
                if shape["addresses"] != snap["addresses"]:
                    raise ValueError("Area measurements lost alignment with saved cell addresses")
                rows.append(dict(shape, t=snap["t"], labels=snap["labels"], crossing=snap["crossing"]))
            return rows

        def capture(current):
            prefix = [*frames, *as_frames(current["snapshots"][prefix_count:])]
            write_checkpoint(folder / "common-t22.pkl.gz", model, current, prefix, cuts, initial, source_sha)
            print(f"{seed} {dt:g} matched full-fill prefix saved at {FORK:g}", flush=True)

        hook = (FORK, capture) if arm == "fill" and not smoke else None
        with patch.object(model, "signal", signal), patch.object(model, "hydraulics", hydraulic_step):
            result = model.run(restart=loop, capture=hook, after_division=record_cut)
        frames.extend(as_frames(result["snapshots"][prefix_count:]))
        ledger = result["lens_ledger_pl"]
        throughput = abs(ledger["influx"]) + abs(ledger["efflux"])
        qualified = (frames[-1]["t"] == end and not result["lens_status"]
                     and result["envelope_vol_error"] < 1e-9 and result["max_ligand_error"] < 1e-7
                     and ledger["residual_abs"] <= 1e-5*throughput + 1e-9)
        if not smoke:
            qualified &= (next(f["t"] for f in frames if len(f["addresses"]) == 128) == LAST_CUT + dt
                          and len(frames[-1]["addresses"]) == 128)
        hold = None
        if target is not None:
            readings = [row for row in trace if hold_start is not None and row["t"] > hold_start]
            readings += [f["geometry"] for f in frames if hold_start is not None and f["t"] >= hold_start]
            error = max((max(abs(r["dominant_body_pl"]-target), abs(r["water_pl"]-target))
                         for r in readings), default=None)
            steady_body = bool(readings) and all(
                r["dominant_body_id"] == initial["geometry"]["dominant_body_id"] for r in readings)
            hold = dict(target_pl=target, start_t=hold_start, max_drift_pl=error, same_body=steady_body,
                        qualified=steady_body and error <= TOLERANCE)
            qualified &= bool(hold["qualified"])
        wall = time.monotonic() - began
        fresh.save(folder / "result.json", dict(
            **config, qualified=bool(qualified), start=start_timestamp, founders=sorted(founders),
            protocol_sha256=registration["protocol_sha256"], source_sha256=source_sha, fork_sha256=fork_sha,
            hold=hold, water_trace=trace, frames=frames, cut_geometry=cuts, wall=wall,
            native_outside_area_um2=EXTERIOR_CUTOFF * length_um**2,
            water_ledger=ledger, geometry_error=result["envelope_vol_error"],
            hydraulic_status=result["lens_status"], ligand_error=result["max_ligand_error"]))
        fresh.save(status, dict(state="completed" if qualified else "unqualified", **config, hold=hold, wall=wall))
        if not qualified:
            raise RuntimeError("Continuation failed its numerical or fixed-volume check")
        print(f"{seed} {dt:g} {arm}: qualified, {wall:.1f}s", flush=True)
    except Exception as exc:
        fresh.save(folder / "failure.json", dict(error=repr(exc), traceback=traceback.format_exc()))
        if not (folder / "result.json").exists():
            fresh.save(status, dict(state="failed", **config, error=repr(exc)))
        raise


def main():
    import torch

    torch.set_num_threads(1)
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("frozen", "previous", "out", "protocol"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    parser.add_argument("--mode", choices=("register", *ARMS), required=True)
    parser.add_argument("--seed", type=int, choices=fresh.SEEDS)
    parser.add_argument("--dt", type=float, choices=STEPS, default=STEPS[0])
    parser.add_argument("--device", default="cuda:0")
    parser.add_argument("--smoke", action="store_true")
    args = parser.parse_args()
    frozen = fresh.verify(args.frozen)
    if args.mode == "register":
        args.out.mkdir(parents=True, exist_ok=True)
        register(args.out, frozen, args.previous, args.protocol)
        return
    registration = json.loads((args.out / "registration.json").read_text())
    if (registration["adapter_sha256"] != fresh.digest(Path(__file__))
            or registration["protocol_sha256"] != fresh.digest(args.protocol)
            or registration["scorer_sha256"] != fresh.digest(SCORER)
            or registration["source_manifest_sha256"] != frozen["source_manifest_sha256"]):
        raise ValueError("Runner, protocol or pinned source differs from registration")
    run_arm(args.out, args.previous, registration, args.seed, args.dt, args.mode, args.device, args.smoke)


if __name__ == "__main__":
    main()
