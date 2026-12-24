"""Separate hydraulic growth and relaxation just after the first wet cleavage."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
from unittest.mock import patch

import numpy as np

from benchmarks import mouse_blastocyst_cleavage_causality as cleavage
from benchmarks import mouse_blastocyst_cleavage_replay as replay
from benchmarks.inner_expulsion_pilot import write

OUT = replay.mbm.early.BENCH / "mouse-blastocyst-post-cleavage-growth-v1"
SEED = 1314
HOLD_END = 9.75
HOLD_TOL_PL = 1e-8


class StageObserver:
    """Measure the fits produced by the standard move without additional solves."""

    def __init__(self, model):
        self.model = model
        self.frames = []
        self.frame = None

    def read_fit(self, name, fit):
        n = len(self.frame["addresses"])
        walls = fit["walls"]
        if len(walls) != n + self.model.nb or self.model.nb != 1:
            raise ValueError("The cell and cavity geometry must stay aligned with the saved addresses")
        if name in self.frame["phases"]:
            raise ValueError(f"Duplicate phase {name}")
        self.frame["phases"][name] = dict(outer=walls[:n].tolist(), cavity_outer_max=float(walls[n:].max()))

    def move(self, native, sites, volume, fit, affine, strain, contact, fluid, rho, pol, dt, dry_volume):
        model = self.model
        t = model.snapshots[-1]["t"]
        if self.frame is not None and "post_regraph" not in self.frame["phases"]:
            raise ValueError("Previous geometry interval was not recorded through regraph")
        if model.nb != 1:
            raise ValueError("The replay requires one explicit cavity")
        scale = model.p.length_um_per_unit(dry_volume) / replay.mbm.pb.R0
        body = float(model.body_water.sum()) * model.water_pl
        free = float(fluid[:, 0].sum()) * model.water_pl
        self.frame = dict(t=t, end_t=round(t + dt, 8), addresses=list(model.addr), body_water_pl=body,
                          free_water_pl=free, water_pl=body + free, body_ids=list(model.body_ids),
                          area_to_um2=scale**2, phases={})
        self.frames.append(self.frame)
        self.read_fit("pre_growth", model.full_fit)
        nudge_start = model.surface_nudges
        solve, relax = model.solve_all, model.apical_relax

        def first_fit(*args, **kwargs):
            built = solve(*args, **kwargs)
            if built is not None and "post_growth" not in self.frame["phases"]:
                self.read_fit("post_growth", built)
            return built

        def guarded_relax(generators, geom, *args, **kwargs):
            self.read_fit("post_guard", geom)
            result = relax(generators, geom, *args, **kwargs)
            self.read_fit("post_relax", result[1])
            return result

        with patch.object(model, "solve_all", first_fit), patch.object(model, "apical_relax", guarded_relax):
            result = native(sites, volume, fit, affine, strain, contact, fluid, rho, pol, dt, dry_volume)
        self.frame["guard_nudges"] = model.surface_nudges - nudge_start
        proposed, accepted = model.relax_increments[-1]
        self.frame.update(relax_proposed=proposed, relax_accepted=accepted)
        return result

    def signal(self, native, *args, **kwargs):
        if self.model.addr != self.frame["addresses"]:
            raise ValueError("Cell addresses changed during regraph")
        self.read_fit("post_regraph", self.model.full_fit)
        return native(*args, **kwargs)


def simulate(dt, cut, hold, device, out, payload):
    arm = f"{cut}_{'hold' if hold else 'fill'}"
    model = replay.build(SEED, dt, device, out / f"{SEED}-{dt:g}-{arm}.progress.json")
    state = replay.restore(model, payload)
    observer = StageObserver(model)
    native_move, native_signal, hydraulics = model.move, model.signal, model.hydraulics
    first_lens = len(model.lens_events)

    def step(t, *args, **kwargs):
        if hold and replay.START <= t < HOLD_END:
            # The existing hydraulic solver reduces the pump head to balance
            # net membrane flux at zero. Keep all chemical state and flux laws.
            with patch.object(model, "pump_capacity", lambda: lambda seconds: 0.):
                return hydraulics(t, *args, **kwargs)
        return hydraulics(t, *args, **kwargs)

    birth_contacts = []
    with (patch.object(model, "move", lambda *a, **kw: observer.move(native_move, *a, **kw)),
          patch.object(model, "signal", lambda *a, **kw: observer.signal(native_signal, *a, **kw)),
          patch.object(model, "hydraulics", step), cleavage.instrument_division(model, cut, birth_contacts)):
        result = replay.simulate(model, dt, restart=state)
    rows = result["rows"]
    phases = ("pre_growth", "post_growth", "post_guard", "post_relax", "post_regraph")
    if any(frame["end_t"] != row["t"] or frame["addresses"] != row["addresses"]
           or tuple(frame["phases"]) != phases for frame, row in zip(observer.frames, rows[1:], strict=True)):
        raise ValueError("Incomplete or misaligned stage measurements")
    plateau = [row for row in rows if row["t"] <= HOLD_END]
    drift = max(abs(row["water_pl"] - rows[0]["water_pl"]) for row in plateau)
    held_frames = [frame for frame in observer.frames if frame["end_t"] <= HOLD_END]
    body_start = held_frames[0]["body_ids"]
    safe_hold = all(frame["body_ids"] == body_start and frame["free_water_pl"] <= HOLD_TOL_PL
                    and abs(frame["body_water_pl"] - rows[0]["water_pl"]) <= HOLD_TOL_PL for frame in held_frames)
    events = model.lens_events[first_lens:]
    return dict(result, stages=observer.frames, birth_contacts=birth_contacts, plateau_drift_pl=drift,
                hold_qualified=(drift <= HOLD_TOL_PL and safe_hold and not any(e["t"] <= HOLD_END for e in events)
                                if hold else None), new_lens_events=events)


def run(dt, device, out):
    import torch

    torch.set_num_threads(1)
    out.mkdir(parents=True, exist_ok=True)
    file = out / f"{SEED}-{dt:g}.json"
    if file.exists():
        raise FileExistsError(file)
    payload = (replay.OUT / f"{SEED}-t9.5.checkpoint.pkl").read_bytes()
    digest = sha256(payload).hexdigest()
    parent = json.loads((replay.OUT / f"{SEED}.json").read_text())
    suffix = "" if dt == replay.NATIVE else f"-dt{dt:g}"
    reference = json.loads((cleavage.OUT / f"{SEED}{suffix}.json").read_text())
    if not parent["restart_qualified"] or digest != parent["checkpoint_sha256"] or digest != reference["checkpoint_sha256"]:
        raise ValueError("This experiment requires the qualified wet checkpoint")
    arms, audits = {}, {}
    for cut in ("native", "local"):
        for hold in (False, True):
            arm = f"{cut}_{'hold' if hold else 'fill'}"
            print(f"{SEED} {dt:g} {arm}", flush=True)
            result = simulate(dt, cut, hold, device, out, payload)
            if not hold:
                audits[arm] = cleavage.audit_reference(result, reference["arms"][cut])
                if not audits[arm]["passes"]:
                    raise RuntimeError(f"{arm} failed the archived replay audit")
            arms[arm] = result
    write(file, dict(seed=SEED, dt=dt, hold_start=replay.START, hold_end=HOLD_END, endpoint=replay.END,
                     checkpoint_sha256=digest, arms=arms, fill_audits=audits))
    if any(not a["solver"] or a["max_cavity_exterior"] != 0. or a["pre_move_crossings"] or
           a["hold_qualified"] is False for a in arms.values()):
        raise RuntimeError("A saved arm failed its numerical or hold checks")
    print(f"{SEED} {dt:g} complete", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dt", type=float, choices=(replay.NATIVE, replay.FINE), required=True)
    parser.add_argument("--device", default="cuda:0")
    parser.add_argument("--out", type=Path, default=OUT)
    args = parser.parse_args()
    run(args.dt, args.device, args.out)
