"""Compare smaller growth updates with faster relaxation at full filling."""

import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import time
import traceback
from unittest.mock import patch

import numpy as np

from benchmarks import early_clock_division as early
from benchmarks import early_clock_lineage as paired
from benchmarks import inner_expulsion_pilot as records
from embryo import live_cavity as lc, pocket_body as pb

OUT = early.BENCH / "inner-retention-growth-relax-v1"
DT, END = .125, 27.
ARMS = ("growth2", "relax2")
PROTOCOL = early.ROOT / "docs/inner_retention_growth_relax_protocol.md"


class MechanicsCavity(paired.LineageCavity):
    """Change the mechanical update beneath the layer and division callbacks."""

    def __init__(self, *args, arm, progress, trace, **kwargs):
        super().__init__(*args, **kwargs)
        self.arm, self.progress, self.trace = arm, progress, trace
        self.last_progress = 0.
        self.water_in = None
        self.audit_counts = Counter()
        self.midbody_exterior = 0.
        self.crossings = []
        self.active_relaxation = False

    def hydraulics(self, t, normals, offsets, g, fluid, stress, supply, load, rho, seal, dt):
        if self.arm == "growth2":
            self.water_in = (fluid.copy(), tuple(self.body_ids), self.body_water.copy())
        out = super().hydraulics(t, normals, offsets, g, fluid, stress, supply, load, rho, seal, dt)
        if out[4]:
            self.crossings.append(dict(t=float(t), end_t=float(t + dt), count=int(out[4])))
        return out

    def growth_move(self, native, sites, volume, fit, affine, strain, graph, fluid, rho, pol, dt, dry):
        old_fluid, ids, old_body = self.water_in
        if ids != tuple(self.body_ids):
            # Hydraulics can remove a compartment and prune its fitted weights.
            # Use the native update through that roster change.
            self.audit_counts["unsplit_body_closure"] += 1
            return native(self, sites, volume, fit, affine, strain, graph, fluid, rho, pol, dt, dry)
        final_body, cache = self.body_water, self.cached_free
        midfluid = .5 * (old_fluid + fluid)
        self.body_water = .5 * (old_body + final_body)
        self.cached_free = midfluid[:, 0]
        half_dt = .5 * dt
        try:
            mid_sites, mid_fit, _, mid_affine = native(
                self, sites, volume, fit, affine, strain, graph, midfluid, rho, pol, half_dt, dry)
            if self.nb:
                self.midbody_exterior = max(self.midbody_exterior, float(self.full_fit["walls"][len(sites):].max()))
        finally:
            self.body_water, self.cached_free = final_body, cache
        self.audit_counts["split_steps"] += 1
        return native(self, mid_sites, volume, mid_fit, mid_affine, strain, graph, fluid, rho, pol, half_dt, dry)

    def modified_move(self, native, sites, volume, fit, affine, strain, graph, fluid, rho, pol, dt, dry):
        wet = (fluid is not None and bool(np.any(fluid[:, 0] > 0.))) or bool(self.nb)
        incoming_wet = self.water_in is not None and (
            np.any(self.water_in[0][:, 0] > 0.) or bool(self.water_in[1]))
        if self.arm == "growth2" and (wet or incoming_wet):
            return self.growth_move(native, sites, volume, fit, affine, strain, graph, fluid, rho, pol, dt, dry)
        self.active_relaxation = self.arm == "relax2" and wet
        try:
            return native(self, sites, volume, fit, affine, strain, graph, fluid, rho, pol, dt, dry)
        finally:
            self.active_relaxation = False

    def repeat(self, native, sites, fit, *args, **kwargs):
        moved_sites, moved_fit, metric = native(sites, fit, *args, **kwargs)
        if self.active_relaxation:
            self.audit_counts["extra_relax_attempts"] += 1
            last_sites, last_fit, extra = native(moved_sites, moved_fit, *args, **kwargs)
            self.audit_counts["extra_relax_moved"] += int(np.any(last_sites != moved_sites))
            return last_sites, last_fit, metric + extra
        return moved_sites, moved_fit, metric

    def execute(self):
        move = pb.BodyCavity.move
        relax_lens, relax_body = lc.ref.relax_step_guarded, pb.relax_enclosed

        def body_move(instance, *args, **kwargs):
            if instance is not self:
                raise RuntimeError("A mechanics assay process must carry one embryo")
            return self.modified_move(move, *args, **kwargs)

        def lens_descent(*args, **kwargs):
            return self.repeat(relax_lens, *args, **kwargs)

        def body_descent(*args, **kwargs):
            return self.repeat(relax_body, *args, **kwargs)

        with (patch.object(pb.BodyCavity, "move", body_move),
              patch.object(lc.ref, "relax_step_guarded", lens_descent),
              patch.object(pb, "relax_enclosed", body_descent)):
            return self.run()

    def grn_step(self, vols, rates, g, capacity, amounts, reaction, t, dt, clock):
        if self.snapshots:
            self.trace.write(json.dumps(self.history_row(self.snapshots[-1]), allow_nan=False) + "\n")
            self.trace.flush()
        return super().grn_step(vols, rates, g, capacity, amounts, reaction, t, dt, clock)

    def history_row(self, row):
        return dict(t=row["t"], addresses=row["addresses"], inner="".join("1" if x else "0" for x in row["inner"]),
                    labels=row["labels"], water_pl=float(row["water"] * self.water_pl),
                    share=row["share"], crossing=row["crossing"])


def reference_path(seed):
    return paired.OUT / f"{records.run_name(seed, DT, 'full')}.json"


def pins():
    files = (Path(__file__).resolve(), PROTOCOL, *(Path(m.__file__).resolve() for m in
             (lc, pb, early, early.irv, early.tl, early.od, early.pi, early.ref, early.rm, early.pc, paired)),
             *(reference_path(seed) for seed in paired.SEEDS))
    return {str(path): sha256(path.read_bytes()).hexdigest() for path in files}


def reference_agreement(rows, reference, activate):
    old = {r["t"]: r for r in reference["history"]}
    same_divisions = len(rows) == len(old) and all(
        r["t"] in old and r["addresses"] == old[r["t"]]["addresses"] for r in rows)
    until_water = [r for r in rows if r["t"] <= activate]
    same_dry = len(until_water) == sum(t <= activate for t in old) and all(
        r["t"] in old and all(r[k] == old[r["t"]][k] for k in ("addresses", "inner", "labels", "crossing"))
        and abs(r["water_pl"] - old[r["t"]]["water_pl"]) < 1e-8 for r in until_water)
    return dict(same_division_schedule=same_divisions, same_dry_prefix=same_dry,
                dry_frames=len(until_water))


def run(seed, arm, device, out):
    import torch

    torch.set_num_threads(1)
    registration = json.loads((out / "registration.json").read_text())
    if registration["pins"] != pins():
        raise RuntimeError("Registered mechanics assay inputs changed")
    name = records.run_name(seed, DT, arm)
    file = out / f"{name}.json"
    progress = file.with_suffix(".progress.json")
    if file.exists():
        raise FileExistsError(file)
    cfg = dict(early.SETTINGS, extra_division_rounds=1)
    params = early.rm.params(seed, dt=DT, end=END, gradient_device=device, **cfg)
    ch = early.CH
    reference = json.loads(reference_path(seed).read_text())
    started = time.monotonic()
    data = dict(seed=seed, dt=DT, arm=arm, planned_end=END, device=torch.cuda.get_device_name(device),
                params=vars(params), control_source=str(reference_path(seed)), rate=1.)
    records.write(progress, dict(t=0., n=1, water_pl=0., inner=0))
    print(f"{name} started on {data['device']}", flush=True)
    result = None
    with file.with_suffix(".history.jsonl").open("x") as trace:
        model = MechanicsCavity(params, beta=ch["beta"], inherit=ch["inherit"], k=ch["k"], rate=1.,
                                progress=progress, trace=trace, arm=arm)
        try:
            result = model.execute()
        except Exception:
            data["error"] = traceback.format_exc()
        rows = [model.history_row(row) for row in getattr(model, "snapshots", ())]
        if rows:
            trace.write(json.dumps(rows[-1], allow_nan=False) + "\n")
    reached = rows[-1]["t"] if rows else None
    gate = reference_agreement(rows, reference, params.activate)
    clean = False
    if result is not None:
        ledger = result["lens_ledger_pl"]
        clean = (reached == END and not result["lens_status"] and len(rows[-1]["addresses"]) == 128
                 and ledger["residual_abs"] <= 1e-5 * (ledger["influx"] - ledger["efflux"]) + 1e-9
                 and result["envelope_vol_error"] < 1e-9 and result["max_ligand_error"] < 1e-7)
        data.update(ledger=ledger, status=result["lens_status"], envelope_vol_error=result["envelope_vol_error"],
                    surface_area_max=result["body_surface_area_max"], max_ligand_error=result["max_ligand_error"],
                    max_crossing=result["max_crossing"])
    enclosed = data.get("surface_area_max") == 0. and not any(row["crossing"] for row in rows)
    strict = enclosed and data.get("max_crossing") == 0 and model.midbody_exterior == 0.
    data.update(history=rows, reached=reached, clean_solver=clean, enclosed=enclosed,
                strict_lens_containment=strict, hydraulic_crossings=model.crossings,
                max_midpoint_body_exterior_area=model.midbody_exterior,
                audit_counts=dict(model.audit_counts), enclosure_nudges=model.surface_nudges,
                rejected_relax_steps=model.rejected_steps, reference_gate=gate, wall=time.monotonic() - started)
    records.write(file, data)
    records.write(progress, dict(t=reached, n=len(rows[-1]["addresses"]) if rows else None, done=True,
                                 clean_solver=clean, enclosed=enclosed, strict_lens_containment=strict,
                                 reference_gate=gate, audit_counts=model.audit_counts, error=data.get("error")))
    print(f"{name} reached {reached}, clean={clean}, enclosed={enclosed}, strict={strict}, match={gate}", flush=True)
    if "error" in data:
        raise RuntimeError(data["error"])
    if not clean or not all((gate["same_dry_prefix"], gate["same_division_schedule"])):
        raise RuntimeError(f"{name} failed numerical or matching checks")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("command", choices=("register", "run"))
    p.add_argument("--seed", type=int, choices=paired.SEEDS)
    p.add_argument("--arm", choices=ARMS)
    p.add_argument("--device", default="cuda:0")
    p.add_argument("--out", type=Path, default=OUT)
    args = p.parse_args()
    if args.command == "register":
        args.out.mkdir(parents=True, exist_ok=False)
        records.write(args.out / "registration.json", dict(seeds=paired.SEEDS, arms=ARMS, dt=DT, end=END,
                                                              rate=1., primary_pl=450., pins=pins()))
        return
    if args.seed is None or args.arm is None:
        p.error("run requires --seed and --arm")
    run(args.seed, args.arm, args.device, args.out)


if __name__ == "__main__":
    main()
