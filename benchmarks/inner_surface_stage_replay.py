"""Observe exposure within the unchanged early-opening mechanics step."""

import argparse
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

OUT = early.BENCH / "inner-surface-stage-v1"
DT, END = .125, 27.
WATER_ATOL_PL = 1e-5
RATES = {"full": 1., "half": .5}


class StageCavity(early.DivisionCavity):
    """Copy geometry readouts at native boundaries without adding any refits."""

    def __init__(self, *args, progress, trace, **kwargs):
        super().__init__(*args, **kwargs)
        self.progress = progress
        self.trace = trace
        self.last_progress = 0.
        self.frames = []
        self.stages = {}
        self.in_move = False
        self.division_regraph_pending = False

    def measure(self, stage, fit, dry_volume, addresses=None):
        addresses = list(self.addr if addresses is None else addresses)
        n = len(addresses)
        walls = np.asarray(fit["walls"][:n], float)
        volumes = np.asarray(fit["volumes"][:n], float)
        if len(walls) != n or len(volumes) != n:
            raise ValueError("Geometry and address order are out of step")
        um = self.p.length_um_per_unit(dry_volume) / pb.R0
        inner = walls <= 1e-7
        # These are faces of explicitly fitted cavity compartments. The lens
        # phase does not expose a cell-to-fluid face in its power geometry.
        body_faces = fit["areas"][:n, n:]
        self.stages[stage] = dict(
            addresses=addresses, inside=inner.tolist(),
            outer_area_um2=(walls * um**2).tolist(),
            outer_thickness_um=[None if flag else float(v / a * um)
                                for flag, v, a in zip(inner, volumes, walls, strict=True)],
            body_contact_area_um2=(body_faces.sum(axis=1) * um**2).tolist(),
            fitted_bodies=body_faces.shape[1],
            water_pl=float((fit["v_env"] / dry_volume - 1.) / lc.VUNIT_FRACTION * self.water_pl),
        )

    def divide(self, plan, addresses, batch, sites, vols, amounts, rates, pol, fit, normals, offsets, fluids):
        if self.dry is not None:
            self.measure("baseline", self.full_fit if self.nb else fit, self.dry, addresses)
        out = super().divide(plan, addresses, batch, sites, vols, amounts, rates, pol, fit, normals, offsets, fluids)
        self.measure("after_cleavage", self.full_fit if self.nb else out[6], self.dry or fit["v_env"], out[0])
        self.division_regraph_pending = len(out[0]) >= 16
        return out

    def regraph(self, graph, fluids, sites, fit, bounds, addresses, dry_volume):
        out = super().regraph(graph, fluids, sites, fit, bounds, addresses, dry_volume)
        if self.division_regraph_pending:
            self.measure("after_cleavage_regraph", self.full_fit if self.nb else out[3], dry_volume, addresses)
            self.division_regraph_pending = False
        return out

    def move(self, sites, volume, fit, current_affine, strain, contact, fluid, rho, pol, dt, dry_volume):
        latest_fit = self.full_fit if self.nb else fit
        # A body that hydraulically closes is dropped from the upcoming fit.
        # Its old geometry can still hold a face until the first new refit.
        if not self.nb and self.frames and self.frames[-1]["stages"]["end_of_step"]["fitted_bodies"]:
            latest_fit = self.full_fit
        self.measure("before_growth", latest_fit, dry_volume)
        lens_water = 0. if fluid is None else float(fluid[:, 0].sum())
        self.stages["before_growth"]["target_water_pl"] = (lens_water + float(self.body_water.sum())) * self.water_pl
        self.in_move = True
        self.first_fit = None
        try:
            out = super().move(sites, volume, fit, current_affine, strain, contact, fluid, rho, pol, dt, dry_volume)
        finally:
            self.in_move = False
        if self.first_fit is None:
            raise RuntimeError("No first growth geometry was captured")
        self.measure("after_relaxation", self.full_fit if self.nb else out[1], dry_volume)
        self.first_fit = None
        return out

    def growth_fit(self, fit, dry_volume):
        if self.in_move and self.first_fit is None and fit is not None:
            self.first_fit = fit
            self.measure("after_growth_refit", fit, dry_volume)

    def solve_all(self, sites, lens_water, bounds, guess=None):
        fit = super().solve_all(sites, lens_water, bounds, guess)
        self.growth_fit(fit, self.dry)
        return fit

    def signal(self, sites, fit, vols, graph, unit, fluids):
        self.measure("end_of_step", self.full_fit if self.nb else fit, self.dry)
        return super().signal(sites, fit, vols, graph, unit, fluids)

    def grn_step(self, vols, rates, g, capacity, amounts, reaction, t, dt, clock):
        frame = dict(t=round(float(t), 8), end_t=round(float(t + dt), 8), stages=self.stages)
        self.frames.append(frame)
        self.trace.write(json.dumps(frame, allow_nan=False) + "\n")
        self.trace.flush()
        self.stages = {}
        if self.snapshots and time.monotonic() - self.last_progress >= 12.:
            row = self.snapshots[-1]
            records.write(self.progress, dict(t=row["t"], n=row["n"], water_pl=row["water"] * self.water_pl,
                                               inner=sum(row["inner"])))
            self.last_progress = time.monotonic()
        return super().grn_step(vols, rates, g, capacity, amounts, reaction, t, dt, clock)

    def replay(self):
        solve_lens = lc.solve_geometry
        relax_body = pb.relax_enclosed

        def observe_lens(*args, **kwargs):
            fit = solve_lens(*args, **kwargs)
            self.growth_fit(fit, self.dry)
            return fit

        def observe_guard(sites, geom, *args, **kwargs):
            if self.in_move and geom is not self.first_fit:
                self.measure("after_cavity_guard", geom, self.dry)
            return relax_body(sites, geom, *args, **kwargs)

        # The production path resolves these module functions at call time.
        # Each worker has one simulation process and calls each native function once.
        with patch.object(lc, "solve_geometry", observe_lens), patch.object(pb, "relax_enclosed", observe_guard):
            return self.run()


def archive_path(seed, arm):
    return paired.OUT / f"{records.run_name(seed, DT, arm)}.json"


def audit(frames, snapshots, archived, water_pl):
    by_time = {row["t"]: row for row in archived["history"]}
    differences = dict(instrument_inner=0, addresses=0, inner=0, labels=0, crossing=0)
    peak_water_error = 0.
    for frame, snapshot in zip(frames, snapshots, strict=True):
        stage = frame["stages"]["end_of_step"]
        t = frame["end_t"]
        if t != snapshot["t"] or stage["addresses"] != snapshot["addresses"]:
            raise ValueError(f"Instrument snapshot is misaligned at t={t}")
        old = by_time[t]
        differences["instrument_inner"] += stage["inside"] != snapshot["inner"]
        differences["addresses"] += snapshot["addresses"] != old["addresses"]
        differences["inner"] += "".join("1" if b else "0" for b in snapshot["inner"]) != old["inner"]
        differences["labels"] += snapshot["labels"] != old["labels"]
        differences["crossing"] += snapshot["crossing"] != old["crossing"]
        peak_water_error = max(peak_water_error, abs(snapshot["water"] * water_pl - old["water_pl"]))
    return dict(frames=len(frames), mismatch_frames=differences, peak_water_error_pl=peak_water_error,
                match=bool(frames and not any(differences.values()) and peak_water_error <= WATER_ATOL_PL))


def run(seed, arm, device, out, end=END):
    import torch

    torch.set_num_threads(1)
    name = records.run_name(seed, DT, arm)
    out.mkdir(parents=True, exist_ok=True)
    file = out / f"{name}.json"
    if file.exists():
        raise FileExistsError(file)
    reference = archive_path(seed, arm)
    raw = reference.read_bytes()
    archived = json.loads(raw)
    if not archived["clean_solver"] or not archived["enclosed"] or archived["reached"] < end:
        raise ValueError(f"Archived trajectory failed qualification: {reference}")
    cfg = dict(early.SETTINGS, extra_division_rounds=1)
    params = early.rm.params(seed, dt=DT, end=end, gradient_device=device, **cfg)
    ch = early.CH
    progress = file.with_suffix(".progress.json")
    started = time.monotonic()
    records.write(progress, dict(t=0., n=1, water_pl=0., inner=0))
    data = dict(seed=seed, dt=DT, arm=arm, planned_end=end, device=torch.cuda.get_device_name(device),
                archived_reference=str(reference), archived_sha256=sha256(raw).hexdigest(), params=vars(params),
                code_sha256={str(path): sha256(path.read_bytes()).hexdigest() for path in (
                    Path(__file__).resolve(), *(Path(m.__file__).resolve() for m in (early, early.irv, early.tl, lc, pb)))})
    print(f"{name} started on {data['device']}", flush=True)
    model = None
    try:
        with file.with_suffix(".frames.jsonl").open("x") as trace:
            model = StageCavity(params, beta=ch["beta"], inherit=ch["inherit"], k=ch["k"], rate=RATES[arm],
                                progress=progress, trace=trace)
            result = model.replay()
        match = audit(model.frames, result["snapshots"], archived, model.water_pl)
        ledger = result["lens_ledger_pl"]
        clean = (result["snapshots"][-1]["t"] == end and not result["lens_status"]
                 and ledger["residual_abs"] <= 1e-5 * (ledger["influx"] - ledger["efflux"]) + 1e-9
                 and result["envelope_vol_error"] < 1e-9 and result["max_ligand_error"] < 1e-7)
        enclosed = result["body_surface_area_max"] == 0. and not result["max_crossing"]
        data.update(audit=match, clean_solver=clean, enclosed=enclosed,
                    qualified=bool(match["match"] and clean and enclosed), ledger=ledger,
                    surface_area_max=result["body_surface_area_max"], max_crossing=result["max_crossing"],
                    lens_status=result["lens_status"], max_ligand_error=result["max_ligand_error"],
                    envelope_vol_error=result["envelope_vol_error"])
    except Exception:
        data.update(error=traceback.format_exc(), qualified=False)
    snapshots = getattr(model, "snapshots", [])
    data.update(frames=getattr(model, "frames", []), reached=snapshots[-1]["t"] if snapshots else None,
                seconds=time.monotonic() - started)
    records.write(file, data)
    records.write(progress, dict(t=data["reached"], done=True, qualified=data["qualified"],
                                        n=snapshots[-1]["n"] if snapshots else None,
                                        error=data.get("error")))
    print(f"{name} reached {data['reached']}, qualified={data['qualified']}", flush=True)
    if "error" in data:
        raise RuntimeError(data["error"])
    if not data["qualified"]:
        raise RuntimeError(f"{name} failed the saved-trajectory or solver audit")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--seed", type=int, choices=paired.SEEDS, required=True)
    p.add_argument("--arm", choices=RATES, required=True)
    p.add_argument("--device", default="cuda:0")
    p.add_argument("--out", type=Path, default=OUT)
    p.add_argument("--end", type=float, choices=(END, .5), default=END)
    args = p.parse_args()
    run(args.seed, args.arm, args.device, args.out, args.end)


if __name__ == "__main__":
    main()
