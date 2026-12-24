"""Run the frozen 3D model after a four-of-eight virtual size reduction."""

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import replace
from hashlib import sha256
import multiprocessing as mp
from pathlib import Path
import time
import traceback
from unittest.mock import patch

import numpy as np

from benchmarks import cavity_geometry_coverage_null as null, coupled_lead_confirmation as lead
from benchmarks import coupled_lead_cavity_icm as cavity, late_fgf4_half_dose as late
from benchmarks.cavity_growth_rescue import save
from benchmarks.stage_response import late_meki_contest_full as native
from benchmarks.stage_response.benchmark import digest, read, write_new
from embryo import live_cavity as lc

OUT = lead.BENCH / "frozen-lead-size-v1"
PROTOCOL = lead.ROOT / "docs/frozen_lead_size_protocol.md"
SPLIT = 4.5625
AGES = (22., 24., late.END)


def subset(seed):
    """Choose one daughter per four-cell mother before any outcome is read."""
    return tuple(mother + str(sha256(f"size-v1|{seed}|{mother}".encode()).digest()[0] % 2)
                 for mother in ("00", "01", "10", "11"))


def scaled_envelope(native_envelope, scale):
    def envelope(strain, water):
        normals, offsets, affine = native_envelope(strain, water)
        return normals, scale * offsets, scale * affine
    return envelope


def reduce(model, loop, roots):
    """Preserve surviving-cell inventories and resize the dry mechanical domain."""
    addresses = loop["addresses"]
    if (len(addresses) != 8 or set(addresses) != {f"{i:03b}" for i in range(8)}
            or len(roots) != 4 or loop["graph"] is not None or loop["fluids"] is not None
            or model.nb or model.pending_ligand):
        raise ValueError("Size reduction requires an eight-cell state without extracellular pockets")
    keep = np.array([address in roots for address in addresses])
    fit_before = loop["fit"]
    dry_before = loop["dry_volume"]
    physical_scale = model.p.length_um_per_unit(dry_before)
    removed_ligand = float(loop["amounts"][~keep, 2].sum())
    reference_ligand = loop["initial_ligand"] + float(loop["reaction"] @ [1, -1, -1])
    if abs(loop["amounts"][:, 2].sum() - reference_ligand) > lead.T["ligand"]:
        raise ValueError("The parent state fails its ligand ledger before reduction")

    for key in ("sites", "vols", "rates", "amounts", "pol"):
        loop[key] = loop[key][keep].copy()
    loop["addresses"] = model.addr = [address for address in addresses if address in roots]
    dry_volume = dry_before * float(loop["vols"].sum() / lc.ref.V_CELLS_TOT)
    scale = float(np.cbrt(dry_volume / dry_before))
    envelope = scaled_envelope(lc.envelope, scale)
    loop["normals"], loop["offsets"], loop["affine"] = envelope(loop["strain"], 0.)
    loop["sites"] -= np.average(loop["sites"], axis=0, weights=loop["vols"])
    loop["sites"] *= scale
    loop["fit"] = lc.solve_geometry(loop["sites"], loop["vols"], loop["normals"], loop["offsets"])
    np.testing.assert_allclose(loop["fit"]["v_env"], dry_volume, rtol=1e-10)
    np.testing.assert_allclose(loop["fit"]["volumes"], fit_before["volumes"][keep], rtol=1e-8)
    model.p = replace(model.p, dry_radius_um=model.p.dry_radius_um * scale)
    model.water, model.water_pl, model.laplace = model.p.water_um3, model.p.water_pl, model.p.laplace_pa
    np.testing.assert_allclose(model.p.length_um_per_unit(dry_volume), physical_scale, rtol=1e-12)

    # Close the original ligand ledger with a removal entry, then open the branch ledger.
    loop["dry_volume"], loop["unit"] = dry_volume, dry_volume * lc.VUNIT_FRACTION
    loop["initial_ligand"] = float(loop["amounts"][:, 2].sum())
    loop["reaction"] = np.zeros(3)
    rates, vols = loop["rates"], loop["vols"]
    model.full_fit = None
    model.grn_addresses = model.addr
    model.cell_vols = vols
    model.dry = dry_volume
    model.cell_rho = model.cell_rho[keep]
    for name in ("layer", "pol_cap", "commit"):
        states = getattr(model, name)
        setattr(model, name, {key: states[key] for key in model.addr})
    conductance, cap = lc.signal_network(loop["sites"], loop["fit"], vols, None, loop["unit"], None)
    loop["net"] = lc.kinetics(vols, rates, conductance, cap)
    intervention = dict(t=loop["t"], retained=sorted(roots), removed=sorted(set(addresses) - set(roots)),
                        retained_dry_fraction=scale**3, dry_radius_um=model.p.dry_radius_um,
                        cell_volumes=loop["fit"]["volumes"].tolist(),
                        grn_capacity_volumes=vols.tolist(), retained_amounts=loop["amounts"].tolist(),
                        removed_ligand=removed_ligand, prior_envelope_volume=fit_before["v_env"],
                        fit_error=loop["fit"]["rel_vol_err"])
    return envelope, intervention


def continue_half(seed, device, progress, end=late.END):
    model = native.build(seed, late.STEP, end, device, progress)
    loop = {}

    def capture(state):
        loop.update(state)
        raise native.ReachedPrefix

    try:
        model.run(capture=(SPLIT, capture))
    except native.ReachedPrefix:
        pass
    if not loop:
        raise ValueError("The shared eight-cell prefix did not reach the split")

    roots = subset(seed)
    envelope, intervention = reduce(model, loop, roots)
    native_schedule = lc.division_schedule

    def filtered_schedule(seed, extra_rounds=0):
        plan, schedule = native_schedule(seed, extra_rounds)
        kept = {}
        for t, (wave, mothers) in schedule.items():
            batch = [mother for mother in mothers if mother.startswith(roots)]
            if t >= SPLIT and batch:
                kept[t] = (wave, batch)
        return plan, kept

    expected = list(filtered_schedule(seed, model.p.extra_division_rounds)[1].items())
    with patch.object(lc, "envelope", envelope), patch.object(lc, "division_schedule", filtered_schedule), \
            patch.object(lc.ref, "V_CELLS_TOT", float(loop["vols"].sum())):
        result = model.run(restart=loop)
    performed = [row for row in result["division"] if row["t"] >= SPLIT]
    counts = np.cumsum([4, *(len(batch) for when, (_, batch) in expected if when < end)])[1:]
    if performed != [dict(t=when, cells=int(n)) for (when, _), n in zip(
            (item for item in expected if item[0] < end), counts, strict=True)]:
        raise ValueError("The reduced embryo lost the native clocks of retained lineages")
    if not all(address.startswith(roots) for address in result["snapshots"][-1]["addresses"]):
        raise ValueError("Removed lineages reappeared")
    return model, result, intervention


def row_at(model, index):
    snapshot = model.snapshots[index]
    if model.x_geo[index]["ctr"] is not None:
        return cavity.record_row(model, index, None)
    trace = model.layer_trace[index]
    classes = cavity.layer.classes(trace["u"], trace["v"])
    return dict(t=snapshot["t"], n=snapshot["n"], addresses=snapshot["addresses"],
                labels=snapshot["labels"], cls="".join("TUI"[1-int(c)] for c in classes),
                inner="".join("1" if x else "0" for x in snapshot["inner"]),
                cav_face=[0.] * snapshot["n"], water_pl=float(snapshot["water"] * model.water_pl),
                body_volume_pl=None, crossing=int(snapshot["crossing"]))


def register(root):
    source = late.OUT
    verified = null.run(source)
    references = {seed: dict(path=row["control_path"], sha256=row["control_sha256"],
                             backend=read(row["control_path"])["backend"])
                  for seed, row in verified["histories"].items()}
    files = [Path(__file__), PROTOCOL, Path(null.__file__), Path(__file__).with_name("frozen_lead_size_score.py")]
    pins = {**late.sources()["pins"], **{str(path): digest(path) for path in files}}
    plan = dict(study=OUT.name, model="frozen coupled lead k2/layer_combo", seeds=list(lead.SEEDS), dt=late.STEP,
                end=late.END, ages=list(AGES), split=SPLIT, coverage_null_drop=1-null.COVERAGE_RATIO,
                stability_margin=0.05, coverage_margin=0.05, pins=pins, control=references,
                subsets={str(seed): list(subset(seed)) for seed in lead.SEEDS})
    path = root / "registration.json"
    write_new(path, plan)
    registered = digest(path)
    for seed, ref in references.items():
        archived = read(ref["path"])
        record = dict(seed=int(seed), arm="control", dt=late.STEP, reached=late.END, checks=archived["checks"],
                      rows=[row for row in archived["rows"] if row["t"] in AGES],
                      registration_sha256=registered, backend=archived["backend"], source=ref)
        write_new(root / "runs" / seed / "control.json", record)


def worker(root, seed, device):
    import torch

    torch.set_num_threads(1)
    path = root / "registration.json"
    reg = read(path)
    registered = digest(path)
    if seed not in reg["seeds"] or any(digest(name) != sha for name, sha in reg["pins"].items()):
        raise ValueError("The frozen configuration differs from registration")
    folder = root / "runs" / str(seed)
    record, progress, failure = (folder / key for key in ("half.json", "half.progress", "half.failure.json"))
    if record.exists():
        if read(record)["registration_sha256"] != registered:
            raise ValueError("Existing evidence has a different registration")
        return
    started = time.monotonic()
    print(f"Starting history {seed} 4-of-8 on {device}", flush=True)
    try:
        backend = str(torch.cuda.get_device_properties(device).uuid)
        if backend != reg["control"][str(seed)]["backend"]:
            raise ValueError("The reduced branch requires the GPU of its paired control")
        model, result, intervention = continue_half(seed, device, progress)
        checks = dict(ligand_residual=result["max_ligand_error"],
                      water_residual_pl=result["lens_ledger_pl"]["residual"],
                      cavity_flags=result["lens_status"], crossings=result["max_crossing"],
                      envelope_vol_error=result["envelope_vol_error"], reciprocity=result["reciprocity"])
        snapshots = result["snapshots"]
        if snapshots[-1]["t"] != late.END or snapshots[-1]["n"] != 64:
            raise ValueError("The reduced branch did not reach the registered endpoint")
        rows = [row_at(model, index) for index, snapshot in enumerate(snapshots) if snapshot["t"] in AGES]
        if [row["t"] for row in rows] != list(AGES):
            raise ValueError("The required age-matched scoring frames are incomplete")
        save(record, dict(seed=seed, arm="half", dt=late.STEP, reached=late.END, checks=checks, rows=rows,
                          intervention=intervention, division=result["division"], unequal_divisions=model.x_part,
                          registration_sha256=registered, backend=backend, wall_seconds=time.monotonic()-started))
        print(f"Finished history {seed} 4-of-8 at t={late.END}: {checks}", flush=True)
    except Exception:
        save(failure, dict(registration_sha256=registered, error=traceback.format_exc()))
        raise


def device_queue(root, seeds, device):
    """Keep exactly one worker on each GPU and continue after a branch fails."""
    errors = {}
    for seed in seeds:
        try:
            worker(root, seed, device)
        except Exception as error:
            errors[seed] = str(error)
            print(f"History {seed} failed: {error}", flush=True)
    return errors


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("register", "run"))
    parser.add_argument("--root", type=Path, default=OUT)
    parser.add_argument("--seeds", nargs="+", type=int, choices=lead.SEEDS, default=lead.SEEDS)
    args = parser.parse_args()
    if args.mode == "register":
        register(args.root)
        return

    import torch
    from benchmarks.frozen_lead_size_score import score

    reg = read(args.root / "registration.json")
    visible = {str(torch.cuda.get_device_properties(i).uuid): f"cuda:{i}" for i in range(torch.cuda.device_count())}
    queues = {}
    for seed in sorted(set(args.seeds)):
        backend = reg["control"][str(seed)]["backend"]
        if backend not in visible:
            raise ValueError(f"Paired GPU {backend} for history {seed} is unavailable")
        queues.setdefault(visible[backend], []).append(seed)
    errors = {}
    with ProcessPoolExecutor(max_workers=len(queues), mp_context=mp.get_context("spawn")) as pool:
        jobs = [pool.submit(device_queue, args.root, seeds, device) for device, seeds in queues.items()]
        for job in as_completed(jobs):
            errors.update(job.result())
    save(args.root / "summary.json", score(args.root))
    if errors:
        raise SystemExit(f"Failed histories: {errors}")


if __name__ == "__main__":
    main()
