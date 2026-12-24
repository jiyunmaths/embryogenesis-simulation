"""Replay two frozen FGF4 inputs with and without commitment feedback."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import os
from pathlib import Path
import time
from unittest.mock import patch

import numpy as np
from scipy.integrate import solve_ivp
from scipy.sparse import eye, kron

from benchmarks import late_fgf4_half_dose as late, mouse_blastocyst_erk_exposure as exposure, mouse_blastocyst_mechanics as mechanics
from benchmarks.cavity_growth_rescue import save
from benchmarks.stage_response.benchmark import digest, read
from embryo import lens_hydraulics as lens, live_cavity as lc
from embryo.regulation import RegulatoryNetwork


OUT = late.half.BENCH / "late-fgf4-commitment-replay-v1"
PROTOCOL = late.half.ROOT / "docs/late_fgf4_commitment_replay_protocol.md"
VARIANTS = {"primary": ("linear", .5, "DOP853"), "radau": ("linear", .5, "Radau"),
            "right_hold": ("right_hold", .5, "DOP853"), "smaller_zero": ("linear", .485, "DOP853"),
            "larger_zero": ("linear", .515, "DOP853")}


def divided_markers(markers, old, new, indices, seed, strength, fraction, known):
    """Apply the original conservative amount transfer, written in concentration form."""
    start = markers[:, indices].copy()
    previous = set(old)
    for i, name in enumerate(new):
        if name in previous:
            continue
        mother, bit = name[:-1], name[-1]
        f = known.get(mother, fraction)
        raw = np.frombuffer(sha256(f"part|{seed}|{mother}".encode()).digest()[:32], dtype=np.uint64) / 2.**64
        z = np.asarray(np.clip(np.sqrt(-2. * np.log(np.maximum(raw[:2], 1e-300))) * np.cos(2. * np.pi * raw[2:]),
                               -2., 2.), dtype=float)
        added = strength * z * min(f, 1. - f)
        start[:, i] *= (1. + added / f) if bit == "0" else (1. - added / (1. - f))
    return start


def gain_offset(params, t):
    for start, stop, gain, offset in params.signal_treatment:
        if start <= t < stop:
            return gain, offset
    return 1., 0.


def validate_source(rows, params, indices):
    for left, right, parent in zip(rows[:-1], rows[1:], indices, strict=True):
        gain, offset = gain_offset(params, left["t"])
        m = np.asarray(left["commitment"])[parent]
        m *= np.where(np.isin(right["addresses"], left["addresses"]), 1., 1. - params.commit_dilution)
        np.testing.assert_allclose(right["effective_signal"], gain * np.asarray(right["raw_fgf4"]) + offset
                                   + params.commit_strength * m, atol=2e-12, rtol=0.)


def record(row, markers, memory):
    return dict(t=row["t"], addresses=row["addresses"], cls=row["cls"], labels=exposure.classify(markers).tolist(),
                ng=(markers.T / mechanics.UNIFORM_MARKERS).tolist(), commitment=memory.tolist())


def replay(rows, params, options, indices, first_fractions, *, enabled, interpolation, fraction, method):
    markers = np.asarray(rows[0]["ng"]).T * mechanics.UNIFORM_MARKERS[:, None]
    memory = np.asarray(rows[0]["commitment"])
    trajectory = [record(rows[0], markers, memory)]
    strength = params.commit_strength if enabled else 0.
    width, scale = options["clock_z"], options["clock"]
    kinetics, sparsity = {}, {}
    all_addresses = {a for row in rows for a in row["addresses"]}
    memory_times = {a: params.commit_time * np.exp(params.commit_spread * lens.seed_deviate(f"commit|{params.seed}", (a, "")))
                    for a in all_addresses}
    with patch.object(mechanics, "MATURATION_IMBALANCE", width):
        for left, right, parent in zip(rows[:-1], rows[1:], indices, strict=True):
            t0, t1 = left["t"], right["t"]
            dt = t1 - t0
            old, new = left["addresses"], right["addresses"]
            n = len(new)
            inherited = memory[parent] * np.where(np.isin(new, old), 1., 1. - params.commit_dilution)
            known = first_fractions if t0 == late.START else {}
            start = divided_markers(markers, old, new, parent, params.seed, options["part"], fraction, known)
            before = np.asarray(left["raw_fgf4"])[parent]
            after = np.asarray(right["raw_fgf4"])
            slope = (after - before) / dt
            gain, offset = gain_offset(params, t0)
            offset = offset + strength * inherited
            if n not in kinetics:
                kinetics[n] = RegulatoryNetwork(np.eye(n), alpha=lc.CFG["alpha"], K=lc.CFG["K"],
                                                tau_g=lc.CFG["tau_g"] * params.gene_time_scale, tau_f=lc.CFG["tau_f"])
                sparsity[n] = kron(np.ones((2, 2)), eye(n), format="csc")
            unit_volumes = np.ones(n)  # constant within an interval; equivalent in concentration coordinates

            def rhs(t, flat):
                raw = before + (t - t0) * slope if interpolation == "linear" else after
                value = kinetics[n].rhs(np.r_[flat, gain * raw + offset])[:2*n]
                speed, _, _ = mechanics.maturation_clock(flat, unit_volumes, scale)
                return value * np.tile(speed, 2)

            solver_options = {"jac_sparsity": sparsity[n]} if method == "Radau" else {}
            result = solve_ivp(rhs, (t0, t1), start.ravel(), t_eval=[t1], method=method, rtol=1e-10, atol=1e-12,
                               **solver_options)
            if not result.success or not np.all(np.isfinite(result.y)) or np.min(result.y) < -1e-10:
                raise ValueError(f"CPU replay failed in history {params.seed} at t={t0}: {result.message}")
            markers = result.y[:, -1].reshape(2, n)
            drive = markers[1]**4
            times = np.array([memory_times[a] for a in new])
            memory = inherited + (-np.expm1(-dt / times)) * (drive / (params.commit_threshold**4 + drive) - inherited)
            trajectory.append(record(right, markers, memory))
    return trajectory


def audit(expected, observed, roots):
    total = tagged = 0
    ng = memory = 0.
    for a, b in zip(expected, observed, strict=True):
        if (a["t"], a["addresses"]) != (b["t"], b["addresses"]):
            raise ValueError("Replay changed the recorded clock or lineages")
        changed = np.asarray(a["labels"]) != np.asarray(b["labels"])
        cells = [name.startswith(roots) for name in a["addresses"]]
        total += int(changed.sum())
        tagged += int(changed[cells].sum())
        x, y = (np.asarray(row["ng"])[cells] for row in (a, b))
        ng = max(ng, float(np.max(np.abs(x-y)/(1. + np.abs(x)))))
        am, bm = (np.asarray(row["commitment"])[cells] for row in (a, b))
        memory = max(memory, float(np.max(np.abs(am-bm))))
    return dict(all_label_differences=total, tagged_label_differences=tagged, max_tagged_scaled_marker_error=ng,
                max_tagged_commitment_error=memory)


def run_input(root, seed, input_arm, source, settings, registration, test_only=False):
    path = root / "runs" / str(seed) / f"{input_arm}.json"
    data = read(source)
    rows = data["rows"]
    model = late.native.build(seed, late.STEP, late.END, "cpu", None)
    ref = settings["references"][str(seed)]
    loop = late.native.restore(model, Path(ref["path"]), late.START, ref["sha256"])
    if model.p.commit_lock_nanog or model.o["part_from"] > rows[0]["n"] or model.o["clock_spread"]:
        raise ValueError("This replay requires the registered division and commitment configuration")
    params, options = model.p, model.o
    plan, schedule = lc.division_schedule(seed, params.extra_division_rounds)
    _, batch = schedule[late.START]
    if any(len(a) in model.rounds for a in batch):
        raise ValueError("First-cut reconstruction requires native cleavage orientation")
    sites = np.vstack((loop["sites"], model.body_sites)) if model.nb else loop["sites"]
    fit = model.full_fit if model.nb else loop["fit"]
    addresses, _, volumes, *_ = lc.split(plan, loop["addresses"], batch, sites, loop["vols"], loop["amounts"],
                                          loop["rates"], loop["pol"], fit, loop["normals"], loop["offsets"], params.cue)
    if addresses != rows[1]["addresses"] or loop["addresses"] != rows[0]["addresses"]:
        raise ValueError("Checkpoint cleavage does not reproduce the saved addresses")
    first_fractions = {a: float(volumes[addresses.index(a + "0")] / loop["vols"][loop["addresses"].index(a)]) for a in batch}
    roots = tuple(a for a, label, cls in zip(rows[0]["addresses"], rows[0]["labels"], rows[0]["cls"], strict=True)
                  if label == -1 and cls == "I")
    parents = [exposure.parent_indices(a["addresses"], b["addresses"]) for a,b in zip(rows[:-1], rows[1:], strict=True)]
    validate_source(rows, params, parents)
    if test_only:
        x = replay(rows, params, options, parents, first_fractions, enabled=True, interpolation="linear", fraction=.5,
                   method="DOP853")
        result = audit(rows, x, roots)
        if result["tagged_label_differences"]:
            raise ValueError(f"Preflight failed to reproduce established GATA6 labels: {result}")
        return result
    arms = {}
    for enabled in (True, False):
        entries = {}
        for name, (interpolation, fraction, method) in VARIANTS.items():
            variant = replay(rows, params, options, parents, first_fractions, enabled=enabled, interpolation=interpolation,
                             fraction=fraction, method=method)
            reference = variant if name == "primary" else primary
            if name == "primary":
                primary = variant
            entries[name] = dict(families=late.family_retention(variant, roots), endpoint=late.icm_counts(variant[-1]),
                                 primary_comparison=audit(reference, variant, roots))
            endpoint_g = [ng[1] for address, ng in zip(variant[-1]["addresses"], variant[-1]["ng"], strict=True)
                          if address.startswith(roots)]
            entries[name]["mean_tagged_endpoint_gata6_relative_to_uniform"] = float(np.mean(endpoint_g))
            if enabled:
                entries[name]["source_comparison"] = audit(rows, variant, roots)
        arms["commitment_on" if enabled else "commitment_off"] = entries
    qualifies = all(entry["source_comparison"]["tagged_label_differences"] == 0 for entry in arms["commitment_on"].values())
    for entries in arms.values():
        qualifies &= (entries["radau"]["primary_comparison"]["max_tagged_scaled_marker_error"] <= 1e-6
                      and entries["radau"]["primary_comparison"]["tagged_label_differences"] == 0
                      and all(entry["families"] == entries["primary"]["families"] for entry in entries.values()))
    result = dict(seed=seed, input_arm=input_arm, roots=list(roots), first_split_fractions=first_fractions,
                  qualified=qualifies, results=arms,
                  source_sha256=digest(source), registration_sha256=registration)
    path.parent.mkdir(parents=True, exist_ok=True)
    save(path, result)
    return result


def split_parents(parent):
    registration = read(parent / "registration.json")["inputs"]
    files = {(int(seed), arm): parent / "runs" / seed / f"{arm}.json" for seed in registration["references"] for arm in late.ARMS}
    return registration, files


def wait_for_parents(parent, files):
    summary = parent / "summary.json"

    def complete():
        return (all(path.is_file() for path in files.values()) and summary.is_file()
                and read(summary)["finished"] == len(late.SEEDS))

    while True:
        if complete():
            return
        pid = (parent / "coordinator.pid").read_text().strip()
        try:
            process = (Path("/proc") / pid / "cmdline").read_bytes()
        except (FileNotFoundError, ProcessLookupError):
            process = b""
        if b"benchmarks.late_fgf4_half_dose" not in process:
            if complete():
                return
            raise RuntimeError("Live coordinator exited before completing the registered pairs")
        finished = sum(path.is_file() for path in files.values())
        print(f"Waiting for live pairs ({finished}/{len(files)} branches recorded)", flush=True)
        time.sleep(60)


def run(parent, out, wait, workers):
    registration, files = split_parents(parent)
    fixed = {str(Path(p).resolve()): digest(p) for p in (__file__, PROTOCOL, exposure.__file__, parent / "registration.json")}
    if registration != late.sources():
        raise ValueError("The live model sources differ from their registration")
    if wait:
        wait_for_parents(parent, files)
    if not all(path.is_file() for path in files.values()):
        raise ValueError("The registered five matched live pairs are incomplete")
    if any(digest(path) != expected for path, expected in fixed.items()) or registration != late.sources():
        raise ValueError("The pinned code or source registration changed while waiting")
    if late.score(parent, registration) != read(parent / "summary.json"):
        raise ValueError("The paired parent summary did not reproduce")
    pins = dict(fixed)
    pins.update({str(path): digest(path) for path in (parent / "summary.json", *files.values())})
    plan = dict(inputs=pins, variants=VARIANTS, start=late.START, end=late.END, seeds=late.SEEDS)
    out.mkdir(parents=True, exist_ok=True)
    path = out / "registration.json"
    if path.exists():
        raise FileExistsError(path)
    save(path, plan)
    fingerprint = digest(path)
    with ProcessPoolExecutor(workers) as pool:
        futures = [pool.submit(run_input, out, seed, arm, source, registration, fingerprint)
                   for (seed, arm), source in files.items()]
        panels = [future.result() for future in futures]
    if any(digest(p) != expected for p, expected in pins.items()):
        raise ValueError("The pinned replay inputs changed")
    result = {}
    for panel in panels:
        counts = {}
        for arm, entries in panel["results"].items():
            entry = entries["primary"]
            families = list(entry["families"].values())
            counts[arm] = dict(throughout=sum(row["all_gata6_throughout"] for row in families),
                               endpoint=sum(row["all_gata6_at_end"] for row in families),
                               descendants=sum(row["endpoint_descendants"] for row in families),
                               gata6_descendants=sum(row["endpoint_gata6"] for row in families),
                               mean_gata6_relative_to_uniform=entry["mean_tagged_endpoint_gata6_relative_to_uniform"])
        result.setdefault(str(panel["seed"]), {})[panel["input_arm"]] = dict(
            families=len(panel["roots"]), qualified=panel["qualified"], retention=counts)
    save(out / "summary.json", result)
    print("Commitment replay finished for all five histories", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--parent", type=Path, default=late.OUT)
    parser.add_argument("--out", type=Path, default=OUT)
    parser.add_argument("--wait", action="store_true")
    parser.add_argument("--workers", type=int, default=min(2, os.cpu_count() or 1))
    parser.add_argument("--preflight", action="store_true")
    args = parser.parse_args()
    if args.preflight:
        reg, files = split_parents(args.parent)
        for seed in (1501, 1503):
            for arm in late.ARMS:
                print(seed, arm, run_input(args.out, seed, arm, files[seed, arm], reg, None, test_only=True), flush=True)
    else:
        run(args.parent, args.out, args.wait, args.workers)


if __name__ == "__main__":
    main()
