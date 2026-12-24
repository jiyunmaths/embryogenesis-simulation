"""Score paired mechanical feedback and reciprocal dense ligand replays."""

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from benchmarks import mouse_blastocyst_erk_exposure as erk
from benchmarks import mouse_blastocyst_hybrid_erk_score as hybrid


ARMS = ("reference", "live")
START_TOL = 1e-9
NATIVE_TOL = .002
NATIVE_STRICT_ABS = 2e-5
SOLVER_TOL = 5e-6
LABEL_NAMES = {1: "N-high", -1: "G-high", 0: "unresolved"}
GEOMETRY = ("water_pl", "share", "axis", "cavity_depth", "strict_inside",
            "icm_count", "cavity_open", "largest_inside")


def read_arm(directory, seed, arm):
    path = directory / f"{seed}-{arm}" / f"{seed}-record.json.gz"
    with gzip.open(path, "rt") as handle:
        data = json.load(handle)
    samples, icm, signals, params, audit, archive = hybrid.decode_records(data, seed)
    geometry = {row["t"]: row["geometry"] for row in data["frames"] if "geometry" in row}
    if any(s.t not in geometry for s in samples):
        raise ValueError(f"{seed} {arm}: missing geometry")
    exposure = {float(row["t"]): np.asarray(row["exposure"], float)
                for row in data["frames"] if "exposure" in row}
    initial = data.get("initial_exposure")
    if initial is None:
        initial = exposure.get(hybrid.START, signals[hybrid.START].first)
    checkpoint = data.get("checkpoint_sha256")
    if data.get("arm") != arm or not checkpoint:
        raise ValueError(f"{seed} {arm}: wrong arm or missing matched checkpoint hash")
    for sample, mask in zip(samples, icm, strict=True):
        report = geometry[sample.t]
        if (report.get("strict_inside") != int(sample.inner.sum())
                or report.get("icm_count") != int(mask.sum())):
            raise ValueError(f"{seed} {arm}: geometry census and masks disagree at {sample.t}")
        if sample.t in exposure and (exposure[sample.t].shape != sample.raw.shape
                                     or not np.isfinite(exposure[sample.t]).all()):
            raise ValueError(f"{seed} {arm}: misaligned ERK exposure at {sample.t}")
    drives = {float(t): {k: np.asarray(v, float) for k, v in row.items()}
              for t, row in data["mechanical_drive"].items()}
    for sample, nxt in zip(samples[:-1], samples[1:], strict=True):
        if sample.t < hybrid.START + hybrid.DT:
            continue
        row = drives[sample.t]
        rule = "reference" if arm == "reference" else "endogenous"
        if any(v.shape != nxt.raw.shape or not np.isfinite(v).all() for v in row.values()):
            raise ValueError(f"{seed} {arm}: invalid force input at {sample.t}")
        np.testing.assert_array_equal(row["rho"], row[rule])
    conservation = {key: data[key] for key in ("hydraulic_status", "water_ledger", "ligand_error",
                                                "geometry_error", "max_crossing") if key in data}
    return dict(samples=samples, icm=icm, signals=signals, params=params, audit=audit,
                geometry=geometry, exposure=exposure, start_exposure=np.asarray(initial, float), drives=drives,
                archive=archive, reference_sha256=data.get("reference_sha256"),
                protocol_sha256=data.get("protocol_sha256"), conservation=conservation,
                checkpoint=checkpoint, sha256=sha256(path.read_bytes()).hexdigest())


def couple_pair(ref, live):
    p, q = ref["samples"], live["samples"]
    for a, b in zip(p, q, strict=True):
        if (a.t, a.addresses) != (b.t, b.addresses):
            raise ValueError("The two feedback arms have different interval times or cell addresses")
    if ref["checkpoint"] != live["checkpoint"]:
        raise ValueError("The two feedback arms have different checkpoints")
    if (ref["reference_sha256"] != live["reference_sha256"] or ref["archive"] != live["archive"]
            or ref["protocol_sha256"] != live["protocol_sha256"]):
        raise ValueError("The force references or registered protocols are different")
    if ref["drives"].keys() != live["drives"].keys():
        raise ValueError("The force records cover different steps")
    for t, drive in ref["drives"].items():
        np.testing.assert_array_equal(drive["reference"], live["drives"][t]["reference"])
    if any(not np.isfinite(r["start_exposure"]).all()
           or r["start_exposure"].shape != p[0].raw.shape for r in (ref, live)):
        raise ValueError("Invalid starting ERK exposure")
    pa = replace(ref["params"], identity_feedback=live["params"].identity_feedback,
                 gradient_device=live["params"].gradient_device)
    if pa != live["params"]:
        raise ValueError("The assay arms differ in parameters besides the mechanical intervention")
    parts = dict(markers=float(np.max(abs(p[0].markers-q[0].markers))),
                 offset=float(np.max(abs(p[1].offset-q[1].offset))),
                 exposure=float(np.max(abs(ref["start_exposure"]-live["start_exposure"]))))
    parts["qualified"] = max(parts.values()) <= START_TOL
    return parts


def replay(recipient, source, seed):
    samples = recipient["samples"]
    opts = dict(clock=True, exposure=True, params=recipient["params"],
                interval_signal=hybrid.recorded_signal, initial_exposure=recipient["start_exposure"])
    rows, offsets = erk.replay(samples, source["signals"], seed, **opts)
    independent, _ = erk.replay(samples, source["signals"], seed, method="Radau", **opts)
    numerical = erk.compare_solvers(rows, independent)
    numerical["qualified"] = numerical["label_differences"] == 0 and numerical["max_normalized"] <= SOLVER_TOL
    audit = dict(solver=numerical, qualified=numerical["qualified"])
    if recipient is source:
        native = erk.native_audit(samples, rows, offsets, lambda _: True)
        native["strict_absolute_pass"] = native["max_absolute"] <= NATIVE_STRICT_ABS
        native["qualified"] = native["label_differences"] == 0 and native["max_normalized"] <= NATIVE_TOL
        discrepancies = [
            float(np.max(abs(row["exposure"] - recipient["exposure"][sample.t])))
            for sample, row in zip(samples[1:], rows[1:], strict=True) if sample.t in recipient["exposure"]
        ]
        audit.update(native=native, qualified=audit["qualified"] and native["qualified"],
                     max_exposure_discrepancy=max(discrepancies, default=None),
                     exposure_frames_audited=len(discrepancies))
    return rows, audit


def reference_masks(record):
    return dict(all=[np.ones_like(s.inner) for s in record["samples"]],
                icm=record["icm"], inside=[s.inner for s in record["samples"]])


def fractions(samples, rows, masks):
    return hybrid.proportions([replace(s, inner=m) for s, m in zip(samples, masks, strict=True)], rows)


def eligible(sample):
    return hybrid.STAGE[0] <= len(sample.addresses) <= hybrid.STAGE[1]


def switches(samples, baseline, alternate, masks):
    counts, addresses, last = Counter(), set(), []
    calls, cells = 0, 0
    for sample, before, after, mask in zip(samples, baseline, alternate, masks, strict=True):
        if not eligible(sample):
            continue
        changed = np.flatnonzero(mask & (before["labels"] != after["labels"]))
        calls += len(changed)
        cells += int(mask.sum())
        for i in changed:
            address = sample.addresses[i]
            start, stop = (LABEL_NAMES[r["labels"][i]] for r in (before, after))
            counts[f"{start} to {stop}"] += 1
            addresses.add(address)
            if sample.t == hybrid.STOP:
                last.append(dict(address=address, before=start, after=stop))
    return dict(stage_cells=cells, stage_disagreements=calls, distinct_addresses=len(addresses),
                stage_transitions=dict(counts), endpoint_count=len(last), endpoint_changes=last)


def raw_difference(a, b, masks):
    out = {}
    for name, cohort in masks.items():
        pairs = [(s.t, (r.raw - s.raw)[mask]) for s, r, mask in zip(a, b, cohort, strict=True)
                 if eligible(s) and mask.any()]
        if not pairs:
            out[name] = None
            continue
        values = np.concatenate([d for _, d in pairs])
        final = pairs[-1][1] if pairs[-1][0] == hybrid.STOP else None
        out[name] = dict(stage_mean_signed=float(values.mean()), stage_mean_absolute=float(np.mean(abs(values))),
                         stage_maximum_absolute=float(np.max(abs(values))),
                         endpoint_mean_signed=None if final is None else float(final.mean()),
                         endpoint_mean_absolute=None if final is None else float(np.mean(abs(final))),
                         endpoint_maximum_absolute=None if final is None else float(np.max(abs(final))))
    return out


def drive_difference(ref, live, samples):
    starts = ((s.t, nxt) for s, nxt in zip(samples[:-1], samples[1:], strict=True) if eligible(nxt))
    by_end = [(nxt.t, abs(live["drives"][t]["rho"] - ref["drives"][t]["rho"])) for t, nxt in starts]
    stage = np.concatenate([values for _, values in by_end])
    return dict(stage_mean_absolute=float(stage.mean()), stage_maximum_absolute=float(stage.max()),
                endpoint_mean_absolute=float(by_end[-1][1].mean()),
                endpoint_maximum_absolute=float(by_end[-1][1].max()))


def geometry_difference(ref, live, samples):
    result = {}
    times = [s.t for s in samples if eligible(s)]
    for name in GEOMETRY:
        a, b = ([record[t].get(name) for t in times] for record in (ref, live))
        available_a, available_b = ([x for x in values if x is not None] for values in (a, b))
        diff = [y-x for x, y in zip(a, b, strict=True) if x is not None and y is not None]
        result[name] = dict(matched_frames=len(diff), stage_mean_difference=float(np.mean(diff)) if diff else None,
                            stage_maximum_absolute=float(np.max(abs(np.asarray(diff)))) if diff else None,
                            stage_mean_reference=float(np.mean(available_a)) if available_a else None,
                            stage_mean_live=float(np.mean(available_b)) if available_b else None,
                            endpoint_reference=a[-1], endpoint_live=b[-1],
                            endpoint_difference=None if a[-1] is None or b[-1] is None else b[-1]-a[-1])
    return result


def observed(record):
    return [dict(labels=s.labels, markers=s.markers) for s in record["samples"]]


def score_history(directory, seed):
    arms = {arm: read_arm(directory, seed, arm) for arm in ARMS}
    ref, live = (arms[arm] for arm in ARMS)
    samples = ref["samples"]
    start = couple_pair(ref, live)
    result = dict(seed=seed, checkpoint_sha256=ref["checkpoint"], protocol_sha256=ref["protocol_sha256"],
                  start_audit=start,
                  archived_m2=hybrid.archived_stage(ref["archive"], seed),
                  sources={arm: dict(input_audit=r["audit"], sha256=r["sha256"],
                                     conservation=r["conservation"]) for arm, r in arms.items()})
    own = {arm: reference_masks(r) for arm, r in arms.items()}
    frozen = own["reference"]
    baseline, alternate = map(observed, (ref, live))
    result["geometry"] = geometry_difference(ref["geometry"], live["geometry"], samples)
    result["mechanical_drive"] = drive_difference(ref, live, samples)
    result["raw_ligand_interval_ends"] = raw_difference(samples, live["samples"], frozen)
    result["mask_changes"] = {
        name: sum(int((a != b).sum()) for s, a, b in zip(samples, frozen[name], own["live"][name], strict=True)
                  if eligible(s)) for name in ("icm", "inside")
    }
    result["observed"] = {
        arm: {name: dict(own=fractions(samples, rows, own[arm][name]),
                         reference_mask=fractions(samples, rows, frozen[name]))
              for name in ("all", "icm", "inside")}
        for arm, rows in zip(ARMS, (baseline, alternate), strict=True)
    }
    result["observed_changes"] = {name: switches(samples, baseline, alternate, mask)
                                  for name, mask in frozen.items()}
    result["historical_icm_comparison"] = hybrid.compare(result["archived_m2"]["icm"],
                                                         result["observed"]["live"]["icm"]["own"])
    result["replays"] = {}
    for arm in ARMS:
        recipient = arms[arm]
        _, native_audit = replay(recipient, recipient, seed)
        other = next(name for name in ARMS if name != arm)
        cross, cross_audit = replay(recipient, arms[other], seed)
        source_rows = observed(arms[other])
        observed_rows = observed(recipient)
        result["replays"][arm] = dict(
            donor=other, native_audit=native_audit, cross_solver=cross_audit,
            stage={name: fractions(samples, cross, mask) for name, mask in frozen.items()},
            changes_from_native={name: switches(samples, observed_rows, cross, mask)
                                 for name, mask in frozen.items()},
            differences_from_donor={name: switches(samples, source_rows, cross, mask)
                                    for name, mask in frozen.items()},
            matched_donor_state=erk.compare_solvers(source_rows, cross),
        )
    result["qualified"] = start["qualified"] and all(
        arm["native_audit"]["qualified"] and arm["cross_solver"]["qualified"]
        for arm in result["replays"].values()
    )
    print(f"{seed}: paired score qualified={result['qualified']}", flush=True)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--seed", choices=hybrid.SEEDS, nargs="+", default=hybrid.SEEDS, type=int)
    args = parser.parse_args()
    seeds = sorted(set(args.seed))
    with ProcessPoolExecutor(max_workers=len(seeds)) as pool:
        jobs = [pool.submit(score_history, args.out, seed) for seed in seeds]
        histories = [job.result() for job in jobs]
    qualified = all(history["qualified"] for history in histories)
    summary = dict(stage=hybrid.STAGE, time_stop=hybrid.STOP, histories=histories, qualified=qualified,
                   limits=dict(shared_start=START_TOL, native_normalized=NATIVE_TOL,
                               native_strict_absolute=NATIVE_STRICT_ABS, solver_normalized=SOLVER_TOL))
    path = args.out / ("summary.json" if len(seeds) > 1 else f"{seeds[0]}-summary.json")
    temporary = path.with_suffix(".tmp")
    temporary.write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")
    temporary.replace(path)
    if not qualified:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
