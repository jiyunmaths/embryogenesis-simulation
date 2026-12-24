"""Matched live 3D FGF4 secretion intervention after both profiles have formed."""

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from contextlib import ExitStack
from datetime import datetime
import json
from math import isfinite
from multiprocessing import get_context
from pathlib import Path
import time
import traceback

from benchmarks import coupled_lead_cavity_icm as pilot
from benchmarks import half_dose as half
from benchmarks.stage_response import late_meki_contest_full as native
from benchmarks.stage_response.benchmark import digest, read, write_new


START, END, STEP = 21.5, half.END, half.STEP
SEEDS = half.SEEDS
ARMS = {"control": 1.0, "late_half": 0.5}
OUT = half.BENCH / "late-fgf4-half-dose-v1"
PROTOCOL = half.ROOT / "docs/late_fgf4_half_dose_protocol.md"


class LateDoseCavity(half.DoseCavity):
    """Record the applied dose and the ligand ledger's production increment."""

    def grn_step(self, vols, rates, g, capacity, amounts, reaction, t, dt, clock):
        production_before = float(reaction[0])
        result = super().grn_step(vols, rates, g, capacity, amounts, reaction, t, dt, clock)
        self.dose_steps.append(dict(start=float(t), stop=float(t + dt), factor=self.fgf4_dose,
                                    production=float(result[2][0]) - production_before))
        return result


def icm_counts(row):
    labels = [label for label, cls in zip(row["labels"], row["cls"], strict=True) if cls == "I"]
    return {"nanog": labels.count(1), "gata6": labels.count(-1), "unresolved": labels.count(0), "icm": len(labels)}


def family_retention(rows, roots):
    """Use the initial addresses even if descendants leave the ICM class."""
    result = {}
    for root in roots:
        always_gata6 = True
        for row in rows:
            classes = row.get("cls", "?" * len(row["addresses"]))
            descendants = [(label, cls) for address, label, cls in zip(row["addresses"], row["labels"], classes,
                                                                       strict=True) if address.startswith(root)]
            if not descendants:
                raise ValueError(f"No descendants of {root} at t={row['t']}")
            all_gata6 = all(label == -1 for label, _ in descendants)
            always_gata6 &= all_gata6
        result[root] = dict(all_gata6_at_end=all_gata6, all_gata6_throughout=always_gata6,
                            endpoint_descendants=len(descendants), endpoint_gata6=sum(v == -1 for v, _ in descendants),
                            endpoint_nanog=sum(v == 1 for v, _ in descendants),
                            endpoint_unresolved=sum(v == 0 for v, _ in descendants),
                            endpoint_gata6_icm=sum(v == -1 and c == "I" for v, c in descendants))
    return result


def dose_summary(records, wanted):
    expected = int(round((END - START) / STEP))
    if len(records) != expected:
        raise ValueError("The treatment interval ledger is incomplete")
    for i, row in enumerate(records):
        start = START + i * STEP
        if ((row["start"], row["stop"], row["factor"]) != (start, start + STEP, wanted)
                or not isfinite(row["production"]) or row["production"] < -half.clc.T["ligand"]):
            raise ValueError(f"Dose clock, factor or FGF4 production invalid at t={start}")
    return dict(intervals=expected, factor=wanted, production=sum(row["production"] for row in records))


def sources():
    """Verify the original frozen sources and select only untreated checkpoints."""
    old = read(half.OUT / "registration.json")
    pins = half.pins()
    if old["pins"] != pins:
        raise ValueError("The half-dose model sources differ from the registered model")
    for path in (__file__, PROTOCOL, native.__file__, pilot.__file__, half.ROOT / "tests/test_late_fgf4_half_dose.py"):
        pins[str(Path(path).resolve())] = digest(path)
    paths = {}
    output = half.ROOT / "output"
    for seed in SEEDS:
        parent = (output / "late-meki-contest-v1/work" if seed == 1501 else output / "late-meki-contest-replication-v1")
        folder = parent / ("full-runs" if seed == 1501 else "runs") / str(seed)
        checkpoint, journal = folder / "R4.pkl.gz", folder / "R4-checkpoint.json"
        plan_path = parent / "full-plan.json"
        meta, plan = read(journal), read(plan_path)
        early = half.OUT / "runs" / f"fgf4_half-{seed}.json"
        early_run = read(early)
        if (meta["sha256"] != digest(checkpoint) or meta["plan_sha256"] != digest(plan_path)
                or meta["time"] != START or plan["dt"] != STEP or seed not in plan["seeds"]
                or not all(digest(path) == sha for path, sha in plan["pins"].items())
                or not half.clean(early_run, "fgf4_half")
                or early_run["job"]["opt"] != json.loads(json.dumps(half.options("fgf4_half")))):
            raise ValueError(f"Checkpoint, plan, or early comparator changed for {seed}")
        for path in (journal, plan_path, early):
            pins[str(path)] = digest(path)
        paths[str(seed)] = dict(path=str(checkpoint), sha256=meta["sha256"], backend=meta["backend"], early=str(early))
    return dict(start=START, end=END, dt=STEP, arms=ARMS, pins=pins, references=paths,
                retention=dict(min_share_of_control=half.T["kept"], min_histories=half.T["min_histories"]))


def register(root):
    path = root / "registration.json"
    inputs = sources()
    if path.exists():
        if read(path)["inputs"] != inputs:
            raise ValueError("Existing registration has different inputs")
        return
    write_new(path, dict(study=OUT.name, inputs=inputs, registered=datetime.now().astimezone().isoformat()))


def checkpoint_state(model):
    records = []
    for i, snapshot in enumerate(model.snapshots):
        if START - .25 <= snapshot["t"] <= START:
            row = pilot.record_row(model, i, float(model.body_water.sum() * model.water_pl))
            counts = icm_counts(row)
            if min(counts["nanog"], counts["gata6"]) < 10 or counts["nanog"] + counts["gata6"] < .8 * counts["icm"]:
                raise ValueError(f"Both marker profiles are not established at t={row['t']}")
            records.append(row)
    if [row["t"] for row in records] != [START - i * STEP for i in range(4, -1, -1)] or records[-1]["n"] != 100:
        raise ValueError("The pre-switch observation window does not match registration")
    return records[-1]


def branch_rows(model, first):
    raw = {row["t"]: row for row in model.raw_trace}
    effective = {row["t"]: row for row in model.ligand_trace}
    memory = {row["t"]: row for row in model.commit_trace}
    rows = []
    for i, snapshot in enumerate(model.snapshots):
        t = snapshot["t"]
        if t < START:
            continue
        row = first.copy() if t == START else pilot.record_row(model, i, None)
        if raw[t]["addresses"] != row["addresses"]:
            raise ValueError(f"Ligand trace addresses differ at t={t}")
        row.update(raw_fgf4=raw[t]["raw"], effective_signal=effective[t]["read"],
                   body_ligand=effective[t]["bodies"], commitment=memory[t]["memory"])
        if any(len(row[key]) != row["n"] for key in ("raw_fgf4", "effective_signal", "commitment")):
            raise ValueError(f"Ligand or commitment trace length differs at t={t}")
        rows.append(row)
    if [row["t"] for row in rows] != [START + STEP * i for i in range(round((END - START) / STEP) + 1)]:
        raise ValueError("The scored snapshot clock is incomplete")
    return rows


def run_arm(root, seed, arm, source):
    import torch

    torch.set_num_threads(1)
    folder = root / "runs" / str(seed)
    folder.mkdir(parents=True, exist_ok=True)
    path = folder / f"{arm}.json"
    registration = digest(root / "registration.json")
    if path.exists():
        if read(path)["registration_sha256"] != registration:
            raise ValueError(f"Existing evidence has different registration: {path}")
        return
    began = time.monotonic()
    progress = folder / f"{arm}.progress"
    try:
        devices = {str(torch.cuda.get_device_properties(i).uuid): f"cuda:{i}" for i in range(torch.cuda.device_count())}
        device = devices[source["backend"]]
        options = half.clc.options("control")
        configured = native.build(seed, STEP, END, device, progress)
        model = LateDoseCavity(configured.p, beta=options["beta"], inherit=half.x.et.CH["inherit"],
                               **{key: value for key, value in options.items() if key != "beta"})
        half.DoseCavity.made.clear()
        model.progress = progress
        loop = native.restore(model, Path(source["path"]), START, source["sha256"])
        first = checkpoint_state(model)
        model.fgf4_dose, model.dose_steps = ARMS[arm], []
        pilot.save(progress, dict(t=START, n=first["n"], wall=0))
        print(f"Started {seed} {arm} on {device} from {icm_counts(first)}", flush=True)
        result = model.run(restart=loop)
        checks = native.validate_run(model, result, END, [dict(start=START, cells=104)])
        dose = dose_summary(model.dose_steps, ARMS[arm])
        if model.hd_calls != dose["intervals"] or model.hd_intervals != 0:
            raise ValueError("Dose step counters differ or GATA6 production was perturbed")
        pilot.save(path, dict(seed=seed, arm=arm, device=device, backend=source["backend"], reached=END,
                              checkpoint_sha256=source["sha256"], registration_sha256=registration,
                              rows=branch_rows(model, first), checks=checks, dose=dose, dose_steps=model.dose_steps,
                              wall_seconds=time.monotonic() - began))
    except Exception:
        pilot.save(folder / f"{arm}.failure.json", dict(error=traceback.format_exc(), wall=time.monotonic() - began))
        raise
    print(f"Finished {seed} {arm}", flush=True)


def score(root, inputs):
    rows = {}
    registration = digest(root / "registration.json")
    for seed, source in inputs["references"].items():
        folder = root / "runs" / seed
        paths = {arm: folder / f"{arm}.json" for arm in ARMS}
        if not all(path.exists() for path in paths.values()):
            continue
        arms = {arm: read(path) for arm, path in paths.items()}
        first = arms["control"]["rows"][0]
        for arm, record in arms.items():
            if (record["seed"] != int(seed) or record["arm"] != arm or record["backend"] != source["backend"]
                    or record["checkpoint_sha256"] != source["sha256"] or record["registration_sha256"] != registration
                    or record["rows"][0] != first or record["reached"] != END
                    or record["dose"] != dose_summary(record["dose_steps"], ARMS[arm])):
                raise ValueError(f"Paired checkpoint or dose mismatch for {seed}/{arm}")
        roots = [address for address, label, cls in zip(first["addresses"], first["labels"], first["cls"], strict=True)
                 if label == -1 and cls == "I"]
        pair = {}
        for arm, record in arms.items():
            end = record["rows"][-1]
            counts = icm_counts(end)
            pair[arm] = dict(counts=counts, share=counts["gata6"] / counts["icm"],
                             production=record["dose"]["production"], families=family_retention(record["rows"], roots))
        c, h = pair["control"]["share"], pair["late_half"]["share"]
        if c <= 0.:
            raise ValueError(f"The native comparator did not retain GATA6-high cells in {seed}")
        ratio = h / c
        rows[seed] = dict(initial=icm_counts(first), early_half=icm_counts(read(Path(source["early"]))["rows"][-1]),
                          pair=pair, retention_ratio=ratio, passes=ratio >= half.T["kept"] and h > 0.,
                          arm_sha256={arm: digest(path) for arm, path in paths.items()})
    return dict(histories=rows, finished=len(rows), planned=len(SEEDS),
                population_retention=(sum(row["passes"] for row in rows.values()) >= half.T["min_histories"]
                                      if len(rows) == len(SEEDS) else None))


def run(root, inputs, workers_per_gpu):
    if workers_per_gpu not in (1, 2):
        raise ValueError("Use one or two workers per original GPU")
    references = inputs["references"]
    with ExitStack() as stack:
        pools = {backend: stack.enter_context(ProcessPoolExecutor(workers_per_gpu, mp_context=get_context("spawn")))
                 for backend in {source["backend"] for source in references.values()}}
        jobs = [pools[source["backend"]].submit(run_arm, root, int(seed), arm, source)
                for seed, source in references.items() for arm in ARMS]
        errors = []
        for future in as_completed(jobs):
            try:
                future.result()
            except Exception as error:
                errors.append(repr(error))
                print(errors[-1], flush=True)
            pilot.save(root / "summary.json", score(root, inputs))
    if errors:
        raise RuntimeError(f"{len(errors)} branch failures; see the per-arm failure files")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command", choices=("register", "run", "score"))
    parser.add_argument("--out", type=Path, default=OUT)
    parser.add_argument("--workers-per-gpu", type=int, default=1)
    args = parser.parse_args()
    if args.command == "register":
        register(args.out)
        return
    inputs = read(args.out / "registration.json")["inputs"]
    if inputs != sources():
        raise ValueError("Registered inputs changed")
    if args.command == "run":
        run(args.out, inputs, args.workers_per_gpu)
    else:
        pilot.save(args.out / "summary.json", score(args.out, inputs))


if __name__ == "__main__":
    main()
