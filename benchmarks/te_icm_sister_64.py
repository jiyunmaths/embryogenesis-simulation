"""Follow guided-cleavage sisters through the next division wave."""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from hashlib import sha256
import json
from pathlib import Path
import traceback

from benchmarks import te_icm_guided_cleavage as guide
from benchmarks import te_icm_sister_followthrough as follow


END = 17.5
ORIGIN = follow.END
ENDPOINTS = ("inner", "cdx2_low", "inner_cdx2_low")


class ProgressRecorder(guide.GuidedRecorder):
    def __init__(self, params, strength, progress):
        super().__init__(params, "patch", strength)
        self.progress = progress
        self.last_report = -1

    def move(self, *args):
        if self.snapshots:
            snap = self.snapshots[-1]
            time = snap["t"]
            if int(time) > self.last_report:
                self.last_report = int(time)
                self.progress.write_text(json.dumps(dict(t=time, cells=len(snap["addresses"]))))
        return super().move(*args)


def capture(seed, strength, previous, guided, progress):
    model = ProgressRecorder(guide.TE.rm.params(seed, dt=guide.ap.STEP, end=END), strength, progress)
    result = model.run()
    rows = [
        dict(t=s["t"], addresses=s["addresses"], inner=s["inner"], labels=s["labels"],
             polarity=p.tolist(), outside=e.tolist())
        for s, (p, e) in zip(result["snapshots"], model.inputs, strict=True)
    ]
    if guided["divisions"] != model.divisions:
        raise ValueError("Extended run changed the original apical segregation")
    snapshots = follow.replay(rows, model.divisions)
    prefix = {str(t): values for t, values in snapshots.items() if t <= ORIGIN}
    if prefix != previous["snapshots"]:
        raise ValueError("Extended run changed marker or geometry observations through 32 cells")
    if max(snapshots) != END or len(snapshots[END]) != 64:
        raise ValueError("Extended branch did not complete the 64-cell observation")
    records = []
    for parent in previous["records"]:
        mother = parent["cell"]
        for cell in (mother + "0", mother + "1"):
            trajectory = [snap[cell if cell in snap else mother] for t, snap in snapshots.items() if t >= ORIGIN]
            final = trajectory[-1]
            cdx2_low = final["cdx2"] < .5
            records.append(dict(
                seed=seed, strength=strength, cell=cell, mother32=mother, origin16=parent["mother"],
                sister16=parent["sister"], paired_low=parent["paired_low"], early_low=parent["early_low"],
                early_inner=parent["early_inner"], inner32=parent["inner"], cdx2_32=parent["cdx2"],
                inner=final["inner"], cdx2=final["cdx2"], cdx2_low=cdx2_low,
                inner_cdx2_low=final["inner"] and cdx2_low,
                stayed_inside=all(s["inner"] for s in trajectory),
                stayed_cdx2_low=all(s["cdx2"] < .5 for s in trajectory),
                ever_inside=any(s["inner"] for s in trajectory)))
    quality = dict(lens_status=result["lens_status"], surface_area_max=result["body_surface_area_max"])
    return dict(seed=seed, strength=strength, quality=quality, records=records,
                snapshots={t: values for t, values in snapshots.items() if t >= ORIGIN})


def forecasts(runs):
    predictions = {}
    for strength in guide.STRENGTHS:
        cohort = [r for result in runs if result["strength"] == strength for r in result["records"]]
        if len({row["seed"] for row in cohort}) < 2:
            continue
        predictions[f"{strength:g}"] = {}
        for stage, key in ((16, "early_inner"), (32, "inner32")):
            current = [dict(r, early_inner=r[key]) for r in cohort]
            predictions[f"{strength:g}"][stage] = {
                endpoint: follow.forecast(current, endpoint) for endpoint in ENDPOINTS}
    return predictions


def run(out, baseline, guided):
    reg = json.loads((baseline / "registration.json").read_text())
    if reg["script_sha256"] != sha256(Path(follow.__file__).read_bytes()).hexdigest():
        raise ValueError("Archived 32-cell implementation changed")
    inputs, pins = {}, {}
    for seed in guide.TE.rm.HISTORIES:
        for strength in guide.STRENGTHS:
            n = f"{seed}-{strength:g}"
            previous = (baseline / f"{n}.json").read_bytes()
            origin = (guided / f"{n}-patch.json").read_bytes()
            if sha256(origin).hexdigest() != reg["input_pins"][f"{n}-patch.json"]:
                raise ValueError("Archived guided cleavage branch changed")
            pins[n] = sha256(previous).hexdigest()
            inputs[seed, strength] = (json.loads(previous), json.loads(origin))
    out.mkdir(parents=True, exist_ok=False)
    protocol = guide.TE.ROOT / "docs/te_icm_sister_64_protocol.md"
    (out / "registration.json").write_text(json.dumps(dict(
        end=END, dt=guide.ap.STEP, input_pins=pins,
        script_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
        protocol_sha256=sha256(protocol.read_bytes()).hexdigest(),
    ), indent=2))
    results, errors = [], []
    with ProcessPoolExecutor(8) as pool:
        tasks = {pool.submit(capture, seed, strength, *branches, out / f"progress-{seed}-{strength:g}.json"):
                 (seed, strength) for (seed, strength), branches in inputs.items()}
        for task in as_completed(tasks):
            seed, strength = tasks[task]
            try:
                record = task.result()
            except Exception:
                error = dict(seed=seed, strength=strength, error=traceback.format_exc())
                errors.append(error)
                (out / f"error-{seed}-{strength:g}.json").write_text(json.dumps(error))
                print(f"failed {seed} {strength:g}: {error['error'].splitlines()[-1]}", flush=True)
                continue
            (out / f"{seed}-{strength:g}.json").write_text(json.dumps(record, allow_nan=False))
            results.append(record)
            print(f"finished {seed} {strength:g}", flush=True)
    clean = [r for r in results if not r["quality"]["lens_status"] and r["quality"]["surface_area_max"] == 0.]
    (out / "summary.json").write_text(json.dumps(dict(
        errors=errors, clean=[(r["seed"], r["strength"]) for r in clean],
        complete=[(r["seed"], r["strength"], r["quality"]) for r in results],
        predictions=forecasts(clean), sensitivity=forecasts(results),
    ), indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("baseline", type=Path)
    parser.add_argument("guided", type=Path)
    args = parser.parse_args()
    run(args.out, args.baseline, args.guided)
