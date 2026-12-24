"""Follow the preselected inside/CDX2-low cohort through cavity expansion."""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from hashlib import sha256
import json
from pathlib import Path
import traceback

from benchmarks import te_icm_sister_64 as follow64


GUIDE = follow64.guide
START, END = follow64.END, 34.5


class ExpansionRecorder(follow64.ProgressRecorder):
    def move(self, *args):
        previous = self.last_report
        result = super().move(*args)
        if self.last_report != previous:
            snap = self.snapshots[-1]
            self.progress.write_text(json.dumps(dict(t=snap["t"], cells=snap["n"],
                                                      water_pl=snap["water"] * self.water_pl)))
        return result


def first_failure(rows, condition):
    return next((t for t, state in rows if condition(state)), None)


def capture(seed, strength, baseline, progress):
    model = ExpansionRecorder(GUIDE.TE.rm.params(seed, dt=GUIDE.ap.STEP, end=END), strength, progress)
    result = model.run()
    raw = result["snapshots"]
    rows = [
        dict(t=s["t"], addresses=s["addresses"], inner=s["inner"], labels=s["labels"],
             polarity=p.tolist(), outside=e.tolist())
        for s, (p, e) in zip(raw, model.inputs, strict=True)
    ]
    markers = follow64.follow.replay(rows, model.divisions)
    prefix = {str(t): values for t, values in markers.items() if follow64.ORIGIN <= t <= START}
    if prefix != baseline["snapshots"]:
        raise ValueError("Cavity continuation changed the archived marker or position trajectory")
    if max(markers) != END or any(len(snap) != 64 for t, snap in markers.items() if t >= START):
        raise ValueError("Missing expected 64-cell observations")
    water = {s["t"]: dict(total=s["water"] * model.water_pl, leading=s["water"] * model.water_pl * s["share"])
             for s in raw if s["t"] >= START}
    records = []
    for prior in baseline["records"]:
        cell = prior["cell"]
        path = [(t, snap[cell]) for t, snap in markers.items() if t >= START]
        first_outside = first_failure(path, lambda s: not s["inner"])
        first_high = first_failure(path, lambda s: s["cdx2"] >= .5)
        final = path[-1][1]
        records.append(dict(
            cell=cell, origin16=prior["origin16"], paired_low=prior["paired_low"],
            inside_at_start=path[0][1]["inner"], cdx2_at_start=path[0][1]["cdx2"],
            inside_at_end=final["inner"], cdx2_at_end=final["cdx2"],
            first_outside=first_outside, first_cdx2_high=first_high,
            water_at_first_outside=water[first_outside] if first_outside is not None else None,
            water_at_first_cdx2_high=water[first_high] if first_high is not None else None,
        ))
    quality = {k: result[k] for k in ("lens_status", "body_surface_area_max", "max_ligand_error",
                                       "water_salt_error", "rejected_steps")}
    return dict(seed=seed, strength=strength, quality=quality, water=water, records=records)


def run(out, baseline):
    registered = json.loads((baseline / "registration.json").read_text())
    if registered["script_sha256"] != sha256(Path(follow64.__file__).read_bytes()).hexdigest():
        raise ValueError("Archived 64-cell implementation changed")
    sources, pins = {}, {}
    for seed in GUIDE.TE.rm.HISTORIES:
        for strength in GUIDE.STRENGTHS:
            name = f"{seed}-{strength:g}"
            payload = (baseline / f"{name}.json").read_bytes()
            branch = json.loads(payload)
            if (branch["seed"], branch["strength"]) != (seed, strength):
                raise ValueError("Archived branch metadata changed")
            sources[seed, strength] = branch
            pins[name] = sha256(payload).hexdigest()
    out.mkdir(parents=True, exist_ok=False)
    protocol = GUIDE.TE.ROOT / "docs/te_icm_sister_cavity_protocol.md"
    (out / "registration.json").write_text(json.dumps(dict(
        start=START, end=END, dt=GUIDE.ap.STEP, input_pins=pins,
        script_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
        protocol_sha256=sha256(protocol.read_bytes()).hexdigest(),
    ), indent=2))
    outcomes, errors = [], []
    with ProcessPoolExecutor(10) as pool:
        tasks = {pool.submit(capture, seed, strength, previous, out / f"progress-{seed}-{strength:g}.json"):
                 (seed, strength) for (seed, strength), previous in sources.items()}
        for task in as_completed(tasks):
            seed, strength = tasks[task]
            try:
                result = task.result()
            except Exception:
                failure = dict(seed=seed, strength=strength, error=traceback.format_exc())
                errors.append(failure)
                (out / f"error-{seed}-{strength:g}.json").write_text(json.dumps(failure))
                print(f"failed {seed} {strength:g}: {failure['error'].splitlines()[-1]}", flush=True)
                continue
            (out / f"{seed}-{strength:g}.json").write_text(json.dumps(result, allow_nan=False))
            outcomes.append({k: v for k, v in result.items() if k != "water"})
            print(f"finished {seed} {strength:g}", flush=True)
    (out / "summary.json").write_text(json.dumps(dict(results=outcomes, errors=errors), indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("baseline", type=Path)
    args = parser.parse_args()
    run(args.out, args.baseline)
