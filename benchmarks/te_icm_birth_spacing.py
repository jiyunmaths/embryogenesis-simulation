"""Compare low-YAP episodes at matched ages and altered cleavage spacing."""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from hashlib import sha256
import json
from pathlib import Path
from unittest.mock import patch

from benchmarks import te_icm_partial_inheritance as partial
from benchmarks import te_icm_partial_inheritance_refinement as ref
from benchmarks import te_icm_readout as te
from benchmarks import te_icm_yap_polarity_replay as yp

EARLY = 6.
NATIVE_LATE = 6.75
SHIFTED = (6.375, 7.125)
WINDOW = .75
AGES = (.125, .25, .375, .5, .625, .75)


def age_replay(pair, fraction):
    split = pair["split"]
    birth = split["time"]
    maternal = yp.initial_yap(pair)
    initial_polarity = split["mother_polarity"]
    yd = yr = maternal
    pd, pr = fraction * initial_polarity, initial_polarity
    start = birth
    all_age, exact16, snapshots = [], [], {}
    for row in pair["observations"]:
        if not row["continuous_outside"] or not row["sister_outside"]:
            break
        end = row["t"]
        duration = end - start
        qd, qr = row["deprived_polarity"], row["retained_polarity"]
        yd, below = yp.classify_spans(yd, pd, qd, duration, below=True)
        yr, above = yp.classify_spans(yr, pr, qr, duration, below=False)
        for a, b in below:
            for c, d in above:
                left, right = start + max(a, c) - birth, start + min(b, d) - birth
                if left < right:
                    if left < WINDOW:
                        ref.append_interval(all_age, (left, min(right, WINDOW)))
                    if row["n"] == 16:
                        ref.append_interval(exact16, (left, right))
        age = end - birth
        if age in AGES:
            snapshots[f"{age:g}"] = bool(yd < .5 <= yr)
        start, pd, pr = end, qd, qr
    return dict(daughter=split["deprived"], birth=birth, maternal_yap=maternal,
                maternal_polarity=split["mother_polarity"], observed_age=start-birth,
                age_window=all_age, exact16=exact16, sampled=snapshots)


def score(branch):
    return [age_replay(pair, branch["fraction"]) for pair in branch["traces"]]


def capture(seed, fraction, late, baseline):
    original = te.lc.division_schedule

    def displaced(seed, extra_rounds=0):
        plan, schedule = original(seed, extra_rounds)
        shift = late - NATIVE_LATE
        return plan, {t + shift if t >= NATIVE_LATE else t: event for t, event in schedule.items()}

    end = late + WINDOW
    model = partial.PartialInheritance(te.rm.params(seed, dt=yp.COARSE, end=end), fraction)
    with patch.object(te.lc, "division_schedule", displaced):
        result = model.run()
    if result["lens_status"] or result["body_surface_area_max"] > 0.:
        raise ValueError("Shifted branch failed the reference checks")
    rows = [
        dict(t=s["t"], addresses=s["addresses"], inner=s["inner"], labels=s["labels"],
             polarity=p.tolist(), outside=e.tolist())
        for s, (p, e) in zip(result["snapshots"], model.inputs, strict=True)
    ]
    if rows[-1]["t"] != end:
        raise ValueError("Shifted branch did not reach the age-matched endpoint")
    traces = ref.asym.track(model.splits, rows, te.replay(rows, "polarity"))
    saved = {p["split"]["mother"]: p for p in baseline["traces"]}
    if {p["split"]["mother"] for p in traces} != saved.keys():
        raise ValueError("The replay cohort changed")
    change_time = min(late, NATIVE_LATE)
    for p in traces:
        old = saved[p["split"]["mother"]]
        if p["split"]["time"] == EARLY:
            new_prefix = [r for r in p["observations"] if r["t"] <= change_time]
            old_prefix = [r for r in old["observations"] if r["t"] <= change_time]
            if p["split"] != old["split"] or new_prefix != old_prefix:
                raise ValueError("Shifted branch diverged before the schedule change")
        elif p["split"]["time"] != late:
            raise ValueError("Second batch did not move to the requested time")
    branch = dict(seed=seed, fraction=fraction, step=yp.COARSE, late=late, traces=traces)
    return dict(**branch, scores=score(branch))


def run(root, out, reuse=None):
    archived, baselines, hashes = [], {}, {}
    sources = {yp.COARSE: ("te-icm-apical-cutoff-v1", "te-icm-apical-cutoff-substep-v1"),
               yp.FINE: ("te-icm-apical-edge-refinement-v1",) * 2}
    for dt, folders in sources.items():
        for fraction, folder in zip(yp.DOSES, folders, strict=True):
            for seed in te.rm.HISTORIES:
                path = root / folder / f"{seed}-{fraction:.4f}.json"
                b, pin = partial.load_control(path.parent, path.name, None)
                if (b["seed"], b["step"], b["fraction"]) != (seed, dt, fraction):
                    raise ValueError("Archived control metadata changed")
                hashes[f"{seed}-{dt:g}-{fraction:g}"] = pin
                archived.append(dict(seed=seed, step=dt, fraction=fraction, late=NATIVE_LATE, scores=score(b)))
                if dt == yp.COARSE:
                    baselines[seed, fraction] = b
    out.mkdir(parents=True, exist_ok=False)
    protocol = te.ROOT / "docs/te_icm_birth_spacing_protocol.md"
    (out / "registration.json").write_text(json.dumps(dict(
        doses=yp.DOSES, live_dt=yp.COARSE, late=SHIFTED, window=WINDOW, archive=hashes,
        script_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
        protocol_sha256=sha256(protocol.read_bytes()).hexdigest(),
    ), indent=2))
    (out / "baseline.json").write_text(json.dumps(archived, indent=2))
    results = archived.copy()
    pending = []
    for (seed, fraction), b in baselines.items():
        for late in reversed(SHIFTED):
            name = f"{seed}-{fraction:.4f}-{late:g}.json"
            prior = reuse / name if reuse is not None else None
            if late == SHIFTED[0] and prior is not None and prior.is_file():
                raw = prior.read_bytes()
                branch = json.loads(raw)
                if (branch["seed"], branch["fraction"], branch["step"], branch["late"]) != (seed, fraction, yp.COARSE, late):
                    raise ValueError("Reused control metadata changed")
                if score(branch) != branch["scores"]:
                    raise ValueError("Reused control scores changed")
                (out / name).write_bytes(raw)
                results.append({k: v for k, v in branch.items() if k != "traces"})
            else:
                pending.append((seed, fraction, late, b))
    with ProcessPoolExecutor(8) as pool:
        jobs = {pool.submit(capture, seed, fraction, late, b): (seed, fraction, late)
                for seed, fraction, late, b in pending}
        for task in as_completed(jobs):
            seed, fraction, late = jobs[task]
            branch = task.result()
            (out / f"{seed}-{fraction:.4f}-{late:g}.json").write_text(json.dumps(branch))
            results.append({k: v for k, v in branch.items() if k != "traces"})
            print(f"finished {seed} f={fraction:g} late={late:g}", flush=True)
    (out / "summary.json").write_text(json.dumps(
        sorted(results, key=lambda r: (r["late"], r["step"], r["fraction"], r["seed"])), indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--reuse", type=Path)
    args = parser.parse_args()
    run(args.root, args.out, args.reuse)
