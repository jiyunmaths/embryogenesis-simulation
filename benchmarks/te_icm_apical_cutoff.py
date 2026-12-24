"""Live cutoff ladder for earlier-born exposed daughters at dt 0.03125."""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from hashlib import sha256
import json
from pathlib import Path

from benchmarks import te_icm_asymmetric_inheritance as asym
from benchmarks import te_icm_partial_inheritance as partial
from benchmarks import te_icm_partial_inheritance_refinement as refined
from benchmarks import te_icm_readout as te


DOSES = (.31, .3125, .315, .3175, .32)


def equal_prefix(seed):
    control = te.PolarityRecorder(te.rm.params(seed, dt=refined.STEP, end=refined.FIRST_SPLIT))
    result = control.run()
    if result["lens_status"] or result["body_surface_area_max"] > 0.:
        raise ValueError("Reference prefix failed numerical checks")
    rows = [
        dict(t=s["t"], addresses=s["addresses"], inner=s["inner"], labels=s["labels"],
             polarity=p.tolist(), outside=e.tolist())
        for s, (p, e) in zip(result["snapshots"], control.inputs, strict=True)
    ]
    if rows[-1]["t"] != refined.FIRST_SPLIT:
        raise ValueError("Equal-inheritance prefix ended at the wrong time")
    return {"rows": rows}


def capture(seed, fraction, equal, maximal):
    result = partial.capture(seed, refined.STEP, fraction, equal, maximal)
    for event, pair in zip(result["scores"], result["traces"], strict=True):
        event.update(refined.dwell(pair))
    return result


def run(out, baseline, maximal_dir):
    registered = json.loads((baseline / "registration.json").read_text())
    refs = {path.name: sha256(path.read_bytes()).hexdigest() for path in asym.REFERENCE_FILES}
    if registered["reference_pins"] != refs:
        raise ValueError("Reference fingerprints changed")
    if registered["script_sha256"] != sha256(Path(refined.__file__).read_bytes()).hexdigest():
        raise ValueError("Dwell implementation changed")
    summary = json.loads((baseline / "summary.json").read_text())
    prior_scores = {r["seed"]: r["refined"] for r in summary}
    controls, hashes = {}, {}
    for seed in te.rm.HISTORIES:
        name = f"{seed}-{refined.PREVIOUS_STEP:g}.json"
        controls[seed], control_pin = partial.load_control(
            maximal_dir, name, registered["data_pins"][str(seed)][0])
        previous, prior_pin = partial.load_control(baseline, f"{seed}.json", None)
        if previous["scores"] != prior_scores[seed]:
            raise ValueError("Prior fine-timestep branch disagrees with saved summary")
        hashes[seed] = dict(maximal=control_pin, prior=prior_pin)
    out.mkdir(parents=True, exist_ok=False)
    protocol = te.ROOT / "docs/te_icm_apical_cutoff_protocol.md"
    (out / "registration.json").write_text(json.dumps(dict(
        step=refined.STEP, doses=DOSES, hashes=hashes, reference_pins=refs,
        protocol_sha256=sha256(protocol.read_bytes()).hexdigest(),
        script_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
    ), indent=2))
    results = []
    with ProcessPoolExecutor(8) as pool:
        prefixes = {pool.submit(equal_prefix, seed): seed for seed in te.rm.HISTORIES}
        equal = {prefixes[task]: task.result() for task in as_completed(prefixes)}
        jobs = {
            pool.submit(capture, seed, dose, equal[seed], controls[seed]): (seed, dose)
            for dose in DOSES for seed in te.rm.HISTORIES
        }
        for task in as_completed(jobs):
            seed, dose = jobs[task]
            branch = task.result()
            (out / f"{seed}-{dose:.4f}.json").write_text(json.dumps(branch, allow_nan=False))
            results.append({k: branch[k] for k in ("seed", "step", "fraction", "scores")})
            print(f"finished {seed} f={dose:.4f}", flush=True)
    (out / "summary.json").write_text(json.dumps(sorted(results, key=lambda r: (r["fraction"], r["seed"])), indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("baseline", type=Path)
    parser.add_argument("maximal", type=Path)
    args = parser.parse_args()
    run(args.out, args.baseline, args.maximal)
