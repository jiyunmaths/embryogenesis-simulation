"""Refine the live 28% apical inheritance experiment and measure YAP dwell."""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from hashlib import sha256
import json
import math
from pathlib import Path

from benchmarks import te_icm_asymmetric_inheritance as asym
from benchmarks import te_icm_partial_inheritance as partial
from benchmarks import te_icm_readout as te

STEP, PREVIOUS_STEP, FRACTION = .03125, .0625, .28
FIRST_SPLIT = 6.
CUTOFF = .5


def subinterval(start, end, initial, final, p, below):
    """Intersect one monotone exponential with the chosen side of the cutoff."""
    first = (initial < CUTOFF) == below
    last = (final < CUTOFF) == below
    if first == last:
        return (start, end) if first else None
    cross = start - te.TAU_YAP * math.log((CUTOFF - p) / (initial - p))
    cross = min(end, max(start, cross))
    return (start, cross) if first else (cross, end)


def append_interval(intervals, span):
    if span is None or span[0] == span[1]:
        return
    if intervals and math.isclose(intervals[-1][1], span[0], rel_tol=0., abs_tol=1e-10):
        intervals[-1][1] = span[1]
    else:
        intervals.append(list(span))


def dwell(pair):
    low, paired = [], []
    start = pair["split"]["time"]
    previous = None
    for row in pair["observations"]:
        end = row["t"]
        if not row["continuous_outside"]:
            break
        sides = []
        for daughter, below in (("deprived", True), ("retained", False)):
            final, p = row[f"{daughter}_yap"], row[f"{daughter}_polarity"]
            initial = p + (final - p) * math.exp((end - start) / te.TAU_YAP)
            if previous is not None and not math.isclose(initial, previous[f"{daughter}_yap"], abs_tol=1e-12):
                raise ValueError("Recorded YAP did not follow the held-polarity update")
            sides.append(subinterval(start, end, initial, final, p, below))
        append_interval(low, sides[0])
        if row["n"] == 16 and row["sister_outside"] and (previous is None or previous["sister_outside"]):
            if all(span is not None for span in sides):
                a, b = max(span[0] for span in sides), min(span[1] for span in sides)
                if a < b:
                    append_interval(paired, (a, b))
        start, previous = end, row
    return dict(outside_low=low, paired_exact16=paired, observed_until=start)


def capture(seed, maximal):
    prefix = te.PolarityRecorder(te.rm.params(seed, dt=STEP, end=FIRST_SPLIT))
    result = prefix.run()
    if result["lens_status"] or result["body_surface_area_max"] > 0.:
        raise ValueError("Equal-inheritance control prefix failed numerical checks")
    rows = [
        dict(t=s["t"], addresses=s["addresses"], inner=s["inner"], labels=s["labels"],
             polarity=p.tolist(), outside=exposed.tolist())
        for s, (p, exposed) in zip(result["snapshots"], prefix.inputs, strict=True)
    ]
    if rows[-1]["t"] != FIRST_SPLIT:
        raise ValueError("Control prefix ended at the wrong time")
    run = partial.capture(seed, STEP, FRACTION, {"rows": rows}, maximal)
    for event, pair in zip(run["scores"], run["traces"], strict=True):
        event.update(dwell(pair))
    return run


def run(out, prior, maximal_dir):
    register = json.loads((prior / "registration.json").read_text())
    pins = {path.name: sha256(path.read_bytes()).hexdigest() for path in asym.REFERENCE_FILES}
    if register["reference_pins"] != pins:
        raise ValueError("Previous reference fingerprints changed")
    if sha256(Path(partial.__file__).read_bytes()).hexdigest() != register["script_sha256"]:
        raise ValueError("Previous partial-inheritance implementation changed")
    controls, previous, data_pins = {}, {}, {}
    for seed in te.rm.HISTORIES:
        name = f"{seed}-{PREVIOUS_STEP:g}.json"
        controls[seed], control_pin = partial.load_control(maximal_dir, name, register["controls"][name]["maximal"])
        previous[seed], previous_pin = partial.load_control(prior, f"{seed}-{PREVIOUS_STEP:g}-{FRACTION:.2f}.json", None)
        data_pins[seed] = [control_pin, previous_pin]
    out.mkdir(parents=True, exist_ok=False)
    protocol = te.ROOT / "docs/te_icm_partial_inheritance_refinement_protocol.md"
    (out / "registration.json").write_text(json.dumps(dict(
        step=STEP, fraction=FRACTION, data_pins=data_pins, reference_pins=pins,
        script_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
        protocol_sha256=sha256(protocol.read_bytes()).hexdigest(),
    ), indent=2))
    comparison = []
    with ProcessPoolExecutor(5) as pool:
        tasks = {pool.submit(capture, seed, controls[seed]): seed for seed in te.rm.HISTORIES}
        for task in as_completed(tasks):
            seed = tasks[task]
            current = task.result()
            before = [{"daughter": p["split"]["deprived"], **dwell(p)} for p in previous[seed]["traces"]]
            (out / f"{seed}.json").write_text(json.dumps(current, allow_nan=False))
            comparison.append(dict(seed=seed, refined=current["scores"], prior=before))
            print(f"finished {seed}", flush=True)
    (out / "summary.json").write_text(json.dumps(sorted(comparison, key=lambda r: r["seed"]), indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("prior", type=Path)
    parser.add_argument("maximal", type=Path)
    args = parser.parse_args()
    run(args.out, args.prior, args.maximal)
