"""Live partial apical inheritance ladder against matched archived controls."""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from hashlib import sha256
import json
from pathlib import Path

from benchmarks import te_icm_asymmetric_inheritance as asym
from benchmarks import te_icm_readout as te


DOSES = {
    .125: (.17, .18, .19, .21, .22, .23),
    .0625: (.19, .20, .21, .22, .27, .28, .29, .30),
}


class PartialInheritance(asym.AsymmetricInheritance):
    def __init__(self, params, fraction):
        super().__init__(params)
        self.fraction = fraction

    def divide(self, *args):
        previous = len(self.splits)
        result = super().divide(*args)
        addresses, _, _, _, _, polarity, _ = result
        for split in self.splits[previous:]:
            polarity[addresses.index(split["deprived"])] = self.fraction * split["mother_polarity"]
        return result


def capture(seed, step, fraction, baseline, maximal):
    model = PartialInheritance(te.rm.params(seed, dt=step, end=asym.END), fraction)
    result = model.run()
    if result["lens_status"] or result["body_surface_area_max"] > 0.:
        raise ValueError("Live run failed its numerical checks")
    rows = [
        dict(t=s["t"], addresses=s["addresses"], inner=s["inner"], labels=s["labels"],
             polarity=p.tolist(), outside=exposed.tolist())
        for s, (p, exposed) in zip(result["snapshots"], model.inputs, strict=True)
    ]
    expected = [(p["split"]["deprived"], p["split"]["time"]) for p in maximal["traces"]["asymmetric"]]
    actual = [(s["deprived"], s["time"]) for s in model.splits]
    if actual != expected or rows[-1]["t"] != asym.END:
        raise ValueError("Daughter addresses, division clock or endpoint changed")
    first = min(s["time"] for s in model.splits)
    if [r for r in rows if r["t"] <= first] != [r for r in baseline["rows"] if r["t"] <= first]:
        raise ValueError("Live branch diverged before intervention")
    panel = asym.track(model.splits, rows, te.replay(rows, "polarity"))
    outcomes = asym.score(panel, .5)
    for event, pair in zip(outcomes, panel, strict=True):
        event["birth"] = pair["split"]["time"]
        event["exposed_through_end"] = pair["observations"][-1]["continuous_outside"]
        event["min_yap_exact16"] = min(
            (r["deprived_yap"] for r in pair["observations"] if r["n"] == 16 and r["continuous_outside"]),
            default=None,
        )
    return dict(seed=seed, step=step, fraction=fraction, scores=outcomes, traces=panel)


def load_control(folder, name, pin):
    payload = (folder / name).read_bytes()
    if pin is not None and sha256(payload).hexdigest() != pin:
        raise ValueError(f"Control fingerprint changed in {name}")
    return json.loads(payload), sha256(payload).hexdigest()


def run(out, equal_dir, maximal_dir):
    registered = json.loads((maximal_dir / "registration.json").read_text())
    refs = {path.name: sha256(path.read_bytes()).hexdigest() for path in asym.REFERENCE_FILES}
    if registered["reference_pins"] != refs:
        raise ValueError("Reference implementation changed")
    if registered["script_sha256"] != sha256(Path(asym.__file__).read_bytes()).hexdigest():
        raise ValueError("Maximal-inheritance implementation changed")
    controls = {}
    pins = {}
    for step in DOSES:
        for seed in te.rm.HISTORIES:
            name = f"{seed}-{step:g}.json"
            equal, equal_pin = load_control(equal_dir, name, registered["equal_data_sha256"][name])
            maximal, maximal_pin = load_control(maximal_dir, name, None)
            if (maximal["seed"], maximal["step"]) != (seed, step):
                raise ValueError("Maximal-control mismatch")
            controls[seed, step] = (equal, maximal)
            pins[name] = dict(equal=equal_pin, maximal=maximal_pin)
    out.mkdir(parents=True, exist_ok=False)
    protocol = te.ROOT / "docs/te_icm_partial_inheritance_protocol.md"
    (out / "registration.json").write_text(json.dumps(dict(
        doses=DOSES, controls=pins, reference_pins=refs, end=asym.END,
        protocol_sha256=sha256(protocol.read_bytes()).hexdigest(),
        script_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
    ), indent=2))
    summary = []
    with ProcessPoolExecutor(8) as pool:
        tasks = {
            pool.submit(capture, seed, step, dose, *controls[seed, step]): (seed, step, dose)
            for step, doses in DOSES.items() for dose in doses for seed in te.rm.HISTORIES
        }
        for task in as_completed(tasks):
            seed, step, dose = tasks[task]
            result = task.result()
            (out / f"{seed}-{step:g}-{dose:.2f}.json").write_text(json.dumps(result, allow_nan=False))
            summary.append({k: result[k] for k in ("seed", "step", "fraction", "scores")})
            print(f"finished {seed} dt={step:g} f={dose:.2f}", flush=True)
    (out / "summary.json").write_text(json.dumps(
        sorted(summary, key=lambda r: (r["step"], r["fraction"], r["seed"])), indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("equal", type=Path)
    parser.add_argument("maximal", type=Path)
    args = parser.parse_args()
    run(args.out, args.equal, args.maximal)
