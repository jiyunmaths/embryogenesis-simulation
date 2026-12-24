"""Pair a live asymmetric polarity inheritance run with its saved equal control."""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from hashlib import sha256
import json
from pathlib import Path

from benchmarks import te_icm_readout as te


END = 7.5
REFERENCE_FILES = (
    Path(te.__file__),
    te.ROOT / "docs/te_icm_readout_protocol.md",
    Path(te.pb.__file__),
    Path(te.lc.__file__),
    Path(te.rm.__file__),
    Path(te.lc.ref.__file__),
)


class AsymmetricInheritance(te.PolarityRecorder):
    def __init__(self, params):
        super().__init__(params)
        self.splits = []

    def divide(self, plan, addresses, batch, sites, vols, amounts, rates, pol, fit, normals, offsets, fluids):
        result = super().divide(plan, addresses, batch, sites, vols, amounts, rates, pol, fit, normals, offsets, fluids)
        new_addresses, _, _, _, _, new_pol, new_fit = result
        if len(batch[0]) != 3:
            return result
        exterior = new_fit["walls"]
        fractions = exterior / (exterior + new_fit["areas"].sum(axis=1))
        time = self.snapshots[-1]["t"]
        for mother in batch:
            index = addresses.index(mother)
            if fit["walls"][index] <= 1e-7:
                continue
            sisters = [new_addresses.index(mother + suffix) for suffix in ("0", "1")]
            deprived, retained = sorted(sisters, key=fractions.__getitem__)
            if fractions[retained] == fractions[deprived]:
                continue
            new_pol[deprived] = 0.
            self.splits.append(dict(
                time=time, mother=mother, deprived=new_addresses[deprived],
                retained=new_addresses[retained], mother_polarity=float(pol[index]),
                deprived_outside=bool(exterior[deprived] > 1e-7),
                deprived_fraction=float(fractions[deprived]), retained_fraction=float(fractions[retained]),
            ))
        return result


def track(splits, rows, markers):
    panel = []
    for split in splits:
        lost, kept = split["deprived"], split["retained"]
        observation = []
        continuous = True
        for row, scores in zip(rows, markers, strict=True):
            if lost not in row["addresses"]:
                continue
            i, j = (row["addresses"].index(a) for a in (lost, kept))
            continuous &= row["outside"][i] and not row["inner"][i]
            observation.append(dict(
                t=row["t"], n=len(row["addresses"]), continuous_outside=continuous,
                sister_outside=not row["inner"][j],
                deprived_yap=scores["yap"][i], retained_yap=scores["yap"][j],
                deprived_polarity=row["polarity"][i], retained_polarity=row["polarity"][j],
            ))
        if not observation:
            raise ValueError(f"Missing daughter track for {lost}")
        panel.append(dict(split=split, observations=observation))
    return panel


def score(panel, cutoff):
    events = []
    for pair in panel:
        outside = [row for row in pair["observations"] if row["continuous_outside"]]
        low = [row for row in outside if row["deprived_yap"] < cutoff]
        exact16 = [row for row in low if row["n"] == 16 and row["sister_outside"]
                   and row["retained_yap"] >= cutoff]
        events.append(dict(
            daughter=pair["split"]["deprived"],
            minimum_outside=min((row["deprived_yap"] for row in outside), default=None),
            first_low_outside=low[0]["t"] if low else None,
            first_primary=exact16[0]["t"] if exact16 else None,
            endpoint_primary=bool(exact16 and exact16[-1]["t"] == END),
            primary_samples=len(exact16),
        ))
    return events


def capture(seed, step, control):
    model = AsymmetricInheritance(te.rm.params(seed, dt=step, end=END))
    result = model.run()
    if result["lens_status"] or result["body_surface_area_max"] > 0.:
        raise ValueError("Asymmetric reference prefix failed its numerical checks")
    rows = [
        dict(t=s["t"], addresses=s["addresses"], inner=s["inner"], labels=s["labels"],
             polarity=p.tolist(), outside=exposed.tolist())
        for s, (p, exposed) in zip(result["snapshots"], model.inputs, strict=True)
    ]
    equal = [r for r in control["rows"] if r["t"] <= END]
    if not rows or not equal or rows[-1]["t"] != END or equal[-1]["t"] != END:
        raise ValueError("Missing endpoint")
    first = min((split["time"] for split in model.splits), default=END)
    if [r for r in rows if r["t"] <= first] != [r for r in equal if r["t"] <= first]:
        raise ValueError("Branches diverged before the first changed division")
    traces = {}
    for name, branch in (("equal", equal), ("asymmetric", rows)):
        traces[name] = track(model.splits, branch, te.replay(branch, "polarity"))
    return dict(seed=seed, step=step, traces=traces,
                scores={name: {f"{cut:g}": score(panel, cut) for cut in te.CUTS}
                        for name, panel in traces.items()})


def run(out, baseline):
    registration = json.loads((baseline / "registration.json").read_text())
    pins = {path.name: sha256(path.read_bytes()).hexdigest() for path in REFERENCE_FILES}
    if registration["pins"] != pins:
        raise ValueError("Equal-inheritance reference fingerprints changed")
    jobs = {}
    for step in te.STEPS:
        for seed in te.rm.HISTORIES:
            path = baseline / f"{seed}-{step:g}.json"
            payload = path.read_bytes()
            jobs[seed, step] = (json.loads(payload), sha256(payload).hexdigest())
            if (jobs[seed, step][0]["seed"], jobs[seed, step][0]["step"]) != (seed, step):
                raise ValueError(f"Equal-inheritance control mismatch in {path}")
    out.mkdir(parents=True, exist_ok=False)
    protocol = te.ROOT / "docs/te_icm_asymmetric_inheritance_protocol.md"
    (out / "registration.json").write_text(json.dumps(dict(
        equal_baseline=str(baseline), end=END, reference_pins=pins,
        protocol_sha256=sha256(protocol.read_bytes()).hexdigest(),
        script_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
        equal_data_sha256={f"{seed}-{step:g}.json": pin for (seed, step), (_, pin) in jobs.items()},
    ), indent=2))
    summary = []
    with ProcessPoolExecutor(3) as pool:
        tasks = {pool.submit(capture, seed, step, value[0]): (seed, step)
                 for (seed, step), value in jobs.items()}
        for task in as_completed(tasks):
            seed, step = tasks[task]
            raw = task.result()
            (out / f"{seed}-{step:g}.json").write_text(json.dumps(raw, allow_nan=False))
            summary.append({k: raw[k] for k in ("seed", "step", "scores")})
            print(f"finished {seed} at dt={step}", flush=True)
    (out / "summary.json").write_text(json.dumps(sorted(summary, key=lambda r: (r["step"], r["seed"])), indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("baseline", type=Path)
    args = parser.parse_args()
    run(args.out, args.baseline)
