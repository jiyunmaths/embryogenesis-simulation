"""Track guided sister pairs to 32 cells with an evolving-polarity marker readout."""
import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from hashlib import sha256
import json
import math
from pathlib import Path

from benchmarks import te_icm_guided_cleavage as guide


AP, TE = guide.ap, guide.TE
ORIGIN, END = 7.5, 9.5
MARKER_RATE = 1. / TE.TAU_CDX2
ENDPOINTS = ("cdx2_low", "inner", "ever_inside32")


def exponential_integral(rate, other, h):
    gap = abs(rate - other)
    weight = -math.expm1(-gap * h) / gap if gap else h
    return math.exp(-min(rate, other) * h) * weight


def markers(y, c, p0, p1, h, outside):
    final_y, _ = AP.integrate(y, p0, p1, h, outside)
    equilibrium = float(outside)
    if not outside:
        k = TE.lc.ref.K_DEPOL
    elif p0 == 1.:
        k = 0.
    else:
        k = -math.log((1. - p1) / (1. - p0)) / h
    lam = 1. / TE.TAU_YAP
    b = (p0 - equilibrium) * lam / (lam - k)
    a = y - equilibrium - b
    mu = MARKER_RATE
    final_c = (equilibrium + (c - equilibrium) * math.exp(-mu * h)
               + mu * (a * exponential_integral(lam, mu, h) + b * exponential_integral(k, mu, h)))
    return final_y, final_c


def replay(rows, divisions):
    births = {a: p for event in divisions
              for a, p in zip(event["daughters"], event["born_polarity"], strict=True)}
    state = {"": (1., 0., 0.)}
    start = 0.
    result = {}
    for row in rows:
        end = row["t"]
        new = {}
        for address, p, outside in zip(row["addresses"], row["polarity"], row["outside"], strict=True):
            y, c, p0 = state[address if address in state else address[:-1]]
            if address not in state:
                p0 = births.get(address, p0)
            if start >= TE.COMPACTION:
                y, c = markers(y, c, p0, p, end - start, outside)
            new[address] = (y, c, p)
        if end >= ORIGIN:
            result[end] = {a: dict(yap=new[a][0], cdx2=new[a][1], inner=inner)
                           for a, inner in zip(row["addresses"], row["inner"], strict=True)}
        state, start = new, end
    return result


def capture(seed, strength, archived):
    model = guide.GuidedRecorder(TE.rm.params(seed, dt=AP.STEP, end=END), "patch", strength)
    result = model.run()
    if result["lens_status"] or result["body_surface_area_max"] > 0.:
        raise ValueError("Extended branch failed reference numerical checks")
    rows = [
        dict(t=s["t"], addresses=s["addresses"], inner=s["inner"], labels=s["labels"],
             polarity=p.tolist(), outside=e.tolist())
        for s, (p, e) in zip(result["snapshots"], model.inputs, strict=True)
    ]
    if model.divisions != archived["divisions"]:
        raise ValueError("Extended branch changed the original sister assignments")
    early = AP.replay(model.divisions, [r for r in rows if r["t"] <= ORIGIN])
    saved = [{k: v for k, v in r.items() if k != "first_buried_sample"} for r in archived["tracks"]]
    if early != saved:
        raise ValueError("Extended branch changed the original sister tracks")
    snapshots = replay(rows, model.divisions)
    final = snapshots[END]
    if len(final) != 32 or len(snapshots[ORIGIN]) != 16:
        raise ValueError("Missing exact-stage observations")
    records = []
    for track in early:
        mom = track["cell"]
        origin = snapshots[ORIGIN][mom]
        for address in (mom + "0", mom + "1"):
            record = dict(final[address])
            events = [t for t, snap in snapshots.items() if len(snap) == 32 and snap[address]["inner"]]
            record.update(dict(seed=seed, strength=strength, cell=address, mother=mom,
                               sister=track["sister"], paired_low=bool(track["paired16"]),
                               early_low=bool(track["low16"]), birth=track["birth"],
                               early_inner=origin["inner"], early_yap=origin["yap"],
                               early_cdx2=origin["cdx2"], cdx2_low=record["cdx2"] < .5,
                               ever_inside32=bool(events), first_inside32=min(events, default=None)))
            records.append(record)
    return dict(seed=seed, strength=strength, records=records, snapshots=snapshots)


def forecast(records, endpoint):
    scores = []
    for seed in TE.rm.HISTORIES:
        training = [r for r in records if r["seed"] != seed]
        position, joint = defaultdict(list), defaultdict(list)
        for row in training:
            p = row["early_inner"]
            position[p].append(row[endpoint])
            joint[p, row["early_low"]].append(row[endpoint])
        for row in records:
            if row["seed"] != seed:
                continue
            p = row["early_inner"]
            marginal = position[p] or [r[endpoint] for r in training]
            conditional = joint[p, row["early_low"]] or marginal
            a = (sum(marginal) + .5) / (len(marginal) + 1.)
            b = (sum(conditional) + .5) / (len(conditional) + 1.)
            scores.append(dict(seed=seed, cell=row["cell"], true=row[endpoint],
                               position=a, position_yap=b))
    return scores


def run(out, baseline):
    register = json.loads((baseline / "registration.json").read_text())
    if register["script_sha256"] != sha256(Path(guide.__file__).read_bytes()).hexdigest():
        raise ValueError("Archived guided-cleavage implementation changed")
    sources, pins = {}, {}
    for strength in guide.STRENGTHS:
        for seed in TE.rm.HISTORIES:
            name = f"{seed}-{strength:g}-patch.json"
            payload = (baseline / name).read_bytes()
            planted = json.loads(payload)
            if (planted["seed"], planted["strength"], planted["arm"]) != (seed, strength, "patch"):
                raise ValueError("Archived guided-cleavage branch metadata changed")
            sources[seed, strength] = planted
            pins[name] = sha256(payload).hexdigest()
    out.mkdir(parents=True, exist_ok=False)
    protocol = TE.ROOT / "docs/te_icm_sister_followthrough_protocol.md"
    (out / "registration.json").write_text(json.dumps(dict(
        origin=ORIGIN, end=END, dt=AP.STEP, input_pins=pins,
        protocol_sha256=sha256(protocol.read_bytes()).hexdigest(),
        script_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
    ), indent=2))
    records = []
    with ProcessPoolExecutor(8) as pool:
        tasks = {pool.submit(capture, seed, strength, source): (seed, strength)
                 for (seed, strength), source in sources.items()}
        for task in as_completed(tasks):
            seed, strength = tasks[task]
            run_result = task.result()
            (out / f"{seed}-{strength:g}.json").write_text(json.dumps(run_result, allow_nan=False))
            records.extend(run_result["records"])
            print(f"finished {seed} {strength:g}", flush=True)
    records.sort(key=lambda r: (r["strength"], r["seed"], r["cell"]))
    predictions = {f"{s:g}": {endpoint: forecast([r for r in records if r["strength"] == s], endpoint)
                              for endpoint in ENDPOINTS} for s in guide.STRENGTHS}
    (out / "summary.json").write_text(json.dumps(dict(records=records, predictions=predictions), indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("baseline", type=Path)
    args = parser.parse_args()
    run(args.out, args.baseline)
