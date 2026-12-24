"""Swap newborn polarity after an otherwise unmodified guided birth."""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from benchmarks import te_icm_guided_cleavage as guide
from benchmarks import te_icm_sister_followthrough as follow


TE, AP = guide.TE, guide.ap
BATCHES = (6., 6.75)
END = follow.END


class SwapRecorder(guide.GuidedRecorder):
    def __init__(self, params, strength, time, archive):
        super().__init__(params, "patch", strength)
        self.swap_time = time
        self.archive = {d["mother"]: d for d in archive}
        self.swaps = []

    def divide(self, plan, addresses, batch, sites, vols, amounts, rates, pol, fit, normals, offsets, fluids):
        result = super().divide(plan, addresses, batch, sites, vols, amounts, rates, pol, fit, normals, offsets, fluids)
        if len(batch[0]) != 3 or self.divisions[-1]["birth"] > self.swap_time:
            return result
        new, positions, _, _, _, polarity, _ = result
        for event in self.divisions[-len(batch):]:
            mother = event["mother"]
            if event != self.archive[mother]:
                raise ValueError(f"Birth geometry or native inheritance changed before swap for {mother}")
            if event["birth"] != self.swap_time:
                continue
            i = addresses.index(mother)
            daughters = event["daughters"]
            indices = [new.index(a) for a in daughters]
            centers = positions[indices]
            radius = np.linalg.norm(centers, axis=1)
            _, cap_axis = AP.exterior_surface(i, sites, fit, normals, offsets)
            native = polarity[indices].copy()
            polarity[indices] = native[::-1]
            event["born_polarity"] = polarity[indices].tolist()
            self.swaps.append(dict(
                mother=mother, daughters=daughters, birth=event["birth"], centers=centers.tolist(),
                center_distance=radius.tolist(), apical_projection=(centers @ cap_axis).tolist(),
                inward=int(np.argmin(radius)), born_outside=event["birth_outside"],
                native_polarity=native.tolist(), swapped_polarity=event["born_polarity"],
            ))
        return result


def capture(seed, strength, time, archived_birth, archived_32):
    model = SwapRecorder(TE.rm.params(seed, dt=AP.STEP, end=END), strength, time, archived_birth["divisions"])
    result = model.run()
    rows = [
        dict(t=s["t"], addresses=s["addresses"], inner=s["inner"], labels=s["labels"],
             polarity=p.tolist(), outside=e.tolist())
        for s, (p, e) in zip(result["snapshots"], model.inputs, strict=True)
    ]
    if len(model.swaps) != 4 or rows[-1]["t"] != END or len(rows[-1]["addresses"]) != 32:
        raise ValueError("Missing swapped births or 32-cell endpoint")
    replayed = {r["cell"]: r for r in AP.replay(model.divisions, [r for r in rows if r["t"] <= follow.ORIGIN])}
    archived_yap = {r["cell"]: r for r in archived_birth["tracks"]}
    old = archived_32["records"]
    final = dict(zip(rows[-1]["addresses"], rows[-1]["inner"], strict=True))
    for event in model.swaps:
        siblings = event["daughters"]
        control = [sum(r["inner"] for r in old if r["mother"] == sister) for sister in siblings]
        swapped = [sum(final[sister + b] for b in ("0", "1")) for sister in siblings]
        inside = [next((r["t"] for r in rows if r["t"] > time and any(
            inner and a.startswith(sister) for a, inner in zip(r["addresses"], r["inner"], strict=True))), None)
                  for sister in siblings]
        event.update(control_inside=control, swap_inside=swapped, swap_first_inside=inside,
                     control_yap_low=[bool(archived_yap[a]["low16"]) for a in siblings],
                     swap_yap_low=[bool(replayed[a]["low16"]) for a in siblings])
    quality = dict(lens_status=result["lens_status"], surface_area_max=result["body_surface_area_max"])
    return dict(seed=seed, strength=strength, birth=time, quality=quality, pairs=model.swaps)


def run(out, birth_archive, follow_archive):
    register = json.loads((follow_archive / "registration.json").read_text())
    if register["script_sha256"] != sha256(Path(follow.__file__).read_bytes()).hexdigest():
        raise ValueError("Archived 32-cell runner changed")
    sources, pins = {}, {}
    for strength in guide.STRENGTHS:
        for seed in TE.rm.HISTORIES:
            key = f"{seed}-{strength:g}"
            origin = (birth_archive / f"{key}-patch.json").read_bytes()
            if sha256(origin).hexdigest() != register["input_pins"][f"{key}-patch.json"]:
                raise ValueError("Archived birth branch changed")
            final = (follow_archive / f"{key}.json").read_bytes()
            sources[seed, strength] = (json.loads(origin), json.loads(final))
            pins[key] = sha256(final).hexdigest()
    out.mkdir(parents=True, exist_ok=False)
    protocol = TE.ROOT / "docs/te_icm_polarity_swap_protocol.md"
    (out / "registration.json").write_text(json.dumps(dict(
        dt=AP.STEP, batches=BATCHES, endpoint=END, control_pins=pins,
        protocol_sha256=sha256(protocol.read_bytes()).hexdigest(),
        script_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
    ), indent=2))
    completed, failed = [], []
    with ProcessPoolExecutor(8) as pool:
        tasks = {pool.submit(capture, seed, strength, time, *source): (seed, strength, time)
                 for (seed, strength), source in sources.items() for time in BATCHES}
        for task in as_completed(tasks):
            seed, strength, time = tasks[task]
            try:
                result = task.result()
            except Exception as exc:
                failed.append(dict(seed=seed, strength=strength, birth=time, error=str(exc)))
                print(f"failed {seed} tilt={strength:g} batch={time:g}: {exc}", flush=True)
                continue
            (out / f"{seed}-{strength:g}-{time:g}.json").write_text(json.dumps(result, allow_nan=False))
            completed.append(result)
            print(f"finished {seed} tilt={strength:g} batch={time:g}", flush=True)
    (out / "summary.json").write_text(json.dumps(dict(complete=completed, failed=failed), indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("birth_archive", type=Path)
    parser.add_argument("follow_archive", type=Path)
    args = parser.parse_args()
    run(args.out, args.birth_archive, args.follow_archive)
