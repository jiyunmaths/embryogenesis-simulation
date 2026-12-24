"""Swap one guided-cleavage pair per branch and measure internalization."""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from benchmarks import te_icm_polarity_swap as swap


class SinglePair(swap.guide.GuidedRecorder):
    def __init__(self, params, strength, target, archive):
        super().__init__(params, "patch", strength)
        self.target = target
        self.archive = {d["mother"]: d for d in archive}
        self.applied = False

    def divide(self, plan, addresses, batch, sites, vols, amounts, rates, pol, fit, normals, offsets, fluids):
        result = super().divide(plan, addresses, batch, sites, vols, amounts, rates, pol, fit, normals, offsets, fluids)
        if self.applied or len(batch[0]) != 3:
            return result
        events = self.divisions[-len(batch):]
        if any(d != self.archive[d["mother"]] for d in events):
            raise ValueError("The division geometry or native polarity changed before intervention")
        if self.target["mother"] not in batch:
            return result
        event = next(d for d in events if d["mother"] == self.target["mother"])
        new, positions, _, _, _, polarity, _ = result
        indices = [new.index(a) for a in event["daughters"]]
        if (event["birth"] != self.target["birth"] or positions[indices].tolist() != self.target["centers"]
                or polarity[indices].tolist() != self.target["native_polarity"]):
            raise ValueError("Selected pair does not match archived birth placement and polarity")
        old = polarity.copy()
        polarity[indices] = old[indices[::-1]]
        untouched = np.ones(len(new), dtype=bool)
        untouched[indices] = False
        np.testing.assert_array_equal(polarity[untouched], old[untouched])
        event["born_polarity"] = polarity[indices].tolist()
        self.applied = True
        return result


def capture(seed, strength, target, archived):
    model = SinglePair(swap.TE.rm.params(seed, dt=swap.AP.STEP, end=swap.END), strength, target, archived)
    result = model.run()
    last = result["snapshots"][-1]
    if not model.applied or last["t"] != swap.END or len(last["addresses"]) != 32:
        raise ValueError("Incomplete single-pair intervention")
    final = dict(zip(last["addresses"], last["inner"], strict=True))
    sisters = target["daughters"]
    endpoint = [sum(final[a + b] for b in ("0", "1")) for a in sisters]
    first = [next((s["t"] for s in result["snapshots"] if s["t"] > target["birth"] and any(
        inner and address.startswith(a) for address, inner in zip(s["addresses"], s["inner"], strict=True))), None)
        for a in sisters]
    quality = dict(lens_status=result["lens_status"], surface_area_max=result["body_surface_area_max"])
    return dict(seed=seed, strength=strength, birth=target["birth"], mother=target["mother"],
                sisters=sisters, inward=target["inward"], control_inside=target["control_inside"],
                batch_inside=target["swap_inside"], single_inside=endpoint, first_inside=first, quality=quality)


def run(out, guided, batch_dir):
    registration = json.loads((batch_dir / "registration.json").read_text())
    if registration["script_sha256"] != sha256(Path(swap.__file__).read_bytes()).hexdigest():
        raise ValueError("Archived swap runner changed")
    sources, pins = [], {}
    summary = json.loads((batch_dir / "summary.json").read_text())
    archived_summary = {(r["seed"], r["strength"], r["birth"]): r for r in summary["complete"]}
    for seed in swap.TE.rm.HISTORIES:
        for strength in swap.guide.STRENGTHS:
            name = f"{seed}-{strength:g}-patch.json"
            archive_bytes = (guided / name).read_bytes()
            pins[name] = sha256(archive_bytes).hexdigest()
            archive = json.loads(archive_bytes)["divisions"]
            for birth in swap.BATCHES:
                name = f"{seed}-{strength:g}-{birth:g}.json"
                batch_bytes = (batch_dir / name).read_bytes()
                pins[name] = sha256(batch_bytes).hexdigest()
                batch = json.loads(batch_bytes)
                if batch != archived_summary[seed, strength, birth]:
                    raise ValueError("Batch file differs from its saved summary")
                for target in batch["pairs"]:
                    i = target["inward"]
                    if all(target["born_outside"]) and target["native_polarity"][i] < target["native_polarity"][1-i]:
                        sources.append((seed, strength, target, archive))
    if len(sources) != 78:
        raise ValueError("Eligible cohort differs from the registered 78 pairs")
    out.mkdir(parents=True, exist_ok=False)
    protocol = swap.TE.ROOT / "docs/te_icm_single_pair_swap_protocol.md"
    (out / "registration.json").write_text(json.dumps(dict(
        pairs=len(sources), pins=pins, step=swap.AP.STEP, end=swap.END,
        script_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
        protocol_sha256=sha256(protocol.read_bytes()).hexdigest(),
    ), indent=2))
    complete, failures = [], []
    with ProcessPoolExecutor(10) as pool:
        tasks = {pool.submit(capture, *args): (args[0], args[1], args[2]["mother"]) for args in sources}
        for task in as_completed(tasks):
            seed, strength, mother = tasks[task]
            key = f"{seed}-{strength:g}-{mother}"
            try:
                item = task.result()
            except Exception as exc:
                failure = dict(seed=seed, strength=strength, mother=mother, error=str(exc))
                failures.append(failure)
                (out / f"error-{key}.json").write_text(json.dumps(failure))
                print(f"failed {key}: {exc}", flush=True)
                continue
            (out / f"{key}.json").write_text(json.dumps(item, allow_nan=False))
            complete.append(item)
            print(f"finished {key}", flush=True)
    (out / "summary.json").write_text(json.dumps(dict(complete=complete, failed=failures), indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("guided", type=Path)
    parser.add_argument("batch_dir", type=Path)
    args = parser.parse_args()
    run(args.out, args.guided, args.batch_dir)
