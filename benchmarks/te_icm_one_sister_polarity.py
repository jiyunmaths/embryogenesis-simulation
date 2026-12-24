"""Split the polarity swap into one-cell interventions at fixed birth geometry."""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from benchmarks import te_icm_single_pair_swap as previous


SWAP = previous.swap
ARMS = ("raise_inward", "lower_outward")


class OneSister(previous.SinglePair):
    def __init__(self, params, strength, target, archive, arm):
        super().__init__(params, strength, target, archive)
        self.intervention = arm

    def divide(self, plan, addresses, batch, sites, vols, amounts, rates, pol, fit, normals, offsets, fluids):
        already_applied = self.applied
        result = super().divide(plan, addresses, batch, sites, vols, amounts, rates, pol, fit, normals, offsets, fluids)
        if self.applied and not already_applied:
            # Restore the untouched sister before the live solver receives the newborn state.
            inward = self.target["inward"]
            changed = inward if self.intervention == "raise_inward" else 1 - inward
            untouched = 1 - changed
            new, _, _, _, _, polarity, _ = result
            indices = [new.index(a) for a in self.target["daughters"]]
            native = self.target["native_polarity"]
            polarity[indices[untouched]] = native[untouched]
            expected = list(native)
            expected[changed] = native[untouched]
            np.testing.assert_array_equal(polarity[indices], expected)
            event = next(d for d in self.divisions[-len(batch):] if d["mother"] == self.target["mother"])
            event["born_polarity"] = polarity[indices].tolist()
            self.assigned = expected
        return result


def capture(seed, strength, target, archive, arm, controls):
    model = OneSister(SWAP.TE.rm.params(seed, dt=SWAP.AP.STEP, end=SWAP.END), strength, target, archive, arm)
    result = model.run()
    last = result["snapshots"][-1]
    if not model.applied or last["t"] != SWAP.END or len(last["addresses"]) != 32:
        raise ValueError("Incomplete one-sister intervention")
    final = dict(zip(last["addresses"], last["inner"], strict=True))
    sisters = target["daughters"]
    inside = [sum(final[a + b] for b in ("0", "1")) for a in sisters]
    ever = [any(inner and address.startswith(a) for s in result["snapshots"] if s["t"] > target["birth"]
                for address, inner in zip(s["addresses"], s["inner"], strict=True)) for a in sisters]
    return dict(
        seed=seed, strength=strength, birth=target["birth"], mother=target["mother"], arm=arm,
        inward=target["inward"], inside=inside, ever_inside=ever, assigned=model.assigned,
        control_inside=controls["control_inside"], full_swap_inside=controls["single_inside"],
        quality=dict(lens_status=result["lens_status"], surface_area_max=result["body_surface_area_max"]),
    )


def run(out, guided, batch_dir, single_dir):
    registered = json.loads((single_dir / "registration.json").read_text())
    if registered["script_sha256"] != sha256(Path(previous.__file__).read_bytes()).hexdigest():
        raise ValueError("Archived single-pair implementation changed")
    scored = json.loads((single_dir / "summary.json").read_text())
    if scored["failed"] or len(scored["complete"]) != 78:
        raise ValueError("Missing archived paired controls")
    controls = {(r["seed"], r["strength"], r["mother"]): r for r in scored["complete"]}
    sources = []
    for seed in SWAP.TE.rm.HISTORIES:
        for strength in SWAP.guide.STRENGTHS:
            name = f"{seed}-{strength:g}-patch.json"
            raw = (guided / name).read_bytes()
            if sha256(raw).hexdigest() != registered["pins"][name]:
                raise ValueError("Archived birth branch changed")
            archive = json.loads(raw)["divisions"]
            for birth in SWAP.BATCHES:
                name = f"{seed}-{strength:g}-{birth:g}.json"
                raw = (batch_dir / name).read_bytes()
                if sha256(raw).hexdigest() != registered["pins"][name]:
                    raise ValueError("Archived target definition changed")
                for target in json.loads(raw)["pairs"]:
                    key = (seed, strength, target["mother"])
                    if key in controls:
                        control = controls[key]
                        if control != json.loads((single_dir / f"{seed}-{strength:g}-{target['mother']}.json").read_text()):
                            raise ValueError("Archived single-pair data differ from summary")
                        sources.extend((seed, strength, target, archive, a, control) for a in ARMS)
    if len(sources) != 156:
        raise ValueError("Missing paired arms")
    out.mkdir(parents=True, exist_ok=False)
    protocol = SWAP.TE.ROOT / "docs/te_icm_one_sister_polarity_protocol.md"
    (out / "registration.json").write_text(json.dumps(dict(
        arms=ARMS, runs=len(sources), dt=SWAP.AP.STEP, end=SWAP.END,
        control_sha256=sha256((single_dir / "summary.json").read_bytes()).hexdigest(),
        script_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
        protocol_sha256=sha256(protocol.read_bytes()).hexdigest(),
    ), indent=2))
    results, failures = [], []
    with ProcessPoolExecutor(10) as executor:
        jobs = {executor.submit(capture, *source): (source[0], source[1], source[2]["mother"], source[4])
                for source in sources}
        for task in as_completed(jobs):
            seed, strength, mother, arm = jobs[task]
            name = f"{seed}-{strength:g}-{mother}-{arm}"
            try:
                result = task.result()
            except Exception as exc:
                failure = dict(seed=seed, strength=strength, mother=mother, arm=arm, error=str(exc))
                failures.append(failure)
                (out / f"error-{name}.json").write_text(json.dumps(failure))
                print(f"failed {name}: {exc}", flush=True)
                continue
            (out / f"{name}.json").write_text(json.dumps(result, allow_nan=False))
            results.append(result)
            print(f"finished {name}", flush=True)
    (out / "summary.json").write_text(json.dumps(dict(complete=results, failed=failures), indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("out", "guided", "batch_dir", "single_dir"):
        parser.add_argument(name, type=Path)
    run(**vars(parser.parse_args()))
