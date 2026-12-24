"""Isolate the sign of polarity-dependent wall tension at fixed birth geometry."""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from benchmarks import te_icm_single_pair_swap as single


SWAP = single.swap
RULES = ("reversed", "flat")
FORECASTS = {"flat_trajectory_identity": .99, "reversed_reduces_inward": .65,
             "reversed_swap_outward_not_more_than_inward": .80}


class SignOnly(single.SinglePair):
    def __init__(self, params, strength, target, archive, rule, exchange):
        super().__init__(params, strength, target, archive)
        self.rule = rule
        self.exchange = exchange
        self.motion_hash = sha256()

    def divide(self, plan, addresses, batch, sites, vols, amounts, rates, pol, fit, normals, offsets, fluids):
        applied = self.applied
        result = super().divide(plan, addresses, batch, sites, vols, amounts, rates, pol, fit, normals, offsets, fluids)
        if self.applied and not applied and not self.exchange:
            new, _, _, _, _, polarity, _ = result
            indices = [new.index(a) for a in self.target["daughters"]]
            polarity[indices] = self.target["native_polarity"]
            event = next(d for d in self.divisions[-len(batch):] if d["mother"] == self.target["mother"])
            event["born_polarity"] = polarity[indices].tolist()
        return result

    def move(self, sites, volume, fit, current_affine, strain, contact, fluid, rho, pol, dt, dry_volume):
        felt = pol
        if self.applied:
            felt = 1. - pol if self.rule == "reversed" else np.full_like(pol, .5)
        # Keep the recorder's polarity inputs physical. Only mechanics receives felt polarity.
        self.inputs.append((pol.copy(), fit["walls"] > 1e-7))
        output = SWAP.AP.te.pb.BodyCavity.move(
            self, sites, volume, fit, current_affine, strain, contact, fluid, rho, felt, dt, dry_volume)
        self.motion_hash.update(np.ascontiguousarray(output[0]).tobytes())
        return output


def capture(seed, strength, target, archive, rule, exchange):
    model = SignOnly(SWAP.TE.rm.params(seed, dt=SWAP.AP.STEP, end=SWAP.END),
                     strength, target, archive, rule, exchange)
    result = model.run()
    last = result["snapshots"][-1]
    if not model.applied or last["t"] != SWAP.END or last["n"] != 32:
        raise ValueError("Incomplete intervention or 32-cell endpoint")
    if result["lens_status"] or result["body_surface_area_max"] > 0.:
        raise ValueError("Reference hydraulic checks failed")
    if any(s["water"] != 0. for s in result["snapshots"]):
        raise ValueError("Sign-only experiment unexpectedly included cavity fluid")
    final = dict(zip(last["addresses"], last["inner"], strict=True))
    inside = [sum(final[a + b] for b in ("0", "1")) for a in target["daughters"]]
    ever = [any(inner and address.startswith(a) for s in result["snapshots"] if s["t"] > target["birth"]
                for address, inner in zip(s["addresses"], s["inner"], strict=True))
            for a in target["daughters"]]
    chemistry = sha256()
    for s in result["snapshots"]:
        chemistry.update(json.dumps([s["addresses"], s["state"], s["inner"]], allow_nan=False).encode())
    return dict(seed=seed, strength=strength, birth=target["birth"], mother=target["mother"],
                rule=rule, exchange=exchange, inward=target["inward"], inside=inside, ever=ever,
                motion_sha256=model.motion_hash.hexdigest(), chemistry_sha256=chemistry.hexdigest())


def run(out, guided, batch_dir, isolated):
    r = json.loads((isolated / "registration.json").read_text())
    original = json.loads((isolated / "summary.json").read_text())
    original = {(q["seed"], q["strength"], q["mother"]): q for q in original["complete"]}
    sources, panel, pins = [], [], {}
    for seed in SWAP.TE.rm.HISTORIES:
        for j, strength in enumerate(SWAP.guide.STRENGTHS):
            birth = SWAP.BATCHES[(seed - 1311 + j) % 2]
            archive_name = f"{seed}-{strength:g}-patch.json"
            target_name = f"{seed}-{strength:g}-{birth:g}.json"
            a, t = (guided / archive_name).read_bytes(), (batch_dir / target_name).read_bytes()
            for name, payload in ((archive_name, a), (target_name, t)):
                pin = sha256(payload).hexdigest()
                if pin != r["pins"][name]:
                    raise ValueError(f"Archived birth data changed in {name}")
                pins[name] = pin
            archive = json.loads(a)["divisions"]
            eligible = [z for z in json.loads(t)["pairs"] if all(z["born_outside"])
                        and z["native_polarity"][z["inward"]] < z["native_polarity"][1-z["inward"]]]
            target = min(eligible, key=lambda z: z["mother"])
            panel.append(original[seed, strength, target["mother"]])
            sources.extend((seed, strength, target, archive, rule, exchange)
                           for rule in RULES for exchange in (False, True))
    out.mkdir(parents=True, exist_ok=False)
    protocol = SWAP.TE.ROOT / "docs/te_icm_sign_only_swap_protocol.md"
    (out / "registration.json").write_text(json.dumps(dict(
        panel=panel, pins=pins, forecasts=FORECASTS, dt=SWAP.AP.STEP, end=SWAP.END,
        protocol_sha256=sha256(protocol.read_bytes()).hexdigest(),
        script_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
    ), indent=2))
    completed, failed = [], []
    with ProcessPoolExecutor(4) as pool:
        tasks = {pool.submit(capture, *s): (s[0], s[1], s[4], s[5]) for s in sources}
        for task in as_completed(tasks):
            seed, strength, rule, exchange = tasks[task]
            name = f"{seed}-{strength:g}-{rule}-{'swap' if exchange else 'native'}"
            try:
                result = task.result()
            except Exception as exc:
                failed.append(dict(seed=seed, strength=strength, rule=rule, exchange=exchange, error=str(exc)))
                print(f"failed {name}: {exc}", flush=True)
                continue
            (out / f"{name}.json").write_text(json.dumps(result, allow_nan=False))
            completed.append(result)
            print(f"finished {name}", flush=True)
    (out / "summary.json").write_text(json.dumps(dict(complete=completed, failed=failed), indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("out", "guided", "batch_dir", "isolated"):
        parser.add_argument(name, type=Path)
    run(**vars(parser.parse_args()))
