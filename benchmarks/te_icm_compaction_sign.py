"""Run guided cleavage with corrected tension from compaction onward."""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from hashlib import sha256
import json
from pathlib import Path

from benchmarks import polarity_sign_swap as sign
from benchmarks import te_icm_guided_cleavage as guide
from benchmarks import te_icm_sister_followthrough as follow


AP, TE = guide.ap, guide.TE
STRENGTHS = (0., *guide.STRENGTHS)
END = follow.END
FORECASTS = {"full_pairs": .80, "full_inner_target": .45, "full_over_unguided": .75}


class CompactionRecorder(guide.GuidedRecorder):
    def __init__(self, params, strength):
        super().__init__(params, "patch", strength)
        self.switch_time = None
        self.born32 = {}

    def divide(self, plan, addresses, batch, sites, vols, amounts, rates, pol, fit, normals, offsets, fluids):
        args = (plan, addresses, batch, sites, vols, amounts, rates, pol, fit, normals, offsets, fluids)
        if self.strength == 0.:
            result = AP.PatchRecorder.divide(self, *args)
        else:
            result = super().divide(*args)
        if len(batch[0]) == 4:
            new, new_fit = result[0], result[-1]
            for parent in batch:
                for bit in ("0", "1"):
                    address = parent + bit
                    self.born32[address] = bool(new_fit["walls"][new.index(address)] <= 1e-7)
        return result

    def move(self, sites, volume, fit, current_affine, strain, contact, fluid, rho, pol, dt, dry_volume):
        t = self.snapshots[-1]["t"] if self.snapshots else 0.
        felt = pol
        if t >= TE.COMPACTION:
            if self.switch_time is None:
                self.switch_time = t
            felt = sign.felt(pol, sign.K)
        self.inputs.append((pol.copy(), fit["walls"] > 1e-7))
        return TE.pb.BodyCavity.move(
            self, sites, volume, fit, current_affine, strain, contact, fluid, rho, felt, dt, dry_volume)


def capture(seed, strength, native, old_count):
    model = CompactionRecorder(TE.rm.params(seed, dt=AP.STEP, end=END), strength)
    result = model.run()
    raw = result["snapshots"]
    if result["lens_status"] or result["body_surface_area_max"] > 0. or any(r["water"] != 0. for r in raw):
        raise ValueError("Expected a clean pre-cavity trajectory")
    rows = [
        dict(t=s["t"], addresses=s["addresses"], inner=s["inner"], labels=s["labels"],
             polarity=p.tolist(), outside=e.tolist())
        for s, (p, e) in zip(raw, model.inputs, strict=True)
    ]
    if ([r for r in rows if r["t"] <= TE.COMPACTION]
            != [r for r in native["prefix"] if r["t"] <= TE.COMPACTION]):
        raise ValueError("The new tension rule changed the pre-compaction trajectory")
    if model.switch_time != TE.COMPACTION or rows[-1]["t"] != END or len(rows[-1]["addresses"]) != 32:
        raise ValueError("Missing switch or 32-cell endpoint")
    if len(model.born32) != 32:
        raise ValueError("Missing 16→32 birth positions")
    early = AP.replay(model.divisions, [r for r in rows if r["t"] <= follow.ORIGIN])
    inside = [a for a, inner in zip(rows[-1]["addresses"], rows[-1]["inner"], strict=True) if inner]
    inside_at_birth = [a for a in inside if model.born32[a]]
    return dict(seed=seed, strength=strength, switch=model.switch_time, inner32=len(inside),
                inner32_old=old_count, inner_at_birth=inside_at_birth, inner_addresses=inside,
                born32=model.born32, divisions=model.divisions, tracks=early,
                paired_low_yap=sum(bool(r["paired16"]) for r in early),
                exposed_low_yap=sum(bool(r["low16"]) for r in early),
                sampled_paired_low_yap=sum(bool(r["paired_samples"]) for r in early))


def run(out, base):
    native_root = base / "te-icm-explicit-apical-patch-v1"
    original_root = base / "te-icm-sister-followthrough-v1"
    tasks, pins = [], {}
    for seed in TE.rm.HISTORIES:
        path = native_root / f"{seed}-patch.json"
        raw = path.read_bytes()
        native = json.loads(raw)
        pins[path.name] = sha256(raw).hexdigest()
        for strength in STRENGTHS:
            old_count = None
            if strength:
                path = original_root / f"{seed}-{strength:g}.json"
                raw = path.read_bytes()
                old_count = sum(r["inner"] for r in json.loads(raw)["records"])
                pins[path.name] = sha256(raw).hexdigest()
            tasks.append((seed, strength, native, old_count))
    out.mkdir(parents=True, exist_ok=False)
    protocol = TE.ROOT / "docs/te_icm_compaction_sign_protocol.md"
    (out / "registration.json").write_text(json.dumps(dict(
        forecasts=FORECASTS, k=sign.K, dt=AP.STEP, stop=END, input_pins=pins,
        protocol_sha256=sha256(protocol.read_bytes()).hexdigest(),
        script_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
    ), indent=2))
    results, failed = [], []
    with ProcessPoolExecutor(6) as pool:
        jobs = {pool.submit(capture, *args): args[:2] for args in tasks}
        for task in as_completed(jobs):
            seed, strength = jobs[task]
            try:
                item = task.result()
            except Exception as exc:
                failure = dict(seed=seed, strength=strength, error=str(exc))
                failed.append(failure)
                (out / f"error-{seed}-{strength:g}.json").write_text(json.dumps(failure))
                print(f"failed {seed} {strength:g}: {exc}", flush=True)
                continue
            (out / f"{seed}-{strength:g}.json").write_text(json.dumps(item, allow_nan=False))
            results.append(item)
            print(f"finished {seed} {strength:g}", flush=True)
    (out / "summary.json").write_text(json.dumps(dict(results=results, failed=failed), indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("base", type=Path)
    run(**vars(parser.parse_args()))
