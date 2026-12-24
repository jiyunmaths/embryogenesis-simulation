"""Use guided cleavage axes while retaining reference placement and transport."""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from benchmarks import te_icm_explicit_apical_patch as ap


TE = ap.te
LC = TE.lc
STRENGTHS = (.5, 1.)


def rotate_axis(native, apical, strength):
    aligned = apical if native @ apical >= 0. else -apical
    if strength == 1.:
        return aligned
    midpoint = native + aligned
    return midpoint / np.linalg.norm(midpoint)


class GuidedRecorder(ap.PatchRecorder):
    def __init__(self, params, arm, strength):
        super().__init__(params, arm)
        self.strength = strength

    def divide(self, plan, addresses, batch, sites, vols, amounts, rates, pol, fit, normals, offsets, fluids):
        if len(batch[0]) != 3:
            return super().divide(plan, addresses, batch, sites, vols, amounts, rates, pol, fit, normals, offsets, fluids)
        if self.nb:
            raise ValueError("Unexpected cavity body before the 8→16 cleavage wave")
        new, positions, volume, _, growth, new_pol = LC.split(
            plan, addresses, batch, sites, vols, amounts, rates, pol, fit, normals, offsets, self.p.cue)
        transfer = np.zeros((len(new), len(addresses)))
        transfer[:len(addresses)] = np.eye(len(addresses))
        for mother in batch:
            i = addresses.index(mother)
            daughters = [mother + s for s in ("0", "1")]
            left, right = (new.index(a) for a in daughters)
            delta = (positions[right] - positions[left]) * .5
            center = (positions[left] + positions[right]) * .5
            distance = np.linalg.norm(delta)
            native = delta / distance
            direction, fraction, shares = native, volume[left] / vols[i], None
            if fit["walls"][i] > 1e-7:
                faces, cap_axis = ap.exterior_surface(i, sites, fit, normals, offsets)
                direction = rotate_axis(native, cap_axis, self.strength)
                mother_volume = LC.ref.fast_power_cell(
                    i, sites, fit["weights"], normals, offsets, interior_hint=fit["hints"][i])["vol"]
                v = LC.ref.half_polyhedron_volume(i, sites, fit["weights"], normals, offsets, center, direction)
                if v is None:
                    raise ValueError("Guided cleavage did not intersect the mother interior")
                fraction = float(np.clip(v / mother_volume, .485, .515))
                positions[left], positions[right] = center - distance * direction, center + distance * direction
                volume[left], volume[right] = fraction * vols[i], (1. - fraction) * vols[i]
                shares = ap.patch_shares(faces, cap_axis, direction, float(center @ direction))
                if self.arm == "patch":
                    new_pol[[left, right]] = np.minimum(1., 2. * pol[i] * np.array(shares["0.5"]))
            transfer[left, i], transfer[right, i] = fraction, 1. - fraction
            angle = float(np.degrees(np.arccos(np.clip(native @ direction, -1., 1.))))
            self.divisions.append(dict(
                mother=mother, daughters=daughters, birth=self.snapshots[-1]["t"], shares=shares,
                maternal_polarity=float(pol[i]), born_polarity=new_pol[[left, right]].tolist(),
                tilt_degrees=angle, daughter_volume_fraction=float(fraction)))
        current = np.column_stack([LC.transfer_amount(a, transfer) for a in amounts.T])
        np.testing.assert_allclose(current.sum(axis=0), amounts.sum(axis=0), rtol=1e-12, atol=1e-12)
        np.testing.assert_allclose(volume.sum(), vols.sum(), rtol=1e-12, atol=1e-12)
        post = LC.solve_geometry(positions, volume, normals, offsets)
        for event in self.divisions[-len(batch):]:
            event["birth_outside"] = [bool(post["walls"][new.index(a)] > 1e-7) for a in event["daughters"]]
        return new, positions, volume, current, growth, new_pol, post


def capture(seed, strength, arm, native):
    model = GuidedRecorder(TE.rm.params(seed, dt=ap.STEP, end=ap.END), arm, strength)
    result = model.run()
    if result["lens_status"] or result["body_surface_area_max"] > 0.:
        raise ValueError("Guided branch failed numerical checks")
    rows = [
        dict(t=s["t"], addresses=s["addresses"], inner=s["inner"], labels=s["labels"],
             polarity=p.tolist(), outside=e.tolist())
        for s, (p, e) in zip(result["snapshots"], model.inputs, strict=True)
    ]
    if [r for r in rows if r["t"] <= 6.] != native["prefix"]:
        raise ValueError("Guided branch changed the reference prefix before intervention")
    if len(model.divisions) != 8 or rows[-1]["t"] != ap.END:
        raise ValueError("Guided branch missed a cleavage or the endpoint")
    tracks = ap.replay(model.divisions, rows)
    for track in tracks:
        a = track["cell"]
        for row in rows:
            if a in row["addresses"]:
                i = row["addresses"].index(a)
                if not row["outside"][i] or row["inner"][i]:
                    track["first_buried_sample"] = row["t"]
                    break
        else:
            track["first_buried_sample"] = None
    return dict(seed=seed, strength=strength, arm=arm, step=ap.STEP, divisions=model.divisions, tracks=tracks)


def run(out, baseline):
    reg = json.loads((baseline / "registration.json").read_text())
    if reg["script_sha256"] != sha256(Path(ap.__file__).read_bytes()).hexdigest():
        raise ValueError("Native-axis runner differs from the archived experiment")
    native, pins = {}, {}
    for seed in TE.rm.HISTORIES:
        for arm in ap.ARMS:
            name = f"{seed}-{arm}.json"
            payload = (baseline / name).read_bytes()
            branch = json.loads(payload)
            if (seed, arm, ap.STEP) != (branch["seed"], branch["arm"], branch["step"]):
                raise ValueError("Native-axis control metadata mismatch")
            native[seed, arm] = branch
            pins[name] = sha256(payload).hexdigest()
    out.mkdir(parents=True, exist_ok=False)
    protocol = TE.ROOT / "docs/te_icm_guided_cleavage_protocol.md"
    (out / "registration.json").write_text(json.dumps(dict(
        dt=ap.STEP, strengths=STRENGTHS, histories=TE.rm.HISTORIES, native_pins=pins,
        protocol_sha256=sha256(protocol.read_bytes()).hexdigest(),
        script_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
    ), indent=2))
    results = []
    with ProcessPoolExecutor(8) as pool:
        tasks = {pool.submit(capture, seed, strength, arm, native[seed, arm]): (seed, strength, arm)
                 for strength in STRENGTHS for seed in TE.rm.HISTORIES for arm in ap.ARMS}
        for task in as_completed(tasks):
            seed, strength, arm = tasks[task]
            raw = task.result()
            (out / f"{seed}-{strength:g}-{arm}.json").write_text(json.dumps(raw, allow_nan=False))
            results.append(raw)
            print(f"finished {seed} {strength:g} {arm}", flush=True)
    (out / "summary.json").write_text(json.dumps(
        sorted(results, key=lambda r: (r["strength"], r["seed"], r["arm"])), indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("baseline", type=Path)
    args = parser.parse_args()
    run(args.out, args.baseline)
