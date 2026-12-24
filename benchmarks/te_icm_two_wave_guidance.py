"""Compare two waves of apical guidance with guidance at 8→16 alone."""

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from hashlib import sha256
import json
import math
from pathlib import Path

import numpy as np

from benchmarks import te_icm_compaction_sign as control


AP, TE = control.AP, control.TE
LC = control.guide.LC
TARGET = 8


def aligned_cap_shares(facets, axis, direction, center):
    """Split a half-area cap by a plane perpendicular to the cap axis."""
    total = sum(map(AP.area, facets))
    height = float(center @ axis)
    above = sum(AP.area(AP.clip(face, -axis, -height)) for face in facets)
    high_share = min(1., above / (.5 * total))
    low_share = 1. - high_share
    return (low_share, high_share) if direction @ axis > 0. else (high_share, low_share)


def tilted_cap_shares(facets, axis, direction, center):
    """Split a half-area cap, allowing uniform coverage of a tied flat facet."""
    heights = facets @ axis
    target = .5 * sum(map(AP.area, facets))
    offset = float(center @ direction)

    def area_error(height):
        return sum(AP.area(AP.clip(face, -axis, -height)) for face in facets) - target

    low, high = float(heights.min()), float(heights.max())
    # The upper endpoint excludes the highest facet, including when the whole patch is flat.
    height = AP.brentq(area_error, low - 1e-12, high + 1e-12, xtol=1e-13)
    cap = [AP.clip(face, -axis, -height) for face in facets]
    weights = np.ones(len(cap))
    ties = np.max(np.abs(heights - height), axis=1) <= 1e-11
    if np.any(ties):
        cap = [face if tied else clipped for face, clipped, tied in zip(facets, cap, ties, strict=True)]
        areas = np.array(list(map(AP.area, cap)))
        coverage = (target - areas[~ties].sum()) / areas[ties].sum()
        if not -1e-9 <= coverage <= 1. + 1e-9:
            raise ValueError("Tied facets cannot account for the cap area")
        weights[ties] = np.clip(coverage, 0., 1.)

    left = sum(w * AP.area(AP.clip(face, direction, offset)) for w, face in zip(weights, cap, strict=True))
    right = sum(w * AP.area(AP.clip(face, -direction, -offset)) for w, face in zip(weights, cap, strict=True))
    if not math.isclose(left + right, target, abs_tol=1e-9):
        raise ValueError("Guided cleavage did not conserve half-cap area")
    return left / (left + right), right / (left + right)


class TwoWaveRecorder(control.CompactionRecorder):
    def __init__(self, params, guide_second_wave, strength=1.):
        super().__init__(params, strength)
        self.guide_second_wave = guide_second_wave
        self.second_wave_start = None
        self.guided = []

    def divide(self, plan, addresses, batch, sites, vols, amounts, rates, pol, fit, normals, offsets, fluids):
        args = (plan, addresses, batch, sites, vols, amounts, rates, pol, fit, normals, offsets, fluids)
        if len(batch[0]) != 4:
            return super().divide(*args)
        if self.second_wave_start is None:
            arrays = (sites, vols, amounts, rates, pol, normals, offsets, fit["walls"], fit["weights"], fit["hints"])
            self.second_wave_start = dict(
                t=self.snapshots[-1]["t"], addresses=list(addresses), batch=list(batch),
                arrays=[sha256(np.asarray(a).tobytes()).hexdigest() for a in arrays],
            )
        if not self.guide_second_wave:
            return super().divide(*args)

        if self.nb:
            raise ValueError("Expected the 16→32 wave before cavity formation")
        new, positions, volume, _, growth, new_pol = LC.split(*args[:-1], self.p.cue)
        transfer = np.zeros((len(new), len(addresses)))
        transfer[:len(addresses)] = np.eye(len(addresses))
        for mother in batch:
            i = addresses.index(mother)
            daughters = [mother + "0", mother + "1"]
            left, right = (new.index(a) for a in daughters)
            fraction = volume[left] / vols[i]
            if fit["walls"][i] > 1e-7:
                facets, axis = AP.exterior_surface(i, sites, fit, normals, offsets)
                center = (positions[left] + positions[right]) * .5
                displacement = (positions[right] - positions[left]) * .5
                distance = np.linalg.norm(displacement)
                direction = control.guide.rotate_axis(displacement / distance, axis, self.strength)
                mother_volume = LC.ref.fast_power_cell(
                    i, sites, fit["weights"], normals, offsets, interior_hint=fit["hints"][i])["vol"]
                cut_volume = LC.ref.half_polyhedron_volume(
                    i, sites, fit["weights"], normals, offsets, center, direction)
                if cut_volume is None:
                    raise ValueError("Guided cleavage did not intersect the mother interior")
                fraction = float(np.clip(cut_volume / mother_volume, .485, .515))
                positions[left], positions[right] = center - distance * direction, center + distance * direction
                volume[left], volume[right] = fraction * vols[i], (1. - fraction) * vols[i]
                split_cap = aligned_cap_shares if self.strength == 1. else tilted_cap_shares
                shares = split_cap(facets, axis, direction, center)
                new_pol[[left, right]] = np.minimum(1., 2. * pol[i] * np.array(shares))
                self.guided.append(dict(mother=mother, daughters=daughters, birth=self.snapshots[-1]["t"],
                                        shares=shares, born=new_pol[[left, right]].tolist()))
            transfer[left, i], transfer[right, i] = fraction, 1. - fraction

        amounts_after = np.column_stack([LC.transfer_amount(a, transfer) for a in amounts.T])
        np.testing.assert_allclose(amounts_after.sum(axis=0), amounts.sum(axis=0), rtol=1e-12, atol=1e-12)
        np.testing.assert_allclose(volume.sum(), vols.sum(), rtol=1e-12, atol=1e-12)
        post = LC.solve_geometry(positions, volume, normals, offsets)
        for mother in batch:
            for suffix in ("0", "1"):
                daughter = mother + suffix
                self.born32[daughter] = bool(post["walls"][new.index(daughter)] <= 1e-7)
        return new, positions, volume, amounts_after, growth, new_pol, post


def simulate(seed, guide_second_wave, strength=1.):
    model = TwoWaveRecorder(TE.rm.params(seed, dt=AP.STEP, end=control.END), guide_second_wave, strength)
    result = model.run()
    raw = result["snapshots"]
    if result["lens_status"] or result["body_surface_area_max"] > 0. or any(r["water"] != 0. for r in raw):
        raise ValueError("Expected a clean pre-cavity trajectory")
    end = raw[-1]
    if (model.switch_time != TE.COMPACTION or end["t"] != control.END
            or set(end["addresses"]) != model.born32.keys() or len(model.born32) != 32
            or model.second_wave_start is None or len(model.divisions) != 8):
        raise ValueError("Missing compaction switch, birth record, or endpoint")
    if guide_second_wave and not model.guided:
        raise ValueError("No exposed mothers were guided at 16→32")
    rows = [dict(t=r["t"], addresses=r["addresses"], inner=r["inner"], polarity=p.tolist(), outside=e.tolist())
            for r, (p, e) in zip(raw, model.inputs, strict=True) if r["t"] <= control.follow.ORIGIN]
    tracks = AP.replay(model.divisions, rows)
    inside = [a for a, flag in zip(end["addresses"], end["inner"], strict=True) if flag]
    return dict(divisions=model.divisions, tracks=tracks, second_wave_start=model.second_wave_start,
                guided_second=model.guided, born32=model.born32, inner_addresses=inside,
                inner_at_birth=[a for a in inside if model.born32[a]], inner32=len(inside))


def run(out, baseline, strength=1.):
    histories = TE.rm.HISTORIES
    sources = {seed: baseline / f"{seed}-{strength:g}.json" for seed in histories}
    design = "te_icm_two_wave_guidance" if strength == 1. else "te_icm_two_wave_half_guidance"
    protocol = TE.ROOT / "docs" / f"{design}_protocol.md"
    pinned = [Path(__file__), protocol, Path(control.__file__), Path(control.guide.__file__),
              Path(AP.__file__), baseline / "registration.json", *sources.values()]
    hashes = {str(p): sha256(p.read_bytes()).hexdigest() for p in pinned}
    register = json.loads((baseline / "registration.json").read_text())
    if (register["dt"], register["stop"], register["k"], register["script_sha256"]) != (
            AP.STEP, control.END, control.sign.K, hashes[str(Path(control.__file__))]):
        raise ValueError("The archived control used a different runner or settings")
    out.mkdir(parents=True, exist_ok=False)
    (out / "registration.json").write_text(json.dumps(dict(dt=AP.STEP, end=control.END, target=TARGET, strength=strength,
                                                         histories=histories, hashes=hashes), indent=2))
    result = {}
    with ProcessPoolExecutor(10) as pool:
        jobs = {pool.submit(simulate, seed, both, strength): (seed, both)
                for seed in histories for both in (False, True)}
        for job in as_completed(jobs):
            seed, both = jobs[job]
            branch = "both" if both else "first"
            item = job.result()
            (out / f"{seed}-{branch}.json").write_text(json.dumps(item, allow_nan=False))
            result[seed, branch] = item
            print(f"finished {seed} {branch}", flush=True)

    pairs = []
    for seed in histories:
        first, both = (result[seed, branch] for branch in ("first", "both"))
        saved = json.loads(sources[seed].read_text())
        for key in ("divisions", "tracks", "born32", "inner_addresses", "inner32"):
            if first[key] != saved[key]:
                raise ValueError(f"{seed} did not reproduce archived control {key}")
        for key in ("divisions", "tracks", "second_wave_start"):
            if first[key] != both[key]:
                raise ValueError(f"{seed} mismatch before the added guidance in {key}")
        pairs.append(dict(seed=seed, first=first["inner32"], both=both["inner32"]))

    summary = dict(pairs=pairs, target=TARGET, first_pass=sum(p["first"] >= TARGET for p in pairs),
                   both_pass=sum(p["both"] >= TARGET for p in pairs))
    (out / "summary.json").write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("baseline", type=Path)
    parser.add_argument("--strength", choices=control.guide.STRENGTHS, default=1., type=float)
    run(**vars(parser.parse_args()))
