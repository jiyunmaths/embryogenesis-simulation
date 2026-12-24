"""Clip a maternal apical surface cap at the live reference cleavage plane."""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from hashlib import sha256
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.spatial import ConvexHull, HalfspaceIntersection

from benchmarks import te_icm_partial_inheritance_refinement as ref
from benchmarks import te_icm_readout as te
from benchmarks import te_icm_yap_polarity_replay as yp


STEP, END = .03125, 7.5
COVERAGES = (.25, .50, 1.)
ARMS = ("equal", "patch")


def area(polygon):
    if len(polygon) < 3:
        return 0.
    rel = polygon - polygon[0]
    return float(.5 * np.linalg.norm(np.cross(rel[1:-1], rel[2:]).sum(axis=0)))


def clip(polygon, normal, offset):
    """Intersect a planar convex polygon with normal @ x <= offset."""
    if not len(polygon):
        return polygon
    distances = polygon @ normal - offset
    vertices = []
    for i, vertex in enumerate(polygon):
        j = i - 1
        a, b = distances[j], distances[i]
        if (a < 0 < b) or (b < 0 < a):
            vertices.append((a * vertex - b * polygon[j]) / (a - b))
        if b <= 0:
            vertices.append(vertex)
    return np.asarray(vertices).reshape(-1, 3)


def exterior_surface(i, sites, fit, normals, offsets):
    neighbors = np.arange(len(sites)) != i
    difference = sites[neighbors] - sites[i]
    side_normals = 2. * difference
    side_offsets = (np.einsum("ij,ij->i", difference, sites[neighbors] + sites[i])
                    - fit["weights"][neighbors] + fit["weights"][i])
    planes = np.c_[np.vstack((side_normals, normals)), -np.r_[side_offsets, offsets]]
    vertices = HalfspaceIntersection(planes, fit["hints"][i]).intersections
    hull = ConvexHull(vertices)
    boundary = hull.equations[:, :-1] @ normals.T > 1. - 1e-9
    dist = np.abs(hull.equations[:, -1, None] + offsets)
    mask = np.any(boundary & (dist < 1e-8), axis=1)
    facets = vertices[hull.simplices[mask]]
    values = np.array([area(t) for t in facets])
    if not math.isclose(float(values.sum()), float(fit["walls"][i]), abs_tol=1e-8, rel_tol=1e-8):
        raise ValueError("Reconstructed exterior area differs from reference wall area")
    axis = values @ hull.equations[mask, :-1]
    return facets, axis / np.linalg.norm(axis)


def patch_shares(facets, axis, plane, offset):
    height = facets @ axis
    whole = sum(map(area, facets))
    answer = {}
    for coverage in COVERAGES:
        patch = facets
        if coverage < 1.:
            def area_error(h):
                return sum(area(clip(t, -axis, -h)) for t in facets) - coverage * whole

            h = brentq(area_error, float(height.min()), float(height.max()), xtol=1e-13)
            patch = [clip(t, -axis, -h) for t in facets]
        total = sum(map(area, patch))
        if not math.isclose(total, coverage * whole, abs_tol=1e-9):
            raise ValueError("Patch does not match requested exterior coverage")
        a = sum(area(clip(t, plane, offset)) for t in patch)
        b = sum(area(clip(t, -plane, -offset)) for t in patch)
        if not math.isclose(a + b, total, abs_tol=1e-9):
            raise ValueError("The cleavage plane did not conserve apical area")
        answer[f"{coverage:g}"] = [a / (a + b), b / (a + b)]
    return answer


class PatchRecorder(te.PolarityRecorder):
    def __init__(self, params, arm):
        super().__init__(params)
        self.arm = arm
        self.divisions = []

    def divide(self, plan, addresses, batch, sites, vols, amounts, rates, pol, fit, normals, offsets, fluids):
        result = super().divide(plan, addresses, batch, sites, vols, amounts, rates, pol, fit, normals, offsets, fluids)
        if len(batch[0]) != 3:
            return result
        if self.nb:
            raise ValueError("Expected the 8→16 wave to precede any pocket bodies")
        new_addresses, positions, _, _, _, daughter_p, _ = result
        for mother in batch:
            i = addresses.index(mother)
            daughters = [mother + b for b in ("0", "1")]
            left, right = (new_addresses.index(a) for a in daughters)
            axis = positions[right] - positions[left]
            axis /= np.linalg.norm(axis)
            center = (positions[left] + positions[right]) * .5
            shares = None
            if fit["walls"][i] > 1e-7:
                facets, apical = exterior_surface(i, sites, fit, normals, offsets)
                shares = patch_shares(facets, apical, axis, float(center @ axis))
                if self.arm == "patch":
                    daughter_p[[left, right]] = np.minimum(1., 2. * pol[i] * np.array(shares["0.5"]))
            self.divisions.append(dict(
                mother=mother, daughters=daughters, birth=self.snapshots[-1]["t"], shares=shares,
                maternal_polarity=float(pol[i]), born_polarity=daughter_p[[left, right]].tolist(),
                axis=axis.tolist(), center=center.tolist()))
        return result


def integrate(y, p0, p1, h, outside):
    if not outside:
        k = te.lc.ref.K_DEPOL
        if not math.isclose(p1, p0 * math.exp(-k * h), abs_tol=1e-10):
            raise ValueError("Buried polarity disagrees with the reference decay")
        return 1. - yp.evolving_yap(1. - y, 1. - p0, k, h), []
    if p0 == 1.:
        if p1 != 1.:
            raise ValueError("Exposed saturated polarity must remain saturated")
        final = 1. + (y - 1.) * math.exp(-yp.RATE * h)
        low = ref.subinterval(0., h, y, final, 1., True)
        return final, [low] if low is not None else []
    return yp.classify_spans(y, p0, p1, h, below=True)


def replay(divisions, rows):
    tracked = {}
    birth_p = {}
    for d in divisions:
        for cell, sister, p in zip(d["daughters"], reversed(d["daughters"]), d["born_polarity"], strict=True):
            birth_p[cell] = p
            tracked[cell] = dict(cell=cell, sister=sister, birth=d["birth"], exposed=True,
                                 low16=[], paired16=[], age_low=[], low_samples=[], paired_samples=[])
    state = {"": (1., 0.)}
    start = 0.
    for row in rows:
        t = row["t"]
        new, exposure, below = {}, {}, {}
        for a, p, pre, inner in zip(row["addresses"], row["polarity"], row["outside"], row["inner"], strict=True):
            y, p0 = state[a if a in state else a[:-1]]
            if a not in state:
                p0 = birth_p.get(a, p0)
            y, low = integrate(y, p0, p, t - start, pre) if start >= te.COMPACTION else (y, [])
            new[a], exposure[a], below[a] = (y, p), pre and not inner, low
        for a in tracked.keys() & new.keys():
            result = tracked[a]
            result["exposed"] &= exposure[a]
            if not result["exposed"]:
                continue
            sister = result["sister"]
            for first, last in below[a]:
                limit = result["birth"] + .75
                if start + first < limit:
                    ref.append_interval(result["age_low"], (start + first, min(start + last, limit)))
                if len(new) != 16:
                    continue
                ref.append_interval(result["low16"], (start + first, start + last))
                if exposure[sister]:
                    up_to = first
                    for s0, s1 in below[sister]:
                        if min(last, s0) > up_to:
                            ref.append_interval(result["paired16"], (start + up_to, start + min(last, s0)))
                        up_to = max(up_to, s1)
                    if last > up_to:
                        ref.append_interval(result["paired16"], (start + up_to, start + last))
            if len(new) == 16 and new[a][0] < .5:
                result["low_samples"].append(t)
                if exposure[sister] and new[sister][0] >= .5:
                    result["paired_samples"].append(t)
        start, state = t, new
    return [tracked[a] for a in sorted(tracked)]


def capture(seed, arm):
    model = PatchRecorder(te.rm.params(seed, dt=STEP, end=END), arm)
    result = model.run()
    if result["lens_status"] or result["body_surface_area_max"] > 0.:
        raise ValueError("Reference run failed numerical checks")
    rows = [
        dict(t=s["t"], addresses=s["addresses"], inner=s["inner"], labels=s["labels"],
             polarity=p.tolist(), outside=exposed.tolist())
        for s, (p, exposed) in zip(result["snapshots"], model.inputs, strict=True)
    ]
    if len(model.divisions) != 8 or rows[-1]["t"] != END:
        raise ValueError("Missing division events or final snapshot")
    return dict(seed=seed, arm=arm, step=STEP, divisions=model.divisions,
                prefix=[r for r in rows if r["t"] <= 6.], tracks=replay(model.divisions, rows))


def run(out):
    out.mkdir(parents=True, exist_ok=False)
    protocol = te.ROOT / "docs/te_icm_explicit_apical_patch_protocol.md"
    (out / "registration.json").write_text(json.dumps(dict(
        step=STEP, histories=te.rm.HISTORIES, arms=ARMS, coverage=COVERAGES,
        protocol_sha256=sha256(protocol.read_bytes()).hexdigest(),
        script_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
    ), indent=2))
    runs = {}
    with ProcessPoolExecutor(6) as pool:
        tasks = {pool.submit(capture, seed, arm): (seed, arm) for seed in te.rm.HISTORIES for arm in ARMS}
        for task in as_completed(tasks):
            seed, arm = tasks[task]
            raw = task.result()
            (out / f"{seed}-{arm}.json").write_text(json.dumps(raw, allow_nan=False))
            runs[seed, arm] = raw
            print(f"finished {seed} {arm}", flush=True)
    for seed in te.rm.HISTORIES:
        if runs[seed, "patch"]["prefix"] != runs[seed, "equal"]["prefix"]:
            raise ValueError(f"Live prefixes disagree before intervention in {seed}")
    summary = [{k: v for k, v in raw.items() if k != "prefix"} for _, raw in sorted(runs.items())]
    (out / "summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    run(parser.parse_args().out)
