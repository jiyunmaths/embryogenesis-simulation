"""Bounded CPU mechanics diagnostics, without chemistry, polarity or division.

The update is the existing independent, phase-carry developmental reference.
These synthetic aggregates are a model calibration assay, not embryo histories.
The geometry diagnostic never converts planar energies into a contact angle.
"""
from dataclasses import asdict
import hashlib
import json
import math
from pathlib import Path
import time

import numpy as np
from scipy.integrate import quad
from scipy.ndimage import label, map_coordinates
from scipy.optimize import brentq
from scipy.special import expit

from .development_reference import ReferenceDevelopment
from .model import Config, occupancy


SCHEMA = "cpu-compaction-reference-v1"
DEFAULT_CHECKS = dict(volume=.05, boundary=.01, clipping=0., radius=4.)


def write_json(path, value):
    path = Path(path)
    temporary = path.with_name(path.name + ".tmp")
    temporary.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")
    temporary.replace(path)


def _sha(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for chunk in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def contour_radius(radius, width):
    """Choose the spherical phi=.5 radius for the requested occupancy volume.

    A diffuse sphere of contour radius R has more occupancy volume than 4piR^3/3.
    Continuous quadrature removes this otherwise important small-cell mismatch;
    the discrete initialized volume and its discrepancy are still reported.
    """
    if not np.isfinite([radius, width]).all() or min(radius, width) <= 0:
        raise ValueError("Positive finite radius and interface width required")
    wanted = 4 * np.pi * radius ** 3 / 3
    def volume(level):
        return quad(lambda r: 4 * np.pi * r * r * occupancy(
            expit(np.sqrt(2) * (level - r) / width)),
            0., max(radius, level) + 32 * width, epsabs=1e-12, epsrel=1e-10)[0]
    return float(brentq(lambda level: volume(level) - wanted,
                       -16 * width, radius, xtol=1e-12))


def make_case(spec):
    """Build equal cells at touching equivalent radii, with fixed coefficients.

    ``radius`` is the occupancy-equivalent radius, not the contour radius.
    ``kind`` is doublet or cube8. The construction is deterministic (no draws).
    """
    kind = spec["kind"]
    if kind not in ("doublet", "cube8"):
        raise ValueError("kind must be doublet or cube8")
    count = 2 if kind == "doublet" else 8
    radius = float(spec["radius"])
    config = Config(grid=int(spec.get("grid", 120)), extent=float(spec.get("extent", 2.24)),
        dt=float(spec["dt"]), interface_width=float(spec.get("interface_width", .085)),
        seed=int(spec.get("seed", 120306)), max_cells=count,
        surface_tension=1., adhesion=4., repulsion=3., volume_stiffness=12.,
        feedback=False, signaling=False, differentiation=False, polarity_enabled=False,
        polarity_tension=0., fate_tension=0., fate_adhesion=0., signal_partition_noise=0.)
    config.validate()
    initial_level = contour_radius(radius, config.interface_width)
    if initial_level <= 0:
        raise ValueError("Requested cell has no positive phi=.5 contour radius")
    if kind == "doublet":
        centers = np.array([[-radius, 0., 0.], [radius, 0., 0.]])
    else:
        centers = np.array([[i, j, k] for i in (-radius, radius)
                            for j in (-radius, radius) for k in (-radius, radius)])
    sim = ReferenceDevelopment(config)
    first_distance = np.sqrt(np.sum((sim.xyz - centers[0, :, None, None, None]) ** 2, axis=0))
    wanted = 4 * np.pi * radius ** 3 / 3
    def discrete_volume(level):
        p = expit(np.sqrt(2) * (level - first_distance) / config.interface_width)
        return float(occupancy(p).sum() * sim.dx ** 3)
    level = float(brentq(lambda value: discrete_volume(value) - wanted,
        -16 * config.interface_width, radius, xtol=1e-12))
    del first_distance
    fields, carries = [], []
    for center in centers:
        distance = np.sqrt(np.sum((sim.xyz - center[:, None, None, None]) ** 2, axis=0))
        effective = expit(np.sqrt(2) * (level - distance) / config.interface_width)
        visible = effective.astype(np.float32)
        fields.append(visible)
        carries.append(effective - visible.astype(float))
    sim.phi = np.stack(fields)
    sim.phase_carry = np.stack(carries)
    # The target is the requested physical volume, not an inflated diffuse sphere.
    sim.target = np.full(count, 4 * np.pi * radius ** 3 / 3)
    sim.initial_volume = float(sim.target.sum())
    sim.ids = np.arange(count)
    sim.parents = np.full(count, -1)
    sim.next_id = count
    sim.activator = np.ones(count)
    sim.inhibitor = np.ones(count)
    sim.chemical_correction = np.zeros((2, count))
    sim.fate = np.zeros(count)
    sim.polarity = np.zeros((count, 3))
    sim.due = np.full(count, np.inf)
    sim.lineage = [dict(id=i, parent=-1, birth=0., division=None) for i in range(count)]
    sim.compaction_setup = dict(kind=kind, equivalent_radius=radius,
        initial_contour_radius=level, centers=centers.tolist(), no_random_draws=True,
        initial_center_separation=2 * radius,
        initial_isocontour_gap=2 * (radius - level),
        requested_target_volume=float(sim.target[0]), mechanical_config=asdict(config))
    return sim


def advance(sim):
    """One unchanged CPU reference mechanical step; no biological evolution."""
    sim.mechanical_step()
    sim.step_number += 1
    sim.time = sim.step_number * sim.config.dt
    if not np.isfinite(sim.phi).all() or not np.isfinite(sim.phase_carry).all():
        raise FloatingPointError("Nonfinite compaction phase/carry")


def energy_parts(field, target, config):
    """Discrete baseline energy with its actual pair-counting conventions."""
    p = np.asarray(field, dtype=float)
    dx = 2 * config.extent / config.grid
    q = p * p * (1 - p) ** 2
    potential = float(config.surface_tension * q.sum() * dx ** 3)
    gradient = 0.
    for axis in (1, 2, 3):
        gradient += float(.5 * config.surface_tension * config.interface_width ** 2 *
                          np.sum(np.diff(p, axis=axis) ** 2) * dx)
    volumes = occupancy(p).sum(axis=(1, 2, 3)) * dx ** 3
    volume = float(np.sum(config.volume_stiffness / (2 * target) * (volumes - target) ** 2))
    overlap, attraction = 0., 0.
    for i in range(len(p)):
        for j in range(i):
            overlap += float(.5 * config.repulsion * np.sum(p[i] ** 2 * p[j] ** 2) * dx ** 3)
            attraction -= float(config.adhesion * np.sum(q[i] * q[j]) * dx ** 3)
    values = dict(gradient=gradient, potential=potential, volume=volume,
                  overlap=overlap, attraction=attraction)
    values["total"] = float(sum(values.values()))
    return values


def angle_from_normals(first, second):
    """Exterior doublet angle in degrees from measured outward cortex normals."""
    a, b = np.asarray(first, dtype=float), np.asarray(second, dtype=float)
    if not np.isfinite(a).all() or not np.isfinite(b).all() or min(np.linalg.norm(a), np.linalg.norm(b)) <= 0:
        raise ValueError("Finite nonzero surface normals required")
    cosine = np.clip(np.dot(a, b) / (np.linalg.norm(a) * np.linalg.norm(b)), -1., 1.)
    return float(180. - np.degrees(np.arccos(cosine)))


def doublet_geometry(field, dx, extent):
    """Measure phi=.5 intersections in the symmetric doublet's z=0 section.

    A finite value is an *isosurface tangent angle*. It is not a calibrated wet-
    lab contact angle: intersecting diffuse surfaces need not be a shared cortex.
    Separated surfaces or a rim smaller than two voxels are explicitly unresolved.
    """
    p = np.asarray(field)
    if p.ndim != 4 or len(p) != 2 or len(set(p.shape[1:])) != 1:
        raise ValueError("Two matching cubic phase fields required")
    n = p.shape[1]
    coordinate = (np.arange(n) + .5) * dx - extent
    middle = int(np.searchsorted(coordinate, 0.))
    if middle == 0 or middle >= n:
        raise ValueError("Grid must span the doublet symmetry plane")
    def at_zero(array, axis):
        t = -coordinate[middle - 1] / (coordinate[middle] - coordinate[middle - 1])
        return (1 - t) * np.take(array, middle - 1, axis=axis) + t * np.take(array, middle, axis=axis)
    midplane = at_zero(p, 1)
    section = at_zero(p, 3)
    line = at_zero(midplane, 2)
    crest = float(np.minimum(midplane[0], midplane[1]).max())
    base = dict(resolved=False, angle_degrees=None, method="phi05_midplane_meridional_normals",
        interpretation="Geometric isosurface proxy; not a measured cortical tension/contact angle",
        interface_crest=crest, projected_overlap_area=float(
            np.sum((midplane[0] >= .5) & (midplane[1] >= .5)) * dx ** 2),
        rim_radius=None, normal_angles=[])
    positive = coordinate >= 0
    y = coordinate[positive]
    radii = []
    for values in line[:, positive]:
        beyond = np.flatnonzero(values < .5)
        if values[0] <= .5 or not len(beyond) or beyond[0] == 0:
            return dict(base, reason="No resolved phi=0.5 interface intersection on the symmetry plane")
        j = int(beyond[0])
        radius = float(np.interp(.5, [values[j], values[j - 1]], [y[j], y[j - 1]]))
        radii.append(radius)
    if min(radii) < 2 * dx:
        return dict(base, reason="Isosurface intersection rim spans fewer than two voxels")
    if abs(radii[0] - radii[1]) > dx:
        return dict(base, reason="Cell contour crossings differ by more than one voxel")
    rim = float(np.mean(radii))
    gradients = [np.gradient(s, dx) for s in section]
    angles = []
    for sign in (-1, 1):
        location = np.array([[(extent / dx) - .5], [(sign * rim + extent) / dx - .5]])
        normals = [-np.array([map_coordinates(g, location, order=1, mode="nearest")[0]
                               for g in pair]) for pair in gradients]
        if min(np.linalg.norm(x) for x in normals) < 1e-10:
            return dict(base, reason="Vanishing gradient at the candidate interface rim")
        angles.append(angle_from_normals(*normals))
    return dict(base, resolved=True, angle_degrees=float(np.mean(angles)),
                normal_angles=angles, rim_radius=rim, reason=None)


def observe(sim):
    p = sim.phi.astype(float) + sim.phase_carry
    h = occupancy(p)
    volume = h.sum(axis=(1, 2, 3)) * sim.dx ** 3
    center = np.einsum("nijk,dijk->nd", h, sim.xyz) * sim.dx ** 3 / volume[:, None]
    distance = np.linalg.norm(center[:, None] - center[None, :], axis=2)
    np.fill_diagonal(distance, np.inf)
    q = p * (1 - p)
    contact = (q.reshape(len(p), -1) @ q.reshape(len(p), -1).T) * sim.dx ** 3
    np.fill_diagonal(contact, 0.)
    union = h.sum(axis=0)
    boundary = max(float(np.take(union, index, axis=axis).max())
                   for axis in range(3) for index in (0, -1))
    radius = (3 * volume / (4 * np.pi)) ** (1 / 3)
    row = dict(time=float(sim.time), volumes=volume.tolist(), centers=center.tolist(),
        target=sim.target.tolist(), max_volume_error=float(np.max(abs(volume / sim.target - 1))),
        peak_phi=p.reshape(len(p), -1).max(axis=1).tolist(),
        min_radius_voxels=float(np.min(radius / sim.dx)),
        epsilon_over_radius=(sim.config.interface_width / radius).tolist(),
        nearest_center_distance=distance.min(axis=1).tolist(),
        nearest_distance_over_equivalent_diameter=(distance.min(axis=1) / (2 * radius)).tolist(),
        boundary_occupancy=boundary, clipped_fraction=float(sim.clipped_fraction),
        components=[int(label(cell >= .5)[1]) for cell in p],
        shell_overlap=contact.tolist(), energy=energy_parts(p, sim.target, sim.config),
        visible_effective_volume_relative=float(np.max(abs(sim.volumes() / volume - 1))))
    row["doublet_geometry"] = (doublet_geometry(p, sim.dx, sim.config.extent)
                               if len(p) == 2 else dict(resolved=False, angle_degrees=None,
                               reason="A multi-cell aggregate has no single doublet contact angle"))
    return row


def stationarity(history, interval=.075, window=.3, limit=.01):
    """Finite-window drift diagnostic; an unresolved/transient result is valid."""
    end = history[-1]["time"]
    rows = [r for r in history if r["time"] >= end - window - 1e-12]
    if len(rows) < 3 or rows[-1]["time"] - rows[0]["time"] < window - interval - 1e-10:
        return dict(assessed=False, stationary=False, late_observables_stable=False,
            equilibrium_established=False, reason="Insufficient late observation window")
    changes = {}
    for key in ("volumes", "peak_phi", "nearest_center_distance"):
        values = np.asarray([r[key] for r in rows])
        changes[key] = float(np.max(np.ptp(values, axis=0) / np.maximum(abs(values[-1]), 1e-12)))
    energy = np.array([r["energy"]["total"] for r in rows])
    changes["energy"] = float(np.ptp(energy) / max(abs(energy[-1]), 1e-12))
    passed = max(changes.values()) <= limit
    return dict(assessed=True, stationary=bool(passed), late_observables_stable=bool(passed),
                equilibrium_established=False,
                interpretation="Finite-window drift only; stationary is a compatibility label, not equilibrium proof",
                relative_ranges=changes,
                limit=limit, window=[rows[0]["time"], end],
                reason=None if passed else "Still changing within the bounded observation window")


def run_case(spec, output):
    """Run one already registered CPU diagnostic into an exclusive directory."""
    output = Path(output)
    output.mkdir(parents=True, exist_ok=False)
    start = time.monotonic()
    sim = make_case(spec)
    end, interval = float(spec.get("end", 1.5)), float(spec.get("interval", .075))
    count, stride = round(end / sim.config.dt), round(interval / sim.config.dt)
    if end <= 0 or interval <= 0 or stride < 1 or not math.isclose(count * sim.config.dt, end, abs_tol=1e-12) or not math.isclose(stride * sim.config.dt, interval, abs_tol=1e-12):
        raise ValueError("End and observation interval must be positive integer clock multiples")
    limits = DEFAULT_CHECKS | spec.get("checks", {})
    history = [observe(sim)]
    write_json(output / "setup.json", dict(schema=SCHEMA, spec=spec, setup=sim.compaction_setup))
    write_json(output / "history.json", history)
    maximum, boundary, minimum, clipping = history[0]["max_volume_error"], history[0]["boundary_occupancy"], history[0]["min_radius_voxels"], 0.
    next_progress = time.monotonic()
    try:
        if history[0]["components"] != [1] * len(sim.ids):
            raise FloatingPointError("Compaction initial phi>=0.5 cores are not singly connected")
        for step in range(1, count + 1):
            advance(sim)
            volume = sim.volumes()
            maximum = max(maximum, float(np.max(abs(volume / sim.target - 1))))
            minimum = min(minimum, float(np.min((3 * volume / (4 * np.pi)) ** (1 / 3) / sim.dx)))
            clipping = max(clipping, sim.clipped_fraction)
            if clipping > limits["clipping"] or maximum >= limits["volume"] or minimum < limits["radius"]:
                raise FloatingPointError("Compaction step violated clipping, volume or radius gate")
            if step % stride == 0 or step == count:
                history.append(observe(sim))
                boundary = max(boundary, history[-1]["boundary_occupancy"])
                write_json(output / "history.json", history)
                if history[-1]["components"] != [1] * len(sim.ids):
                    raise FloatingPointError("Compaction phi>=0.5 core connectivity gate failed")
                if boundary >= limits["boundary"]:
                    raise FloatingPointError("Compaction boundary occupancy gate failed")
            if time.monotonic() >= next_progress:
                elapsed = time.monotonic() - start
                write_json(output / "progress.json", dict(state="running", time=sim.time, end=end,
                    step=step, steps=count, seconds=elapsed, eta_seconds=elapsed * (count / step - 1)))
                next_progress = time.monotonic() + 40
        final = output / "endpoint.npz"
        np.savez_compressed(final, phi=sim.phi, phase_carry=sim.phase_carry,
            target=sim.target, metadata=np.array(json.dumps(dict(schema=SCHEMA, spec=spec,
                config=asdict(sim.config), setup=sim.compaction_setup, time=sim.time))))
        checks = dict(volume=maximum < limits["volume"], boundary=boundary < limits["boundary"],
                      radius=minimum >= limits["radius"], clipping=clipping <= limits["clipping"],
                      connectivity=all(r["components"] == [1] * len(sim.ids) for r in history))
        result = dict(schema=SCHEMA, complete=True, passed=bool(all(checks.values())), checks=checks,
            maxima=dict(volume=maximum, boundary=boundary, clipping=clipping), min_radius=minimum,
            seconds=time.monotonic() - start, observations=len(history),
            stationarity=stationarity(history, interval=interval,
                window=float(spec.get("stationarity_window", .3)),
                limit=float(spec.get("stationarity_relative", .01))),
            endpoint=history[-1], endpoint_sha256=_sha(final),
            saved_sha256={name: _sha(output / name) for name in
                          ("history.json", "setup.json", "endpoint.npz")},
            interpretation="Bounded passive mechanics diagnostic; unresolved angles/transience are valid outcomes")
        write_json(output / "result.json", result)
        write_json(output / "progress.json", dict(state="complete", passed=result["passed"],
            time=sim.time, seconds=result["seconds"]))
        return result
    except Exception as error:
        write_json(output / "failure.json", dict(type=type(error).__name__, error=str(error), time=sim.time))
        write_json(output / "progress.json", dict(state="failed", time=sim.time,
            seconds=time.monotonic() - start, error=str(error)))
        raise


def main():
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--spec", type=Path, required=True,
                        help="Registered JSON specification for this single case")
    parser.add_argument("--output", type=Path, required=True,
                        help="Exclusive directory; existing output is never overwritten")
    args = parser.parse_args()
    result = run_case(json.loads(args.spec.read_text()), args.output)
    print(json.dumps(dict(passed=result["passed"], seconds=result["seconds"],
                          stationary=result["stationarity"]["stationary"])))


if __name__ == "__main__":
    main()
