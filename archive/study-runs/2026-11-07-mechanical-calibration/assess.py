"""Read-only audit of saved passive-mechanics calibration paths.

Reconstruct geometry from visible phase plus carry without importing the setup,
observation or integration implementations.  Contact loss and a failed finite
equilibrium screen are outcomes, never reasons to discard a numerical path.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.ndimage import label


SCHEMA = "mech-calibration-saved-audit-v1"


def digest(path):
    value = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            value.update(block)
    return value.hexdigest()


def _read(path):
    return json.loads(Path(path).read_text())


def _arrays(first, second):
    a, b = np.asarray(first, dtype=float), np.asarray(second, dtype=float)
    if a.shape != b.shape or not np.isfinite(a).all() or not np.isfinite(b).all():
        raise ValueError("Matching finite arrays required")
    return a, b


def normalized_difference(first, second):
    a, b = _arrays(first, second)
    return float(np.max(abs(a-b)/np.maximum(1., np.maximum(abs(a), abs(b))), initial=0.))


def relative_difference(first, second):
    """Use physical relative error even when the cell volume is below one."""
    a, b = _arrays(first, second)
    return float(np.max(abs(a-b)/np.maximum(1e-30, np.maximum(abs(a), abs(b))), initial=0.))


def _locate(name, root, directory):
    value = Path(name)
    candidates = (value,) if value.is_absolute() else (directory/value, root/value)
    for candidate in candidates:
        if candidate.is_file():
            return candidate
    raise FileNotFoundError(str(name))


def _verify_map(mapping, root, directory, errors, prefix):
    if not isinstance(mapping, dict) or not mapping:
        errors.append(f"{prefix}: missing hash map")
        return
    for name, expected in mapping.items():
        try:
            path = _locate(name, root, directory)
            if not isinstance(expected, str) or digest(path) != expected:
                errors.append(f"{prefix}: hash mismatch: {name}")
        except (OSError, TypeError, ValueError) as exc:
            errors.append(f"{prefix}: {exc}")


def axial_geometry(phase, dx, extent):
    """Independent trilinear axis restriction and piecewise-linear crossings."""
    coordinates = (np.arange(phase.shape[1])+.5)*dx-extent
    def restrict(values, axis):
        right = int(np.searchsorted(coordinates, 0.))
        if right < len(coordinates) and abs(coordinates[right]) <= 1e-14:
            return np.take(values, right, axis=axis)
        if not 0 < right < len(coordinates):
            raise ValueError("Grid does not straddle the central axis")
        fraction = -coordinates[right-1]/(coordinates[right]-coordinates[right-1])
        return ((1-fraction)*np.take(values, right-1, axis=axis)+
                fraction*np.take(values, right, axis=axis))
    lines = restrict(restrict(phase, 3), 2)
    crossings = []
    for line in lines:
        selected = np.flatnonzero(line >= .5)
        if (not len(selected) or line.max() <= .5 or selected[0] == 0 or
                selected[-1] == len(line)-1 or np.any(np.diff(selected) != 1)):
            return dict(resolved=False, gap=None, crossings=crossings)
        first, last = int(selected[0]), int(selected[-1])
        left = (coordinates[first-1]+(.5-line[first-1])*
                (coordinates[first]-coordinates[first-1])/(line[first]-line[first-1]))
        right = (coordinates[last]+(.5-line[last])*
                 (coordinates[last+1]-coordinates[last])/(line[last+1]-line[last]))
        crossings.append([float(left), float(right)])
    if len(crossings) == 1:
        return dict(resolved=True, gap=None, crossings=crossings)
    left, right = np.argsort(np.mean(crossings, axis=1), kind="stable")
    return dict(resolved=True, gap=float(crossings[right][0]-crossings[left][1]),
                crossings=crossings)


def reconstruct_endpoint(path, spec):
    """Independent effective occupancy, geometry and core reconstruction."""
    grid, extent = int(spec["grid"]), float(spec.get("extent", 2.24))
    dx = 2*extent/grid
    with np.load(path, allow_pickle=False) as saved:
        visible = np.asarray(saved["phi"], dtype=float)
        carry = np.asarray(saved["phase_carry"], dtype=float)
        target = np.asarray(saved["target"], dtype=float)
    expected_count = 1 if spec["kind"] in ("single", "isolated") else 2
    if visible.shape != (expected_count, grid, grid, grid) or carry.shape != visible.shape:
        raise ValueError("Endpoint phase/carry shape differs from registered physical setup")
    if target.shape != (expected_count,) or not np.isfinite(target).all() or np.any(target <= 0):
        raise ValueError("Positive finite per-cell targets required")
    if not np.isfinite(visible).all() or not np.isfinite(carry).all():
        raise ValueError("Nonfinite phase or carry")
    phase = visible + carry
    if not np.isfinite(phase).all():
        raise ValueError("Nonfinite effective phase")
    occupancy = phase*phase*(3-2*phase)
    volume = occupancy.sum(axis=(1, 2, 3))*dx**3
    if not np.isfinite(volume).all() or np.any(volume <= 0):
        raise ValueError("Positive finite effective occupancy volumes required")
    coordinates = (np.arange(grid)+.5)*dx-extent
    centers = np.column_stack([
        np.sum(occupancy.sum(axis=tuple(j for j in (1, 2, 3) if j != axis))*coordinates,
               axis=1)*dx**3/volume for axis in (1, 2, 3)])
    union = occupancy.sum(axis=0)
    boundary = max(float(np.take(union, index, axis=axis).max())
                   for axis in (0, 1, 2) for index in (0, -1))
    radius = np.cbrt(3*volume/(4*np.pi))
    nearest = ([None] if expected_count == 1 else
               [float(np.linalg.norm(centers[1]-centers[0]))]*2)
    return dict(field=phase, target=target, volumes=volume, centers=centers,
        peak_phi=phase.reshape(expected_count, -1).max(axis=1),
        components=[int(label(p >= .5)[1]) for p in phase],
        core_voxels=[int(np.count_nonzero(p >= .5)) for p in phase],
        boundary_occupancy=boundary,
        max_volume_error=float(np.max(abs(volume/target-1))),
        min_radius_voxels=float(radius.min()/dx), nearest_center_distance=nearest,
        axial_contour_geometry=axial_geometry(phase, dx, extent))


def compare_clocks(first, second, radius, limits):
    """Compare reconstructed same-grid endpoints; carry is already included."""
    if not np.isfinite(radius) or radius <= 0:
        raise ValueError("Positive finite physical radius required")
    a, b = _arrays(first["field"], second["field"])
    ca, cb = _arrays(first["centers"], second["centers"])
    field = float(np.max(abs(a-b), initial=0.))
    volume = relative_difference(first["volumes"], second["volumes"])
    target = relative_difference(first["target"], second["target"])
    center = float(np.max(np.linalg.norm(ca-cb, axis=1), initial=0.)/radius)
    checks = dict(endpoint_field=field < limits.get("field", .01),
        endpoint_volume=volume < limits.get("relative_volume", .005),
        target_volume=target < limits.get("relative_volume", .005),
        center_position=center < limits.get("relative_center", .01))
    return dict(passed=bool(all(checks.values())), checks=checks,
        endpoint_field_max=field, relative_endpoint_volume=volume,
        relative_target_volume=target, center_displacement_over_radius=center)


def _compare_saved(row, reconstructed):
    errors = []
    for key in ("volumes", "target"):
        if relative_difference(row[key], reconstructed[key]) >= 1e-10:
            errors.append(f"saved endpoint {key} disagrees with effective fields")
    for key in ("centers", "peak_phi", "boundary_occupancy",
                "max_volume_error", "min_radius_voxels"):
        if normalized_difference(row[key], reconstructed[key]) >= 1e-10:
            errors.append(f"saved endpoint {key} disagrees with effective fields")
    for key in ("components", "core_voxels"):
        if key in row and row[key] != reconstructed[key]:
            errors.append(f"saved endpoint {key} disagrees with effective fields")
    if len(reconstructed["volumes"]) == 2:
        actual = reconstructed["axial_contour_geometry"]
        stored = row.get("axial_contour_geometry", {})
        if stored.get("resolved") != actual["resolved"]:
            errors.append("saved endpoint axial contour resolution disagrees with effective fields")
        if actual["gap"] is None:
            if stored.get("gap") is not None:
                errors.append("saved endpoint axial gap disagrees with effective fields")
        elif stored.get("gap") is None or normalized_difference(stored["gap"], actual["gap"]) >= 1e-10:
            errors.append("saved endpoint axial gap disagrees with effective fields")
    return errors


def _initial_checks(history, spec, config, limits, reconstructed=None):
    first = reconstructed if reconstructed is not None else history[0]
    radius = float(spec["radius"])
    wanted = 4*np.pi*radius**3/3
    volumes = np.asarray(first["volumes"], dtype=float)
    initial_volume = relative_difference(volumes, np.full_like(volumes, wanted))
    target_error = relative_difference(first["target"], np.full_like(volumes, wanted))
    checks = dict(initial_volume=initial_volume < limits.get("initial_volume", 1e-9),
                  physical_target=target_error < limits.get("initial_volume", 1e-9))
    output = dict(checks=checks, relative_initial_volume=initial_volume,
                  relative_physical_target=target_error)
    preparation = spec["preparation"]
    if preparation in ("tangent", "overlap"):
        geometry = first["axial_contour_geometry"]
        actual = geometry.get("axial_gap", geometry.get("gap"))
        if actual is None or not np.isfinite(actual):
            checks["initial_gap"] = False
            output["gap_error"] = None
        else:
            expected = (0. if preparation == "tangent" else
                        -float(spec.get("overlap_fraction", config.get("overlap_fraction", .25)))*radius)
            error = abs(float(actual)-expected)
            checks["initial_gap"] = error < limits.get("initial_gap", 1e-9)
            output.update(actual_gap=float(actual), requested_gap=expected, gap_error=error)
    output["passed"] = bool(all(checks.values()))
    return output


def _sampled_checks(history, reconstructed, limits):
    errors = []
    count = len(reconstructed["volumes"])
    for index, row in enumerate(history):
        bad = []
        if not np.isfinite(row["max_volume_error"]) or row["max_volume_error"] >= limits.get("volume", .05):
            bad.append("volume")
        if not np.isfinite(row["boundary_occupancy"]) or row["boundary_occupancy"] >= limits.get("boundary", 1e-8):
            bad.append("boundary")
        if not np.isfinite(row["min_radius_voxels"]) or row["min_radius_voxels"] < limits.get("radius", 4.):
            bad.append("radius")
        if row["clipped_fraction"] != limits.get("clipping", 0.):
            bad.append("clipping")
        if row["components"] != [1]*count:
            bad.append("connectivity")
        if bad:
            errors.append(f"observation {index}: numerical gates failed: {', '.join(bad)}")
    if reconstructed["components"] != [1]*count:
        errors.append("independently reconstructed endpoint cores disconnected or absent")
    if reconstructed["boundary_occupancy"] >= limits.get("boundary", 1e-8):
        errors.append("independent endpoint boundary gate failed")
    if reconstructed["max_volume_error"] >= limits.get("volume", .05):
        errors.append("independent endpoint volume gate failed")
    if reconstructed["min_radius_voxels"] < limits.get("radius", 4.):
        errors.append("independent endpoint radius gate failed")
    return errors


def _serializable_geometry(reconstructed):
    return {key: value.tolist() if isinstance(value, np.ndarray) else value
            for key, value in reconstructed.items() if key != "field"}


def spatial_observables(first, second):
    result = {}
    for key in ("volumes", "centers", "target", "peak_phi", "boundary_occupancy"):
        a, b = first[key], second[key]
        result[key] = dict(first=np.asarray(a).tolist(), second=np.asarray(b).tolist(),
            normalized_difference=normalized_difference(a, b),
            relative_difference=relative_difference(a, b))
    result["interpretation"] = ("Descriptive different-grid physical observables only; "
        "no interpolated field comparison, acceptance gate, or thin-interface convergence claim.")
    return result


def review(root):
    """Return an audit without writing, changing or advancing the study."""
    root = Path(root)
    protocol = _read(root/"protocol.json")
    config = protocol["config"]
    limits = config["limits"]
    errors, pending, cases = [], [], {}
    _verify_map(protocol.get("pinned_sha256"), root, root, errors, "registered pins")
    jobs = protocol.get("jobs", [])
    if not jobs:
        errors.append("No registered jobs")
    if len({job["key"] for job in jobs}) != len(jobs):
        errors.append("Duplicate registered job key")
    grouped, spatial_groups, reconstructions = {}, {}, {}
    candidates, contacts = [], []
    for job in jobs:
        key = job["key"]
        try:
            registered = job.get("spec", {})
            registered = _read(root/registered) if isinstance(registered, str) else registered
            spec = {**{name:job[name] for name in ("kind", "preparation", "radius", "grid")},
                    **registered}
            for name in ("kind", "preparation", "radius", "grid", "dt"):
                if name in job and spec.get(name) != job[name]:
                    errors.append(f"{key}: registered specification differs from job {name}")
        except (OSError, ValueError, KeyError, TypeError) as exc:
            errors.append(f"{key}: cannot load registered specification: {exc}")
            pending.append(key)
            cases[key] = dict(complete=False, passed=False, errors=[str(exc)])
            continue
        spec.setdefault("extent", config.get("extent", 2.24))
        group = (spec["kind"], spec["preparation"], float(spec["radius"]), int(spec["grid"]))
        grouped.setdefault(group, []).append(job)
        if job["clock"] == "fine" and np.isclose(float(spec["radius"]), .2):
            spatial_groups.setdefault(group[:3], []).append(job)
        directory = root/"cases"/key
        result_path = directory/"result.json"
        if not result_path.is_file():
            pending.append(key)
            record = dict(complete=False, passed=False)
            if (directory/"failure.json").is_file():
                record["failure"] = _read(directory/"failure.json")
                errors.append(f"{key}: worker failed before a complete endpoint")
            cases[key] = record
            continue
        local_errors = []
        try:
            result = _read(result_path)
            cases[key] = dict(complete=bool(result.get("complete")),
                worker_passed=bool(result.get("passed")), worker_checks=result.get("checks", {}))
            if not result.get("complete"):
                pending.append(key)
            if not result.get("passed") or not result.get("checks") or not all(result["checks"].values()):
                local_errors.append("worker numerical gates failed or missing")
            saved_hashes = result.get("saved_sha256", {})
            _verify_map(saved_hashes, root, directory, local_errors, "saved files")
            for required in ("setup.json", "history.json", "initial.npz", "endpoint.npz"):
                if not any(Path(name).name == required for name in saved_hashes):
                    local_errors.append(f"missing saved hash for {required}")
            setup = _read(directory/"setup.json")
            for owner, initial_checks in (("worker", result.get("initial_checks")),
                                          ("setup", setup.get("initial_checks"))):
                if not initial_checks or not all(initial_checks.values()):
                    local_errors.append(f"{owner} initial constraint checks failed or missing")
            setup_spec = setup.get("spec", {})
            for name in ("kind", "preparation", "radius", "grid", "dt"):
                if name in spec and setup_spec.get(name) != spec[name]:
                    local_errors.append(f"saved setup differs from registered {name}")
            history = _read(directory/"history.json")
            if not history:
                raise ValueError("No saved observation rows")
            times = np.asarray([row["time"] for row in history], dtype=float)
            end = float(spec.get("end", config.get("end", 1.5)))
            if (not np.isfinite(times).all() or times[0] != 0. or
                    np.any(np.diff(times) <= 0) or abs(times[-1]-end) > 1e-12):
                local_errors.append("observation times do not span the registered bounded run")
            interval = float(spec.get("interval", config.get("interval", .075)))
            expected_times = np.arange(round(end/interval)+1)*interval
            if times.shape != expected_times.shape or not np.allclose(times, expected_times,
                    rtol=0., atol=1e-12):
                local_errors.append("saved observation clock differs from registered interval")
            reconstructed = reconstruct_endpoint(directory/"endpoint.npz", spec)
            reconstructions[key] = reconstructed
            local_errors.extend(_compare_saved(history[-1], reconstructed))
            if "endpoint" in result:
                local_errors.extend("worker "+err for err in _compare_saved(result["endpoint"], reconstructed))
            local_errors.extend(_sampled_checks(history, reconstructed, limits))
            initial_fields = reconstruct_endpoint(directory/"initial.npz", spec)
            local_errors.extend("initial "+err for err in _compare_saved(history[0], initial_fields))
            initial = _initial_checks(history, spec, config, limits, initial_fields)
            if not initial["passed"]:
                local_errors.append("initial volume/gap constraints failed")
            cases[key].update(initial_constraints=initial,
                independent_initial=_serializable_geometry(initial_fields),
                independent_endpoint=_serializable_geometry(reconstructed),
                stationarity=result.get("stationarity"), endpoint_geometry=history[-1].get("doublet_geometry"),
                actual_axial_geometry=history[-1].get("axial_contour_geometry"),
                observations=len(history))
            if result.get("stationarity", {}).get("candidate_equilibrium"):
                candidates.append(key)
            if history[-1].get("doublet_geometry", {}).get("resolved"):
                contacts.append(key)
        except (OSError, ValueError, KeyError, TypeError, IndexError) as exc:
            local_errors.append(f"independent saved audit failed: {exc}")
        cases[key]["passed"] = bool(not local_errors and cases[key].get("complete"))
        cases[key]["errors"] = local_errors
        errors.extend(f"{key}: {message}" for message in local_errors)
    clock_pairs = []
    for (kind, prep, radius, grid), members in sorted(grouped.items()):
        base = dict(kind=kind, preparation=prep, radius=radius, grid=grid,
                    members=[member["key"] for member in members])
        clocks = {member["clock"]:member for member in members}
        if len(members) != 2 or set(clocks) != {"coarse", "fine"}:
            errors.append(f"{kind}/{prep}/{radius}/{grid}: expected coarse and fine timestep paths")
            clock_pairs.append(dict(base, complete=False, passed=False))
            continue
        first, second = clocks["coarse"]["key"], clocks["fine"]["key"]
        if first not in reconstructions or second not in reconstructions:
            clock_pairs.append(dict(base, complete=False, passed=False))
            continue
        try:
            comparison = compare_clocks(reconstructions[first], reconstructions[second], radius, limits)
            clock_pairs.append(dict(base, complete=True, **comparison))
            if not comparison["passed"]:
                errors.append(f"{kind}/{prep}/{radius}/{grid}: timestep comparison failed")
        except (ValueError, TypeError) as exc:
            errors.append(f"{kind}/{prep}/{radius}/{grid}: timestep audit failed: {exc}")
            clock_pairs.append(dict(base, complete=False, passed=False, error=str(exc)))
    spatial = []
    for (kind, prep, radius), members in sorted(spatial_groups.items()):
        by_grid = {int(member["grid"]):member["key"] for member in members}
        if 120 in by_grid and 160 in by_grid:
            a, b = by_grid[120], by_grid[160]
            if a in reconstructions and b in reconstructions:
                spatial.append(dict(kind=kind, preparation=prep, radius=radius, first=a, second=b,
                    observables=spatial_observables(reconstructions[a], reconstructions[b])))
    return dict(schema=SCHEMA, complete=not pending, passed=bool(not pending and not errors),
        errors=errors, pending=pending, cases=cases, clock_pairs=clock_pairs, spatial=spatial,
        candidate_equilibria=candidates, resolvedcontacts=contacts,
        expected_paths=len(jobs), completed_paths=sum(bool(r.get("complete")) for r in cases.values()),
        interpretation=("Numerical acceptance is separate from contact persistence and the finite "
            "candidate-equilibrium screen. Synthetic calibration paths are not embryo histories."))


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", required=True)
    args = parser.parse_args()
    print(json.dumps(review(args.root), indent=2, allow_nan=False))
