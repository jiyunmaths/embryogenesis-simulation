"""Read-only audit of saved isolated-cell interface calibration paths.

Different interface widths are separate physical/model comparisons, not timestep
replicates.  Domain controls use exactly aligned central crops of pinned earlier
wide-domain fields; no interpolation or new integration is performed.
"""
from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import numpy as np


OLD_AUDIT = Path(__file__).resolve().parents[1]/"2026-11-07-mechanical-calibration/assess.py"
_spec = importlib.util.spec_from_file_location("interface_calibration_old_saved_audit", OLD_AUDIT)
old = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(old)
SCHEMA = "isolated-interface-saved-audit-v1"
REFERENCE_WIDTH = .085
SAVED_FILES = ("setup.json", "history.json", "initial.npz", "endpoint.npz")
digest = old.digest


def _read(path):
    return json.loads(Path(path).read_text())


def _equal(first, second, tolerance=1e-12):
    try:
        a, b = old._arrays(first, second)
        return bool(np.allclose(a, b, rtol=tolerance, atol=tolerance))
    except (ValueError, TypeError):
        return False


def _width(spec):
    width = float(spec.get("interface_width", spec.get("width", np.nan)))
    if not np.isfinite(width) or width <= 0:
        raise ValueError("Positive finite interface width required")
    if "width" in spec and float(spec["width"]) != width:
        raise ValueError("width differs from interface_width")
    return width


def _metadata(path):
    with np.load(path, allow_pickle=False) as saved:
        if "metadata" not in saved:
            raise ValueError("Missing NPZ mechanical/physical clock metadata")
        return json.loads(str(saved["metadata"]))


def verify_metadata(metadata, spec, expected_time):
    """Independently verify fixed planar tension and physical/native clocks."""
    errors = []
    width, physical_dt = _width(spec), float(spec["dt"])
    expected_mobility = REFERENCE_WIDTH/width
    config, setup = metadata.get("config", {}), metadata.get("setup", {})
    mobility = metadata.get("mobility", setup.get("mobility"))
    if mobility is None or not _equal(mobility, expected_mobility):
        errors.append("mobility differs from reference_width/interface_width")
    gamma = config.get("surface_tension")
    if gamma is None or not _equal(float(gamma)*width, REFERENCE_WIDTH):
        errors.append("surface_tension*interface_width is not fixed")
    if not _equal(config.get("interface_width", np.nan), width):
        errors.append("native interface width differs from registered width")
    if not _equal(metadata.get("physical_dt", np.nan), physical_dt):
        errors.append("physical dt metadata differs from registered dt")
    if not _equal(config.get("dt", np.nan), physical_dt*expected_mobility):
        errors.append("native mechanical dt is not mobility*physical dt")
    if not _equal(metadata.get("time", np.nan), expected_time):
        errors.append("NPZ physical time differs from registered endpoint")
    for name in ("grid", "extent"):
        if not _equal(config.get(name, np.nan), spec[name]):
            errors.append(f"native {name} differs from registered setup")
    for name, value in (("mobility", expected_mobility), ("physical_dt", physical_dt),
                        ("mechanical_dt", physical_dt*expected_mobility),
                        ("reference_width", REFERENCE_WIDTH),
                        ("surface_tension", expected_mobility),
                        ("interface_width", width)):
        if not _equal(setup.get(name, np.nan), value):
            errors.append(f"saved setup {name} differs from physical scaling")
    sigma = REFERENCE_WIDTH*np.sqrt(2)/6
    if not _equal(setup.get("planar_sigma", setup.get("planar_surface_energy", np.nan)), sigma):
        errors.append("saved planar surface energy differs from fixed continuum target")
    for name in ("kind", "preparation", "grid", "extent", "radius", "dt", "interface_width"):
        if name in spec and metadata.get("spec", {}).get(name) != spec[name]:
            errors.append(f"NPZ spec differs from registered {name}")
    return dict(passed=not errors, errors=errors,
        expected_mobility=expected_mobility, physical_dt=physical_dt,
        mechanical_dt=(float(config["dt"]) if config.get("dt") is not None
                       and np.isfinite(config["dt"]) else None),
        fixed_gamma_width=float(gamma)*width if gamma is not None else None,
        fixed_mobility_width=float(mobility)*width if mobility is not None else None,
        continuum_planar_sigma=sigma,
        interpretation="Continuum planar sigma is a target; saved discrete finite-cell energy is a separate diagnostic")


def _physical_rhs_checks(history, mobility, spec):
    errors = []
    for index, row in enumerate(history):
        for source, destination in (("force_effective", "physical_rhs_effective"),
                                     ("force_visible", "physical_rhs_visible")):
            raw, scaled = row.get(source, {}), row.get(destination, {})
            for key in ("max_abs", "rms", "interface_rms"):
                a, b = raw.get(key), scaled.get(key)
                if a is None or b is None or not _equal(b, mobility*a):
                    errors.append(f"observation {index}: {destination}.{key} is not mobility-scaled")
            key = "discrete_directional_dissipation"
            if (key not in raw or "squared_rhs_integral" not in scaled or
                    not _equal(scaled["squared_rhs_integral"], mobility**2*raw[key])):
                errors.append(f"observation {index}: {destination} squared norm is not mobility-squared scaled")
            if (key not in raw or "energy_decay_rate" not in scaled or
                    not _equal(scaled["energy_decay_rate"], mobility*raw[key])):
                errors.append(f"observation {index}: {destination} energy decay is not mobility-scaled")
        raw = row.get("force_effective", {}).get("max_abs")
        if raw is None or not _equal(row.get("force_dynamic_max", np.nan), mobility*raw):
            errors.append(f"observation {index}: force_dynamic_max differs from physical RHS")
        for name, wanted in (("physical_dt", spec["dt"]),
                             ("mechanical_dt", mobility*spec["dt"]), ("mobility", mobility)):
            if not _equal(row.get(name), wanted):
                errors.append(f"observation {index}: {name} differs from physical scaling")
    return errors


def planar_diagnostic(spec):
    """Independently evaluate the finite-difference planar profile energy."""
    width, grid, extent = _width(spec), int(spec["grid"]), float(spec["extent"])
    dx, gamma = 2*extent/grid, REFERENCE_WIDTH/width
    coordinate = (np.arange(grid)+.5)*dx-extent
    p = 1/(1+np.exp(np.sqrt(2)*coordinate/width))
    discrete = float(gamma*((p*p*(1-p)**2).sum()*dx+
        .5*width**2*(np.diff(p)**2).sum()/dx))
    continuum = float(REFERENCE_WIDTH*np.sqrt(2)/6)
    return dict(continuum_target=continuum, discrete_planar_sigma=discrete,
                relative_discrete_difference=float(discrete/continuum-1),
                interface_width_over_spacing=float(width/dx))


def _stationarity(history, limits):
    """Independent physical-time candidate screen; not a numerical gate."""
    end, window = float(history[-1]["time"]), float(limits.get("late_window", .3))
    interval = float(history[-1]["time"]-history[-2]["time"]) if len(history) > 1 else np.inf
    rows = [r for r in history if r["time"] >= end-window-1e-12]
    base = dict(assessed=False, candidate_equilibrium=False, equilibrium_established=False)
    if len(rows) < 3 or rows[-1]["time"]-rows[0]["time"] < window-interval-1e-10:
        return dict(base, reason="Insufficient physical-time observation window")
    ranges = {}
    for key in ("volumes", "peak_phi"):
        values = np.asarray([r[key] for r in rows], dtype=float)
        ranges[key] = float(np.max(np.ptp(values, axis=0)/np.maximum(abs(values[-1]), 1e-12)))
    energy = np.asarray([r["energy"]["total"] for r in rows], dtype=float)
    ranges["energy"] = float(np.ptp(energy)/max(abs(energy[-1]), 1e-12))
    forces = np.asarray([r[key]["max_abs"] for r in rows
                         for key in ("physical_rhs_effective", "physical_rhs_visible")])
    finite = np.isfinite(list(ranges.values())).all() and np.isfinite(forces).all()
    drift_small = bool(finite and max(ranges.values()) <= limits.get("late_relative", .01))
    force_small = bool(finite and forces.max() <= limits.get("force_candidate", 1e-4))
    mask = all(r[k].get("interface_voxels", 0) > 0 for r in rows
               for k in ("physical_rhs_effective", "physical_rhs_visible"))
    connected = all(r["components"] == [1] for r in rows)
    return dict(base, assessed=True, relative_ranges=ranges,
        maximum_physical_force=float(forces.max()), late_observables_stable=drift_small,
        force_small=force_small, interface_masks_resolved=mask, connected_cores=connected,
        candidate_equilibrium=bool(drift_small and force_small and mask and connected),
        window=[float(rows[0]["time"]), end],
        interpretation="Small late drift and physical RHS only; not an equilibrium proof")


def compare_domains(small, wide, small_spec, wide_spec, limits):
    """Compare an exact central-half crop; retain full-domain physical volumes."""
    n, large = int(small_spec["grid"]), int(wide_spec["grid"])
    extent, large_extent = float(small_spec["extent"]), float(wide_spec["extent"])
    if large != 2*n or not _equal(large_extent, 2*extent):
        raise ValueError("Domain comparison requires a central-half grid and extent")
    start = (large-n)//2
    if large-n != 2*start:
        raise ValueError("Domain crop indices cannot align exactly")
    dx, large_dx = 2*extent/n, 2*large_extent/large
    x = (np.arange(n)+.5)*dx-extent
    large_x = (np.arange(large)+.5)*large_dx-large_extent
    alignment = float(abs(x-large_x[start:start+n]).max())
    if abs(dx-large_dx) > 1e-12 or alignment > 1e-12:
        raise ValueError("Domain crop coordinates do not align")
    crop = wide["field"][:, start:start+n, start:start+n, start:start+n]
    proxy = dict(wide, field=crop)
    comparison = old.compare_clocks(small, proxy, float(small_spec["radius"]), limits)
    peak = float(abs(np.asarray(small["peak_phi"])-np.asarray(wide["peak_phi"])).max())
    comparison["checks"]["peak_phi"] = peak < limits.get("peak", limits.get("field", .01))
    comparison["passed"] = bool(all(comparison["checks"].values()))
    h = crop*crop*(3-2*crop)
    cropped_volume = h.sum(axis=(1, 2, 3))*dx**3
    outside_volume = np.asarray(wide["volumes"])-cropped_volume
    return dict(comparison, crop=[start, start+n], coordinate_error_max=alignment,
        spacing=dx, peak_phi_absolute_difference=peak,
        reference_full_volumes=np.asarray(wide["volumes"]).tolist(),
        reference_cropped_volumes=cropped_volume.tolist(),
        reference_outside_crop_occupancy=outside_volume.tolist(),
        reference_outside_crop_fraction=(outside_volume/np.asarray(wide["volumes"])).tolist(),
        interpretation="Exact aligned crop for fields; volume and centroid gates retain full physical domains. No interpolation.")


def _load_spec(root, job, config):
    registered = job.get("spec", {})
    spec = _read(root/registered) if isinstance(registered, str) else dict(registered)
    for name in ("kind", "preparation", "radius", "grid", "extent", "dt", "panel"):
        if name in job and name in spec and job[name] != spec[name]:
            raise ValueError(f"registered specification differs from job {name}")
        if name in job:
            spec.setdefault(name, job[name])
    spec.setdefault("extent", config.get("extent", 1.12))
    width = _width(spec)
    if "width" in job and float(job["width"]) != width:
        raise ValueError("registered specification differs from job width")
    if spec.get("kind") != "single" or spec.get("preparation") != "isolated":
        raise ValueError("Only registered isolated-cell paths belong to this audit")
    return spec


def review(root):
    """Reconstruct saved evidence without writing or advancing any path."""
    root = Path(root)
    protocol = _read(root/"protocol.json")
    config, jobs = protocol["config"], protocol.get("jobs", [])
    limits = config["limits"]
    errors, pending, cases = [], [], {}
    old._verify_map(protocol.get("pinned_sha256"), root, root, errors, "registered pins")
    if not jobs or len({j["key"] for j in jobs}) != len(jobs):
        errors.append("Missing jobs or duplicate registered job key")
    reconstructed, specs, groups, spatial_groups = {}, {}, {}, {}
    candidates = []
    for job in jobs:
        key, directory = job["key"], root/"cases"/job["key"]
        local = []
        try:
            spec = _load_spec(root, job, config)
            specs[key] = spec
            group = (float(spec["radius"]), _width(spec), float(spec["extent"]), int(spec["grid"]))
            groups.setdefault(group, []).append(job)
            if job.get("panel", spec.get("panel")) == "main" and job["clock"] == "fine":
                spatial_groups.setdefault(group[:3], []).append(job)
            if not (directory/"result.json").is_file():
                pending.append(key)
                cases[key] = dict(complete=False, passed=False)
                if (directory/"failure.json").is_file():
                    cases[key]["failure"] = _read(directory/"failure.json")
                    errors.append(f"{key}: worker failed before a complete endpoint")
                continue
            result = _read(directory/"result.json")
            cases[key] = dict(complete=bool(result.get("complete")),
                worker_passed=bool(result.get("passed")), worker_checks=result.get("checks", {}))
            if not result.get("complete"):
                pending.append(key)
            if not result.get("passed") or not result.get("checks") or not all(result["checks"].values()):
                local.append("worker numerical gates failed or missing")
            saved = result.get("saved_sha256", {})
            old._verify_map(saved, root, directory, local, "saved files")
            for name in SAVED_FILES:
                if not any(Path(value).name == name for value in saved):
                    local.append(f"missing saved hash for {name}")
            setup = _read(directory/"setup.json")
            for owner, checks in (("worker", result.get("initial_checks")),
                                  ("setup", setup.get("initial_checks"))):
                if not checks or not all(checks.values()):
                    local.append(f"{owner} initial constraint checks failed or missing")
            for name in ("kind", "preparation", "radius", "grid", "extent", "dt", "interface_width"):
                if name in spec and setup.get("spec", {}).get(name) != spec[name]:
                    local.append(f"saved setup differs from registered {name}")
            history = _read(directory/"history.json")
            if not history:
                raise ValueError("No saved observation rows")
            end = float(spec.get("end", config.get("end", 1.5)))
            interval = float(spec.get("interval", config.get("interval", .075)))
            times = np.asarray([r["time"] for r in history], dtype=float)
            expected = np.arange(round(end/interval)+1)*interval
            if (times.shape != expected.shape or not np.isfinite(times).all() or
                    not np.allclose(times, expected, atol=1e-12, rtol=0.)):
                local.append("saved physical observation clock differs from registered interval")
            metadata = {}
            for name, wanted_time in (("initial.npz", 0.), ("endpoint.npz", end)):
                metadata[name] = verify_metadata(_metadata(directory/name), spec, wanted_time)
                local.extend(f"{name}: {e}" for e in metadata[name]["errors"])
            mobility = REFERENCE_WIDTH/_width(spec)
            local.extend(_physical_rhs_checks(history, mobility, spec))
            planar = planar_diagnostic(spec)
            for index, row in enumerate(history):
                if not _equal(row.get("continuum_sigma"), planar["continuum_target"]):
                    local.append(f"observation {index}: continuum planar sigma differs from fixed target")
                if not _equal(row.get("discrete_planar_sigma"), planar["discrete_planar_sigma"]):
                    local.append(f"observation {index}: discrete planar sigma differs from independent evaluation")
                if not _equal(row.get("interface_voxels"), planar["interface_width_over_spacing"]):
                    local.append(f"observation {index}: interface resolution differs from registered geometry")
            if planar["interface_width_over_spacing"] < limits.get("interface_voxels", 0.):
                local.append("registered interface resolution gate failed")
            first = old.reconstruct_endpoint(directory/"initial.npz", spec)
            last = old.reconstruct_endpoint(directory/"endpoint.npz", spec)
            reconstructed[key] = last
            local.extend("initial "+e for e in old._compare_saved(history[0], first))
            local.extend(old._compare_saved(history[-1], last))
            if "endpoint" in result:
                local.extend("worker "+e for e in old._compare_saved(result["endpoint"], last))
            initial = old._initial_checks(history, spec, config, limits, first)
            if not initial["passed"]:
                local.append("independent initial physical volume constraint failed")
            local.extend(old._sampled_checks(history, last, limits))
            stationary = _stationarity(history, limits)
            if stationary["candidate_equilibrium"]:
                candidates.append(key)
            cases[key].update(initial_constraints=initial, metadata=metadata,
                independent_initial=old._serializable_geometry(first),
                independent_endpoint=old._serializable_geometry(last),
                stationarity=stationary, worker_stationarity=result.get("stationarity"),
                planar_surface_energy=planar,
                observations=len(history), initial_energy=history[0].get("energy"),
                endpoint_energy=history[-1].get("energy"),
                epsilon_over_radius=history[-1].get("epsilon_over_radius"))
        except (OSError, ValueError, KeyError, TypeError, IndexError) as exc:
            local.append(f"independent saved audit failed: {exc}")
            cases.setdefault(key, dict(complete=False))
            if key not in pending and not (directory/"result.json").is_file():
                pending.append(key)
        cases[key]["passed"] = bool(not local and cases[key].get("complete"))
        cases[key]["errors"] = local
        errors.extend(f"{key}: {message}" for message in local)
    clock_pairs = []
    for (radius, width, extent, grid), members in sorted(groups.items()):
        base = dict(radius=radius, interface_width=width, extent=extent, grid=grid,
                    members=[m["key"] for m in members])
        clocks = {m["clock"]: m for m in members}
        if len(members) != 2 or set(clocks) != {"coarse", "fine"}:
            errors.append(f"{base}: expected coarse and fine paths at the same width and grid")
            clock_pairs.append(dict(base, complete=False, passed=False))
            continue
        a, b = clocks["coarse"]["key"], clocks["fine"]["key"]
        if a not in reconstructed or b not in reconstructed:
            clock_pairs.append(dict(base, complete=False, passed=False))
            continue
        comparison = old.compare_clocks(reconstructed[a], reconstructed[b], radius, limits)
        clock_pairs.append(dict(base, complete=True, **comparison))
        if not comparison["passed"]:
            errors.append(f"{base}: physical timestep comparison failed")
    spatial = []
    for (radius, width, extent), members in sorted(spatial_groups.items()):
        by_grid = {int(m["grid"]):m["key"] for m in members}
        if set(by_grid) == {120, 160}:
            a, b = by_grid[120], by_grid[160]
            if a in reconstructed and b in reconstructed:
                spatial.append(dict(radius=radius, interface_width=width, extent=extent,
                    first=a, second=b, observables=old.spatial_observables(reconstructed[a], reconstructed[b])))
    domain_pairs = []
    references = config.get("domain_references", {})
    for job in jobs:
        key = job["key"]
        if job.get("panel", specs.get(key, {}).get("panel")) != "domain":
            continue
        entry = dict(case=key, complete=False, passed=False)
        try:
            small_spec = specs[key]
            ref = references[f"g{int(small_spec['grid'])}_{job['clock']}"]
            directory = Path(ref["directory"])
            if not directory.is_absolute():
                directory = root/directory
            for name in ("initial.npz", "endpoint.npz", "history.json", "result.json"):
                if not any(old._locate(pin, root, root).resolve() == (directory/name).resolve()
                           for pin in protocol.get("pinned_sha256", {})):
                    raise ValueError(f"Domain reference {name} is not pinned")
            wide_result = _read(directory/"result.json")
            if not wide_result.get("complete") or not wide_result.get("passed"):
                raise ValueError("Domain reference numerical path is not accepted")
            wide_spec = _metadata(directory/"endpoint.npz")["spec"]
            wide_config = _metadata(directory/"endpoint.npz")["config"]
            if (int(wide_spec["grid"]) != int(ref["grid"]) or
                    not _equal(wide_spec["extent"], ref["extent"]) or
                    int(small_spec["grid"]) != int(ref["small_grid"]) or ref["clock"] != job["clock"] or
                    not _equal(wide_spec["radius"], small_spec["radius"]) or
                    not _equal(wide_spec["dt"], small_spec["dt"]) or
                    not _equal(wide_config["interface_width"], _width(small_spec)) or
                    not _equal(wide_config["surface_tension"], REFERENCE_WIDTH/_width(small_spec))):
                raise ValueError("Pinned domain reference does not match radius, width, clock and scaling")
            if key not in reconstructed:
                domain_pairs.append(entry)
                continue
            wide = old.reconstruct_endpoint(directory/"endpoint.npz", wide_spec)
            comparison = compare_domains(reconstructed[key], wide, small_spec, wide_spec, limits)
            entry.update(complete=True, reference=str(directory), **comparison)
            if not comparison["passed"]:
                errors.append(f"{key}: domain comparison failed")
        except (OSError, ValueError, KeyError, TypeError) as exc:
            entry["error"] = str(exc)
            errors.append(f"{key}: domain audit failed: {exc}")
        domain_pairs.append(entry)
    return dict(schema=SCHEMA, complete=not pending, passed=bool(not pending and not errors),
        errors=errors, pending=pending, cases=cases, clock_pairs=clock_pairs,
        spatial=spatial, domain_pairs=domain_pairs, candidate_equilibria=candidates,
        expected_paths=len(jobs), completed_paths=sum(bool(r.get("complete")) for r in cases.values()),
        interpretation="Isolated synthetic calibration, not embryo histories. Numerical acceptance is separate from finite candidate equilibrium and descriptive thin-interface trends.")


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", required=True)
    print(json.dumps(review(parser.parse_args().root), indent=2, allow_nan=False))
