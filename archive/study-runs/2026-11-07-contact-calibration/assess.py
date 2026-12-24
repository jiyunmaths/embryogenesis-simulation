"""Independent saved-field audit of the bounded passive contact panel.

Numerical acceptance does not require contact, high cores, binding or equilibrium.
Pair coefficients, preparation and physical geometry are separate comparisons;
they are never pooled as timestep replicates. This module performs no integration
and writes no study files.
"""
from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import numpy as np


INTERFACE_AUDIT = Path(__file__).resolve().parents[1] / "2026-11-07-interface-calibration/assess.py"
_module_spec = importlib.util.spec_from_file_location("contact_previous_interface_audit", INTERFACE_AUDIT)
interface = importlib.util.module_from_spec(_module_spec)
_module_spec.loader.exec_module(interface)
old = interface.old
digest = old.digest
SCHEMA = "thin-contact-saved-audit-v1"
SAVED_FILES = ("setup.json", "history.json", "initial.npz", "endpoint.npz")
WIDTH, MOBILITY, GAMMA = .0425, 2., 2.


def _read(path):
    return json.loads(Path(path).read_text())


def _equal(first, second):
    return interface._equal(first, second)


def _load_spec(root, job, config):
    registered = job.get("spec", {})
    spec = _read(root / registered) if isinstance(registered, str) else dict(registered)
    names = ("kind", "preparation", "branch", "radius", "grid", "extent", "dt", "adhesion", "repulsion")
    for name in names:
        if name in job and name in spec and job[name] != spec[name]:
            raise ValueError(f"Registered specification differs from job {name}")
        if name in job:
            spec.setdefault(name, job[name])
    spec.setdefault("extent", config.get("extent", 1.12))
    spec.setdefault("end", config.get("end", 3.))
    spec.setdefault("interval", config.get("interval", .075))
    width = interface._width(spec)
    if "width" in job and not _equal(job["width"], width):
        raise ValueError("Registered specification differs from job width")
    if not _equal(width, WIDTH):
        raise ValueError("Registered width differs from the thin-interface base")
    for name, value in (("surface_tension", GAMMA), ("mobility", MOBILITY),
                        ("reference_width", .085), ("reference_surface_tension", 1.),
                        ("volume_stiffness", 12.)):
        if name in spec and not _equal(spec[name], value):
            raise ValueError(f"Registered {name} differs from the fixed thin-interface control")
    for name in ("radius", "grid", "extent", "dt", "end", "interval"):
        if name not in spec or not np.isfinite(spec[name]) or spec[name] <= 0:
            raise ValueError(f"Positive finite registered {name} required")
    for name in ("adhesion", "repulsion"):
        if name not in spec or not np.isfinite(spec[name]) or spec[name] < 0:
            raise ValueError(f"Finite nonnegative registered {name} required")
    if not isinstance(spec.get("branch"), str) or not spec["branch"]:
        raise ValueError("An explicit registered branch is required")
    kind, prep, branch = spec.get("kind"), spec.get("preparation"), spec["branch"]
    if kind == "single":
        if prep != "isolated" or branch != "isolated" or spec["adhesion"] != 4. or spec["repulsion"] != 3.:
            raise ValueError("Isolated controls require the isolated branch with adhesion=4, repulsion=3")
    elif kind == "doublet":
        if prep not in ("tangent", "overlap"):
            raise ValueError("Registered doublet preparation must be tangent or overlap")
        registry = {item["key"]: item for item in config.get("branches", [])}
        if branch not in registry:
            raise ValueError("Doublet branch is not in the registered coefficient panel")
        for name in ("adhesion", "repulsion"):
            if not _equal(spec[name], registry[branch][name]):
                raise ValueError(f"Registered {name} differs from coefficient branch {branch}")
        if prep == "overlap" and not _equal(spec.get("overlap_fraction", config.get("overlap_fraction", .25)), .25):
            raise ValueError("Registered overlap differs from the prospective -.25R gap")
    else:
        raise ValueError("Registered kind must be single or doublet")
    return spec


def verify_metadata(metadata, spec, expected_time):
    """Check every saved coefficient declaration and both clock conventions."""
    result = interface.verify_metadata(metadata, spec, expected_time)
    errors = list(result["errors"])
    config, setup, declared = metadata.get("config", {}), metadata.get("setup", {}), metadata.get("spec", {})
    for name in ("adhesion", "repulsion", "branch", "radius", "end", "interval"):
        if name in spec and declared.get(name) != spec[name]:
            errors.append(f"NPZ spec differs from registered {name}")
    for name in ("adhesion", "repulsion"):
        for owner, values in (("config", config), ("setup", setup)):
            if not _equal(values.get(name), spec[name]):
                errors.append(f"saved {owner} {name} differs from registered coefficient")
        if "mechanical_config" in setup and not _equal(setup["mechanical_config"].get(name), spec[name]):
            errors.append(f"saved setup mechanical_config {name} differs from registered coefficient")
    for name, expected in (("volume_stiffness", 12.), ("surface_tension", GAMMA),
                           ("interface_width", WIDTH)):
        if not _equal(config.get(name), expected):
            errors.append(f"native {name} differs from the fixed thin-interface base")
    for name in ("feedback", "signaling", "differentiation", "polarity_enabled"):
        if config.get(name) is not False:
            errors.append(f"native {name} is not disabled")
    for name in ("fate_tension", "fate_adhesion", "polarity_tension", "signal_partition_noise"):
        if not _equal(config.get(name), 0.):
            errors.append(f"native {name} is not zero")
    if not _equal(setup.get("reference_surface_tension"), 1.):
        errors.append("saved reference surface tension differs from one")
    result.update(passed=not errors, errors=errors,
                  registered_adhesion=float(spec["adhesion"]), registered_repulsion=float(spec["repulsion"]))
    return result


def _stationarity(history, limits):
    """Independent full-window physical-force/drift screen, including separation."""
    base = dict(assessed=False, candidate_equilibrium=False, equilibrium_established=False)
    if not history:
        return dict(base, reason="No saved observations")
    end, window = float(history[-1]["time"]), float(limits.get("late_window", .3))
    rows = [row for row in history if row["time"] >= end - window - 1e-12]
    if (end < window - 1e-12 or len(rows) < 3 or
            abs(rows[0]["time"] - (end - window)) > 1e-10):
        return dict(base, reason="Insufficient full physical-time observation window")
    ranges = {}
    for name in ("volumes", "peak_phi", "nearest_center_distance"):
        if all(all(value is None for value in row[name]) for row in rows):
            continue
        values = np.asarray([row[name] for row in rows], dtype=float)
        ranges[name] = float(np.max(np.ptp(values, axis=0) / np.maximum(abs(values[-1]), 1e-12)))
    energy = np.asarray([row["energy"]["total"] for row in rows], dtype=float)
    ranges["energy"] = float(np.ptp(energy) / max(abs(energy[-1]), 1e-12))
    forces = np.asarray([row[key]["max_abs"] for row in rows
                         for key in ("physical_rhs_effective", "physical_rhs_visible")], dtype=float)
    finite = bool(np.isfinite(list(ranges.values())).all() and np.isfinite(forces).all())
    drift = bool(finite and max(ranges.values()) <= limits.get("late_relative", .01))
    small = bool(finite and forces.max() <= limits.get("force_candidate", 1e-4))
    count = len(history[-1]["volumes"])
    connected = all(row["components"] == [1] * count for row in rows)
    masks = all(row[key].get("interface_voxels", 0) > 0 for row in rows
                for key in ("physical_rhs_effective", "physical_rhs_visible"))
    return dict(base, assessed=True, candidate_equilibrium=bool(drift and small and connected and masks),
        late_observables_stable=drift, force_small=small, connected_cores=connected,
        interface_masks_resolved=masks, relative_ranges=ranges,
        maximum_physical_force=float(forces.max()) if finite else None,
        window=[float(rows[0]["time"]), end],
        interpretation="Finite-window physical-force and drift screen only; neither equilibrium nor binding is established")


def _group(spec):
    return (spec["kind"], spec["preparation"], spec["branch"], float(spec["radius"]),
            float(spec["interface_width"]), float(spec["extent"]), int(spec["grid"]),
            float(spec["adhesion"]), float(spec["repulsion"]))


def _group_record(group):
    return dict(zip(("kind", "preparation", "branch", "radius", "interface_width", "extent",
                     "grid", "adhesion", "repulsion"), group))


def _diagnostics(row):
    names = ("time", "axis_ratio", "peak_phi", "energy", "nearest_center_distance",
             "axial_contour_geometry", "doublet_geometry", "contact_geometry",
             "force_decomposition_effective", "force_decomposition_visible",
             "physical_rhs_effective", "physical_rhs_visible",
             "inner_half_radius_phase_mean", "high_core_volume", "high_core_fraction_of_target",
             "high_core_components", "high_core_overlap_volume")
    return {name: row[name] for name in names if name in row}


def _binding_comparisons(specs, histories, cases, jobs):
    singles, results = {}, []
    clocks = {job["key"]: job["clock"] for job in jobs}
    for key, spec in specs.items():
        if spec["kind"] == "single" and key in histories:
            match = (spec["radius"], spec["interface_width"], spec["extent"], spec["grid"],
                     clocks[key], float(histories[key][-1]["time"]))
            singles[match] = key
    for key, spec in specs.items():
        if spec["kind"] != "doublet":
            continue
        record = dict(case=key, branch=spec["branch"], preparation=spec["preparation"],
                      grid=spec["grid"], clock=clocks[key], complete=False)
        if key not in histories:
            results.append(dict(record, reason="Pair endpoint is pending"))
            continue
        pair = histories[key][-1]
        match = (spec["radius"], spec["interface_width"], spec["extent"], spec["grid"],
                 clocks[key], float(pair["time"]))
        single = singles.get(match)
        if single is None:
            results.append(dict(record, reason="Matched isolated control is unavailable"))
            continue
        control = histories[single][-1]
        reference_energy = 2 * float(control["energy"]["total"])
        excess = float(pair["energy"]["total"]) - reference_energy
        record.update(complete=True, isolated_control=single, pair_energy=float(pair["energy"]["total"]),
            twice_isolated_energy=reference_energy, excess_energy=excess,
            excess_over_twice_isolated_energy=excess / reference_energy if reference_energy > 0 else None,
            final_gap=pair.get("axial_contour_geometry", {}).get("gap"),
            final_center_separation=pair["nearest_center_distance"][0],
            high_core_fraction_of_target=pair.get("high_core_fraction_of_target"),
            pair_candidate_equilibrium=cases[key].get("stationarity", {}).get("candidate_equilibrium", False),
            isolated_candidate_equilibrium=cases[single].get("stationarity", {}).get("candidate_equilibrium", False),
            interpretation="Descriptive finite-time excess energy; no bound/unbound classifier or thermodynamic equilibrium claim")
        results.append(record)
    return results


def _preparation_comparisons(specs, histories, jobs):
    clocks = {job["key"]: job["clock"] for job in jobs}
    groups = {}
    for key, spec in specs.items():
        if spec["kind"] == "doublet" and key in histories:
            group = (spec["branch"], spec["radius"], spec["interface_width"], spec["extent"],
                     spec["grid"], spec["adhesion"], spec["repulsion"], clocks[key])
            groups.setdefault(group, {})[spec["preparation"]] = key
    results = []
    for group, members in sorted(groups.items()):
        if set(members) != {"tangent", "overlap"}:
            continue
        a, b = [histories[members[name]][-1] for name in ("tangent", "overlap")]
        ga, gb = [row.get("axial_contour_geometry", {}).get("gap") for row in (a, b)]
        radius = float(group[1])
        results.append(dict(branch=group[0], grid=group[4], clock=group[-1], members=members,
            center_separation_difference_over_radius=abs(a["nearest_center_distance"][0] - b["nearest_center_distance"][0]) / radius,
            gap_difference_over_radius=None if ga is None or gb is None else abs(ga - gb) / radius,
            tangent_energy=float(a["energy"]["total"]), overlap_energy=float(b["energy"]["total"]),
            peak_phi_max_difference=float(np.max(abs(np.asarray(a["peak_phi"]) - np.asarray(b["peak_phi"])))),
            interpretation="Descriptive preparation dependence at the bounded endpoint; no numerical acceptance gate"))
    return results


def review(root):
    """Audit saved fields, physical metadata and matched clock pairs without writing."""
    root = Path(root)
    protocol = _read(root / "protocol.json")
    config, jobs = protocol["config"], protocol.get("jobs", [])
    limits = config["limits"]
    errors, pending, cases = [], [], {}
    old._verify_map(protocol.get("pinned_sha256"), root, root, errors, "registered pins")
    if not jobs or len({job["key"] for job in jobs}) != len(jobs):
        errors.append("Missing jobs or duplicate registered job key")
    if "expected_paths" in protocol and protocol["expected_paths"] != len(jobs):
        errors.append("Registered job count differs from expected_paths")
    specs, reconstructed, histories, groups, spatial_groups = {}, {}, {}, {}, {}
    candidates, contacts = [], []
    for job in jobs:
        key, directory = job["key"], root / "cases" / job["key"]
        local = []
        try:
            spec = _load_spec(root, job, config)
            specs[key] = spec
            group = _group(spec)
            groups.setdefault(group, []).append(job)
            if job["clock"] == "fine":
                spatial_groups.setdefault(group[:6] + group[7:], []).append(job)
            if not (directory / "result.json").is_file():
                pending.append(key)
                cases[key] = dict(complete=False, passed=False)
                if (directory / "failure.json").is_file():
                    cases[key]["failure"] = _read(directory / "failure.json")
                    errors.append(f"{key}: worker failed before a complete endpoint")
                continue
            result = _read(directory / "result.json")
            cases[key] = dict(complete=bool(result.get("complete")), worker_passed=bool(result.get("passed")),
                              worker_checks=result.get("checks", {}))
            if not result.get("complete"):
                pending.append(key)
            if not result.get("passed") or not result.get("checks") or not all(result["checks"].values()):
                local.append("Worker numerical gates failed or missing")
            saved = result.get("saved_sha256", {})
            old._verify_map(saved, root, directory, local, "saved files")
            for filename in SAVED_FILES:
                if not any(Path(name).name == filename for name in saved):
                    local.append(f"Missing saved hash for {filename}")
            setup = _read(directory / "setup.json")
            for owner, checks in (("worker", result.get("initial_checks")), ("setup", setup.get("initial_checks"))):
                if not checks or not all(checks.values()):
                    local.append(f"{owner} initial constraint checks failed or missing")
            for name in ("kind", "preparation", "branch", "radius", "grid", "extent", "dt", "interface_width", "adhesion", "repulsion"):
                if name in spec and setup.get("spec", {}).get(name) != spec[name]:
                    local.append(f"Saved setup spec differs from registered {name}")
            for name in ("adhesion", "repulsion"):
                if not _equal(setup.get("setup", {}).get(name), spec[name]):
                    local.append(f"Saved setup {name} differs from registered coefficient")
            history = _read(directory / "history.json")
            if not history:
                raise ValueError("No saved observation rows")
            end, interval = float(spec["end"]), float(spec["interval"])
            times = np.asarray([row["time"] for row in history], dtype=float)
            expected = np.arange(round(end / interval) + 1) * interval
            if (times.shape != expected.shape or not np.isfinite(times).all() or
                    not np.allclose(times, expected, rtol=0, atol=1e-12)):
                local.append("Saved physical observation clock differs from registered interval")
            metadata = {}
            for filename, time in (("initial.npz", 0.), ("endpoint.npz", end)):
                metadata[filename] = verify_metadata(interface._metadata(directory / filename), spec, time)
                local.extend(f"{filename}: {error}" for error in metadata[filename]["errors"])
            local.extend(interface._physical_rhs_checks(history, MOBILITY, spec))
            planar = interface.planar_diagnostic(spec)
            for index, row in enumerate(history):
                for name, wanted in (("adhesion", spec["adhesion"]), ("repulsion", spec["repulsion"]),
                                     ("continuum_sigma", planar["continuum_target"]),
                                     ("discrete_planar_sigma", planar["discrete_planar_sigma"]),
                                     ("interface_voxels", planar["interface_width_over_spacing"])):
                    if not _equal(row.get(name), wanted):
                        local.append(f"Observation {index}: {name} differs from registered coefficient/geometry")
            if planar["interface_width_over_spacing"] < limits.get("interface_voxels", 0.):
                local.append("Registered interface resolution gate failed")
            first = old.reconstruct_endpoint(directory / "initial.npz", spec)
            last = old.reconstruct_endpoint(directory / "endpoint.npz", spec)
            reconstructed[key], histories[key] = last, history
            local.extend("Initial " + error for error in old._compare_saved(history[0], first))
            local.extend(old._compare_saved(history[-1], last))
            if "endpoint" in result:
                local.extend("Worker " + error for error in old._compare_saved(result["endpoint"], last))
            initial = old._initial_checks(history, spec, config, limits, first)
            if not initial["passed"]:
                local.append("Independent initial physical volume/gap constraint failed")
            local.extend(old._sampled_checks(history, last, limits))
            stationary = _stationarity(history, limits)
            if stationary["candidate_equilibrium"]:
                candidates.append(key)
            if history[-1].get("doublet_geometry", {}).get("resolved"):
                contacts.append(key)
            cases[key].update(initial_constraints=initial, metadata=metadata,
                independent_initial=old._serializable_geometry(first),
                independent_endpoint=old._serializable_geometry(last), stationarity=stationary,
                worker_stationarity=result.get("stationarity"), planar_surface_energy=planar,
                initial_diagnostics=_diagnostics(history[0]), endpoint_diagnostics=_diagnostics(history[-1]),
                observations=len(history))
        except (OSError, ValueError, KeyError, TypeError, IndexError) as exc:
            local.append(f"Independent saved audit failed: {exc}")
            cases.setdefault(key, dict(complete=False))
            if key not in pending and not (directory / "result.json").is_file():
                pending.append(key)
        cases[key]["passed"] = bool(not local and cases[key].get("complete"))
        cases[key]["errors"] = local
        errors.extend(f"{key}: {error}" for error in local)
    clock_pairs = []
    for group, members in sorted(groups.items()):
        base = _group_record(group)
        base["members"] = [member["key"] for member in members]
        clocks = {member["clock"]: member for member in members}
        if len(members) != 2 or set(clocks) != {"coarse", "fine"}:
            clock_pairs.append(dict(base, complete=False, passed=False))
            errors.append(f"{base}: Expected exactly coarse and fine physical timestep paths")
            continue
        a, b = clocks["coarse"]["key"], clocks["fine"]["key"]
        if a not in reconstructed or b not in reconstructed:
            clock_pairs.append(dict(base, complete=False, passed=False))
            continue
        pair = old.compare_clocks(reconstructed[a], reconstructed[b], group[3], limits)
        peak = float(np.max(abs(reconstructed[a]["peak_phi"] - reconstructed[b]["peak_phi"])))
        pair["checks"]["peak_phi"] = peak <= limits.get("peak", .01)
        pair["peak_phi_absolute_difference"] = peak
        pair["passed"] = bool(all(pair["checks"].values()))
        clock_pairs.append(dict(base, complete=True, **pair))
        if not pair["passed"]:
            errors.append(f"{base}: Physical timestep comparison failed")
    spatial = []
    for group, members in sorted(spatial_groups.items()):
        by_grid = {int(specs[member["key"]]["grid"]): member["key"] for member in members}
        if len(by_grid) != 2:
            continue
        grids = sorted(by_grid)
        a, b = [by_grid[grid] for grid in grids]
        if a in reconstructed and b in reconstructed:
            first_spec = specs[a]
            spatial.append(dict(kind=first_spec["kind"], preparation=first_spec["preparation"],
                branch=first_spec["branch"], adhesion=first_spec["adhesion"], repulsion=first_spec["repulsion"],
                grids=grids, first=a, second=b,
                observables=old.spatial_observables(reconstructed[a], reconstructed[b])))
    return dict(schema=SCHEMA, complete=not pending, passed=bool(not pending and not errors),
        errors=errors, pending=pending, cases=cases, clock_pairs=clock_pairs, spatial=spatial,
        binding_comparisons=_binding_comparisons(specs, histories, cases, jobs),
        preparation_comparisons=_preparation_comparisons(specs, histories, jobs),
        candidate_equilibria=candidates, resolved_contact_proxies=contacts,
        expected_paths=len(jobs), completed_paths=sum(bool(case.get("complete")) for case in cases.values()),
        interpretation="Synthetic passive calibration, not embryo histories. Numerical acceptance, contact resolution, finite candidate equilibrium and descriptive binding comparisons are separate; no equilibrium or bound-state claim is established.")


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    print(json.dumps(review(parser.parse_args().root), indent=2, allow_nan=False))
