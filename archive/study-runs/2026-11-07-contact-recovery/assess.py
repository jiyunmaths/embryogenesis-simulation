"""Read-only independent audit of the registered passive recovery experiment.

No integration and no Numba calls occur here. Every published field is restored
through the restricted passive checkpoint reader, which independently evaluates
the unchanged float64 energy-gradient diagnostics on both field representations.
Numerical acceptance is separate from finite-window recovery and binding screens.
"""
from __future__ import annotations

import hashlib
import importlib.util
import json
import math
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SCHEMA = "contact-recovery-independent-audit-v1"


def _module(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _read(path):
    def invalid(value):
        raise ValueError("Nonfinite JSON constant: " + value)
    return json.loads(Path(path).read_text(), parse_constant=invalid)


def digest(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def _safe(base, name):
    name = Path(name)
    path = (base / name).resolve()
    if name.is_absolute() or not path.is_relative_to(base.resolve()):
        raise ValueError("Artifact path leaves its registered directory: " + str(name))
    return path


def _verify_map(mapping, base=None):
    if not isinstance(mapping, dict) or not mapping:
        raise ValueError("Missing nonempty artifact/input hash map")
    for name, wanted in mapping.items():
        path = Path(name) if base is None else _safe(base, name)
        if not isinstance(wanted, str) or digest(path) != wanted:
            raise ValueError("Pinned artifact changed: " + str(path))
    return len(mapping)


def _metadata(path):
    with np.load(path, allow_pickle=False) as saved:
        return json.loads(str(saved["metadata"]))


def _fields(path):
    with np.load(path, allow_pickle=False) as saved:
        visible, carry = saved["phi"], saved["phase_carry"]
        if visible.dtype != np.float32 or carry.dtype != np.float64 or visible.shape != carry.shape:
            raise ValueError("Matching float32 phase and float64 carry required")
        effective = visible.astype(np.float64) + carry
        if not np.isfinite(effective).all():
            raise ValueError("Nonfinite effective field")
        return effective


def field_difference(first, second):
    a, b = _fields(first), _fields(second)
    if a.shape != b.shape:
        raise ValueError("Field comparison requires identical cell labels and grids")
    return float(np.max(abs(a - b)))


def _exact_fields(first, second):
    with np.load(first, allow_pickle=False) as a, np.load(second, allow_pickle=False) as b:
        return all(np.array_equal(a[name], b[name]) for name in ("phi", "phase_carry", "target"))


def _row_at(history, time):
    matching = [row for row in history if abs(row["time"] - time) <= 1e-10]
    if len(matching) != 1:
        raise ValueError("Exactly one saved observation required at physical time " + str(time))
    return matching[0]


def window_rows(history, end, interval, window):
    count = round(window / interval)
    if count < 2 or not math.isclose(count * interval, window, abs_tol=1e-12, rel_tol=0.):
        raise ValueError("A complete registered late window is required")
    return [_row_at(history, end - window + i * interval) for i in range(count + 1)]


def sample_times(job, config):
    if job["kind"] == "single":
        return []
    ends = [config["end"]]
    if job["phase"] == "baseline":
        ends.insert(0, config["checkpoint_time"])
    interval, window = config["interval"], config["limits"]["late_window"]
    count = round(window / interval)
    return [round(end - window + i * interval, 12) for end in ends for i in range(count + 1)]


def numerical_rows(history, limits, count):
    """Independent sampled quality gates; high-purity interiors are physical outcomes."""
    errors = []
    for index, row in enumerate(history):
        numeric = (row["volumes"] + row["peak_phi"] + row["min_phi"] +
                   [row["max_volume_error"], row["boundary_occupancy"],
                    row["min_radius_voxels"], row["clipped_fraction"], row["interface_voxels"]])
        volume, target = np.asarray(row["volumes"]), np.asarray(row["target"])
        shapes = volume.shape == target.shape == (count,)
        positive = bool(shapes and np.all(volume > 0) and np.all(target > 0))
        volume_error = float(np.max(abs(volume / target - 1))) if positive else np.inf
        gates = dict(finite=np.isfinite(numeric).all(), positive_volume=positive,
            volume=max(row["max_volume_error"], volume_error) < limits["volume"],
            boundary=row["boundary_occupancy"] < limits["boundary"],
            radius=row["min_radius_voxels"] >= limits["radius"],
            clipping=row["clipped_fraction"] <= limits["clipping"],
            connectivity=row["components"] == [1] * count,
            interface=row["interface_voxels"] >= limits["interface_voxels"])
        errors.extend(f"Observation {index}: numerical {name} gate failed" for name, passed in gates.items() if not passed)
    return errors


def core_integrity(rows, limits):
    count = len(rows[0]["volumes"]) if rows else 0
    intact = bool(rows) and all(
        row.get("high_core_components") == [limits["high_core_components"]] * count and
        len(row.get("high_core_volume", [])) == count and
        all(value > 0 for value in row["high_core_volume"]) and
        (count == 1 or row.get("high_core_overlap_volume") == limits["high_core_overlap_volume"])
        for row in rows)
    return dict(passed=bool(intact), threshold=limits["high_core_threshold"],
                interpretation="Individual high-purity cores; physical integrity, not numerical acceptance")


def stationarity(rows, limits, recovery_limits):
    """Require every one of the five registered observations, both physical RHSs."""
    ranges = {}
    for key in ("volumes", "peak_phi", "nearest_center_distance"):
        if all(all(value is None for value in row[key]) for row in rows):
            continue
        values = np.asarray([row[key] for row in rows], dtype=float)
        ranges[key] = float(np.max(np.ptp(values, axis=0) / np.maximum(abs(values[-1]), 1e-12)))
    energy = np.asarray([row["energy"]["total"] for row in rows], dtype=float)
    ranges["energy"] = float(np.ptp(energy) / max(abs(energy[-1]), 1e-12))
    force = [row[key]["max_abs"] for row in rows for key in ("physical_rhs_effective", "physical_rhs_visible")]
    finite = bool(np.isfinite(list(ranges.values()) + force).all() and min(force) >= 0)
    drift = bool(finite and max(ranges.values()) <= limits["late_relative"])
    small = bool(finite and max(force) <= limits["force_candidate"])
    connected = all(row["components"] == [1] * len(row["volumes"]) for row in rows)
    masks = all(row[key]["interface_voxels"] > 0 for row in rows
                for key in ("physical_rhs_effective", "physical_rhs_visible"))
    cores = core_integrity(rows, recovery_limits)
    return dict(assessed=True, candidate_equilibrium=bool(drift and small and connected and masks and cores["passed"]),
        relative_ranges=ranges, maximum_physical_force=float(max(force)), late_observables_stable=drift,
        force_small=small, connected_cores=connected, interface_masks_resolved=masks,
        high_core_integrity=cores, window=[rows[0]["time"], rows[-1]["time"]],
        equilibrium_established=False,
        interpretation="Finite-window force/drift/core screen; no asymptotic or global-stability proof")


def compare_rows(first, second, isolated, field_max, radius, limits):
    reference = 2. * float(isolated["energy"]["total"])
    if not np.isfinite(reference) or reference <= 0:
        raise ValueError("Positive same-clock isolated-pair energy reference required")
    ga, gb = (row["axial_contour_geometry"].get("gap") for row in (first, second))
    gap = None if ga is None or gb is None else abs(ga - gb) / radius
    values = dict(separation_over_radius=abs(first["nearest_center_distance"][0] - second["nearest_center_distance"][0]) / radius,
        gap_over_radius=gap, energy_over_isolated_pair=abs(first["energy"]["total"] - second["energy"]["total"]) / reference,
        field=float(field_max))
    checks = {name: value is not None and np.isfinite(value) and value <= limits[name]
              for name, value in values.items()}
    return dict(time=first["time"], values=values, checks={k: bool(v) for k, v in checks.items()},
                passed=bool(all(checks.values())), twice_isolated_energy=reference)


def compare_window(first_key, second_key, end, histories, jobs, directories, samples, config):
    first_job = jobs[first_key]
    isolated_key = f"baseline_single_isolated_g160_{first_job['clock']}"
    if first_job["clock"] != jobs[second_key]["clock"]:
        raise ValueError("Physical state comparisons must use the same clock")
    times = [row["time"] for row in window_rows(histories[first_key], end, config["interval"], config["limits"]["late_window"])]
    rows = []
    for time in times:
        code = f"{time:.3f}"
        first, second = _row_at(histories[first_key], time), _row_at(histories[second_key], time)
        value = field_difference(directories[first_key] / samples[first_key][code],
                                 directories[second_key] / samples[second_key][code])
        rows.append(compare_rows(first, second, _row_at(histories[isolated_key], time),
                                 value, .2, config["recovery_limits"]))
    return dict(first=first_key, second=second_key, end=end, rows=rows,
                passed=all(row["passed"] for row in rows), fixed_labels=True, alignment=False)


def clock_comparison(first_path, second_path, first, second, radius, limits):
    a, b = np.asarray(first["volumes"]), np.asarray(second["volumes"])
    v = float(np.max(abs(a - b) / np.maximum(1e-30, np.maximum(abs(a), abs(b)))))
    ta, tb = np.asarray(first["target"]), np.asarray(second["target"])
    target = float(np.max(abs(ta - tb) / np.maximum(1e-30, np.maximum(abs(ta), abs(tb)))))
    center = float(np.max(np.linalg.norm(np.asarray(first["centers"]) - np.asarray(second["centers"]), axis=1)) / radius)
    peak = float(np.max(abs(np.asarray(first["peak_phi"]) - np.asarray(second["peak_phi"]))))
    field = field_difference(first_path, second_path)
    checks = dict(field=field <= limits["field"], volume=v <= limits["relative_volume"],
                  target=target <= limits["relative_volume"],
                  center=center <= limits["relative_center"], peak=peak <= limits["peak"])
    return dict(passed=bool(all(checks.values())), checks=checks,
        effective_field_max=field, relative_volume=v, relative_target=target,
        center_over_radius=center, peak_absolute=peak)


def _check_spec(job, spec, config):
    for name, value in job.items():
        if name != "spec" and spec.get(name) != value:
            raise ValueError("Spec/job disagreement: " + name)
    start = config["source_time"] if job["phase"] == "baseline" else config["checkpoint_time"]
    expected = dict(start=start, end=config["end"], checkpoint_time=config["checkpoint_time"],
                    interval=config["interval"], source_root=config["source_root"])
    for name, value in expected.items():
        if spec.get(name) != value:
            raise ValueError("Spec/config disagreement: " + name)
    if spec["dt"] != config["clocks"][job["clock"]] or spec["grid"] != config["grid"]:
        raise ValueError("Unregistered physical clock or spatial grid")
    if "field_sample_times" in spec and spec["field_sample_times"] != sample_times(job, config):
        raise ValueError("Spec field sampling schedule differs from registered full late windows")


def _check_extrema(result, history, limits):
    maxima = result.get("maxima", {})
    required = ("volume", "boundary", "clipping")
    if any(name not in maxima or not np.isfinite(maxima[name]) for name in required):
        raise ValueError("Missing finite per-step numerical extrema")
    minimum = result.get("min_radius", 0)
    if (maxima["volume"] >= limits["volume"] or maxima["boundary"] >= limits["boundary"] or
            maxima["clipping"] > limits["clipping"] or not np.isfinite(minimum) or minimum < limits["radius"]):
        raise ValueError("Per-step numerical extrema failed")
    for name, column in (("volume", "max_volume_error"), ("boundary", "boundary_occupancy"), ("clipping", "clipped_fraction")):
        if maxima[name] + 1e-14 < max(row[column] for row in history):
            raise ValueError("Per-step extrema contradict saved observations: " + name)
    if result["min_radius"] > min(row["min_radius_voxels"] for row in history) + 1e-12:
        raise ValueError("Per-step minimum radius contradicts observations")


def _verify_translation(prepared, initial, direction):
    with np.load(prepared, allow_pickle=False) as a, np.load(initial, allow_pickle=False) as b:
        for name in ("phi", "phase_carry"):
            values = a[name]
            if direction == 0:
                wanted = values
            else:
                if len(values) != 2:
                    raise ValueError("Only doublets can receive opposing translations")
                wanted = np.zeros_like(values)
                for cell, shift in enumerate((-direction, direction)):
                    destination = slice(1, None) if shift > 0 else slice(None, -1)
                    source = slice(None, -1) if shift > 0 else slice(1, None)
                    wanted[cell, destination] = values[cell, source]
            if not np.array_equal(wanted, b[name]):
                raise ValueError("Initial field is not its exact registered integer-voxel translation: " + name)
        if not np.array_equal(a["target"], b["target"]):
            raise ValueError("Perturbation changed cell target volumes")
    if direction:
        before, after = _metadata(prepared), _metadata(initial)
        old, new = before["observation"], after["observation"]
        volumes = np.asarray(old["volumes"])
        relative = np.max(abs(np.asarray(new["volumes"]) / volumes - 1))
        dx = 2 * before["config"]["extent"] / before["config"]["grid"]
        expected = np.asarray(old["centers"]).copy()
        expected[:, 0] += np.asarray((-direction, direction)) * dx
        center_error = np.max(np.linalg.norm(np.asarray(new["centers"]) - expected, axis=1)) / .2
        if relative > 1e-10 or center_error > 1e-8:
            raise ValueError("Integer perturbation failed independent volume/centroid preservation")


def _verify_provenance(protocol, root):
    config = protocol["config"]
    checked = _verify_map(protocol.get("pinned_sha256"))
    source_root = Path(config["source_root"])
    source_path = source_root / "protocol.json"
    if digest(source_path) != config["source_protocol_sha256"]:
        raise ValueError("Original source protocol changed")
    source = _read(source_path)
    checked += _verify_map(source.get("pinned_sha256"))
    review_path = Path(config.get("source_review", "review-execution.json"))
    if not review_path.is_absolute():
        review_path = source_root / review_path
    if digest(review_path) != config["source_review_sha256"]:
        raise ValueError("Original independent source review changed")
    review = _read(review_path)
    if review.get("complete") is not True or review.get("passed") is not True:
        raise ValueError("The original source study is not completely accepted")
    if len(source.get("jobs", [])) != 36:
        raise ValueError("The source contact panel must contain all 36 paths")
    for job in source["jobs"]:
        directory = source_root / "cases" / job["key"]
        result = _read(directory / "result.json")
        if result.get("complete") is not True or result.get("passed") is not True:
            raise ValueError("An original source path is incomplete or failed: " + job["key"])
        saved = result.get("saved_sha256", {})
        if set(saved) != {"setup.json", "history.json", "initial.npz", "endpoint.npz"}:
            raise ValueError("Missing original source artifact hashes")
        checked += _verify_map(saved, directory)
    # The explicit qualification source remains distinct from this new assay.
    qualification_path = Path(config["source_qualification"])
    if digest(qualification_path) != config["source_qualification_sha256"]:
        raise ValueError("Numba qualification evidence changed")
    qualification = _read(qualification_path)
    if (qualification.get("passed") is not True or
            qualification.get("protocol_sha256") != config["source_protocol_sha256"] or
            config["numba_threads"] not in qualification.get("scope", {}).get("threads", [])):
        raise ValueError("Qualified backend does not cover the selected thread count")
    checked += _verify_map(qualification.get("pinned_sha256"))
    if (root / "failure.json").exists():
        raise ValueError("Coordinator failure record exists")
    return dict(passed=True, verified_hashes=checked, source_paths=36)


def _audit_case(root, job, protocol, state):
    config, limits = protocol["config"], protocol["config"]["limits"]
    directory = _safe(root / "cases", job["key"])
    if (directory / "failure.json").exists():
        raise ValueError("Worker failure record exists")
    result = _read(directory / "result.json")
    if (result.get("complete") is not True or result.get("passed") is not True or
            not result.get("checks") or not all(value is True for value in result["checks"].values())):
        raise ValueError("Worker incomplete or numerical checks failed/missing")
    spec = _read(_safe(root, job["spec"]))
    _check_spec(job, spec, config)
    saved = result.get("saved_sha256", {})
    _verify_map(saved, directory)
    required = {"setup.json", "history.json", "prepared.npz", "initial.npz", "endpoint.npz"}
    if job["phase"] == "baseline":
        required.add("checkpoint_t15.npz")
    if not required.issubset(saved):
        raise ValueError("Missing required checkpoint/artifact hashes")
    samples = result.get("field_samples", {})
    expected_times = sample_times(job, config)
    if set(samples) != {f"{time:.3f}" for time in expected_times}:
        raise ValueError("Saved field schedule does not cover every registered late-window row")
    if not set(samples.values()).issubset(saved):
        raise ValueError("A late-window field lacks a saved artifact hash")
    history = _read(directory / "history.json")
    times = np.asarray([row["time"] for row in history], dtype=float)
    count = round((spec["end"] - spec["start"]) / spec["interval"])
    expected = spec["start"] + np.arange(count + 1) * spec["interval"]
    if times.shape != expected.shape or not np.allclose(times, expected, rtol=0, atol=1e-12):
        raise ValueError("Physical observation clock does not match the complete registered timeline")
    errors = numerical_rows(history, limits, 1 if job["kind"] == "single" else 2)
    if errors:
        raise ValueError("; ".join(errors))
    # Check scaling on all rows, including observations without a field snapshot.
    legacy = _module(HERE.parent / "2026-11-07-contact-calibration/assess.py",
                     "_contact_recovery_previous_float64_audit")
    source_spec = dict(dt=spec["dt"])
    scaling_errors = legacy.interface._physical_rhs_checks(history, 2., source_spec)
    if scaling_errors:
        raise ValueError("; ".join(scaling_errors))
    for row in history:
        for name, wanted in (("adhesion", 4. if job["kind"] == "single" else 32.),
                             ("repulsion", 3.), ("interface_voxels", .0425 / (2 * 1.12 / 160)),
                             ("continuum_sigma", 2 * .0425 * np.sqrt(2) / 6)):
            if not np.isclose(row.get(name, np.nan), wanted, rtol=1e-12, atol=1e-12):
                raise ValueError("Saved observation coefficient/geometry differs: " + name)
    _check_extrema(result, history, limits)
    setup = _read(directory / "setup.json")
    if setup.get("spec") != spec or not setup.get("initial_checks") or not all(setup["initial_checks"].values()):
        raise ValueError("Setup spec/initial checks differ or fail")
    if result.get("endpoint") != history[-1] or result.get("observations") != len(history):
        raise ValueError("Worker endpoint or observation count differs from saved history")
    backend = dict(name="explicit_passive_numba", threads=config["numba_threads"])
    if result.get("backend") != backend or setup.get("backend") != backend:
        raise ValueError("Saved execution backend differs from the registered qualified backend")
    checkpoints = {"prepared.npz": spec["start"], "initial.npz": spec["start"], "endpoint.npz": spec["end"]}
    if job["phase"] == "baseline":
        checkpoints["checkpoint_t15.npz"] = spec["checkpoint_time"]
    checkpoints.update({filename: float(time) for time, filename in samples.items()})
    audited_fields = []
    for filename, time in checkpoints.items():
        sim = state.load_checkpoint(directory / filename)
        metadata = _metadata(directory / filename)
        caller = metadata.get("user_metadata", {})
        if caller.get("job") != job or caller.get("spec") != spec:
            raise ValueError("Saved checkpoint job/spec differs: " + filename)
        if caller.get("backend") != backend:
            raise ValueError("Saved checkpoint backend differs: " + filename)
        if abs(sim.time - time) > 1e-12:
            raise ValueError("Saved checkpoint has the wrong physical clock: " + filename)
        source = getattr(sim, "contact_recovery_source", {})
        if source.get("root") != str(Path(config["source_root"]).resolve()) or source.get("key") != job["source_key"]:
            raise ValueError("Saved checkpoint has the wrong audited source")
        if result.get("source") != source or setup.get("source") != source:
            raise ValueError("Worker/source provenance differs from reconstructed checkpoint")
        row = metadata["observation"]  # load_checkpoint has independently recomputed it exactly.
        if filename != "prepared.npz" and row != _row_at(history, time):
            raise ValueError("Independently reconstructed observation differs from history: " + filename)
        if numerical_rows([row], limits, len(sim.ids)):
            raise ValueError("Independently reconstructed checkpoint failed numerical gates: " + filename)
        audited_fields.append(dict(file=filename, time=time, exact_observation=True))
        del sim
    _verify_translation(directory / "prepared.npz", directory / "initial.npz", job["direction"])
    if job["phase"] == "baseline":
        origin = Path(config["source_root"]) / "cases" / job["source_key"] / "endpoint.npz"
        if not _exact_fields(directory / "prepared.npz", origin):
            raise ValueError("Baseline prepared state differs from its audited source endpoint")
    else:
        parent = _safe(root / "cases", job["parent"])
        original = parent / "checkpoint_t15.npz"
        if not _exact_fields(directory / "prepared.npz", original):
            raise ValueError("Recovery prepared state differs from its matched source checkpoint")
        expected_parent = dict(key=job["parent"], result_sha256=digest(parent / "result.json"), checkpoint_sha256=digest(original))
        if result.get("parent") != expected_parent or setup.get("parent") != expected_parent:
            raise ValueError("Recovery parent provenance differs")
        translation = result.get("translation", {})
        if translation.get("direction") != job["direction"] or translation.get("passed") is not True:
            raise ValueError("Missing passing signed perturbation evidence")
    epochs = [config["end"]]
    if job["phase"] == "baseline":
        epochs.insert(0, config["checkpoint_time"])
    screens = {f"{end:.3f}": stationarity(window_rows(history, end, spec["interval"], limits["late_window"]),
                                          limits, config["recovery_limits"]) for end in epochs}
    record = dict(complete=True, passed=True, worker_passed=True, errors=[], audited_fields=audited_fields,
        observations=len(history), stationarity=screens,
        core_integrity=core_integrity(history, config["recovery_limits"]),
        exact_registered_translation=True,
        injected_energy=float(history[0]["energy"]["total"] -
                              _metadata(directory / "prepared.npz")["observation"]["energy"]["total"]),
        perturbation_interpretation="Externally imposed geometric displacement and its energy change; not a force pulse")
    return record, history, samples, directory


def _energy_comparisons(histories, jobs, config):
    """Negative energies must resolve the observed matched clock discrepancy."""
    groups = {}
    for key in histories:
        job = jobs[key]
        if job["kind"] != "doublet":
            continue
        group = (job["phase"], job["preparation"], job["direction"])
        groups.setdefault(group, {})[job["clock"]] = key
    records = []
    for group, clocks in sorted(groups.items()):
        if set(clocks) != {"coarse", "fine"}:
            continue
        ends = [config["end"]] if group[0] == "recovery" else [config["checkpoint_time"], config["end"]]
        for end in ends:
            series = {}
            for clock, key in clocks.items():
                isolated = f"baseline_single_isolated_g160_{clock}"
                if isolated not in histories:
                    continue
                series[clock] = []
                for pair in window_rows(histories[key], end, config["interval"], config["limits"]["late_window"]):
                    reference = 2 * _row_at(histories[isolated], pair["time"])["energy"]["total"]
                    if reference <= 0:
                        raise ValueError("Positive matched isolated-pair energy required")
                    series[clock].append((pair["energy"]["total"] - reference) / reference)
            if set(series) != {"coarse", "fine"}:
                continue
            error = float(np.max(abs(np.asarray(series["coarse"]) - np.asarray(series["fine"]))))
            maximum = float(max(max(values) for values in series.values()))
            factor = config["recovery_limits"]["energy_resolution_factor"]
            records.append(dict(phase=group[0], preparation=group[1], direction=group[2], end=end,
                members=clocks, excess_over_isolated_pair=series, largest_excess=maximum,
                observed_clock_discrepancy=error, factor=factor,
                resolved_negative=bool(maximum < -factor * error),
                interpretation="Preregistered clock-discrepancy resolution screen, not a confidence interval or rigorous error bound"))
    return records


def review(root):
    """Return numerical acceptance and separate physical outcomes; write nothing."""
    root = Path(root).resolve()
    errors, pending, cases = [], [], {}
    try:
        protocol = _read(root / "protocol.json")
        config, records = protocol["config"], protocol["jobs"]
        if (len(records) != 14 or len({job["key"] for job in records}) != 14 or
                protocol.get("expected_paths") != 14 or
                sum(job["phase"] == "baseline" for job in records) != 6 or
                sum(job["phase"] == "recovery" for job in records) != 8):
            raise ValueError("Exactly six baseline and eight recovery paths are required")
        provenance = _verify_provenance(protocol, root)
    except (OSError, ValueError, KeyError, TypeError) as exc:
        return dict(schema=SCHEMA, complete=False, passed=False, errors=[str(exc)], pending=[], cases={},
                    interpretation="Numerical audit could not validate the registered provenance")
    state = _module(HERE / "state.py", "_contact_recovery_independent_state")
    jobs = {job["key"]: job for job in records}
    histories, samples, directories = {}, {}, {}
    for job in records:
        key = job["key"]
        directory = root / "cases" / key
        if not (directory / "result.json").exists():
            pending.append(key)
            failure = (directory / "failure.json").exists()
            cases[key] = dict(complete=False, passed=False, worker_failure=failure,
                              errors=["Worker failure record exists"] if failure else [])
            if failure:
                errors.append(key + ": worker failed")
            continue
        try:
            record, history, fields, directory = _audit_case(root, job, protocol, state)
            cases[key], histories[key], samples[key], directories[key] = record, history, fields, directory
        except (OSError, ValueError, KeyError, TypeError, IndexError, FloatingPointError) as exc:
            cases[key] = dict(complete=False, passed=False, errors=[str(exc)])
            errors.append(key + ": " + str(exc))
    clock_pairs = []
    groups = {}
    for job in records:
        groups.setdefault((job["phase"], job["kind"], job["preparation"], job["direction"]), {})[job["clock"]] = job["key"]
    for group, clocks in sorted(groups.items()):
        if set(clocks) != {"coarse", "fine"}:
            errors.append("Missing paired clocks: " + str(group))
            continue
        a, b = clocks["coarse"], clocks["fine"]
        if a not in histories or b not in histories:
            continue
        for end in ([config["checkpoint_time"], config["end"]] if group[0] == "baseline" else [config["end"]]):
            filename = "checkpoint_t15.npz" if end == config["checkpoint_time"] else "endpoint.npz"
            comparison = clock_comparison(directories[a] / filename, directories[b] / filename,
                _row_at(histories[a], end), _row_at(histories[b], end), .2, config["limits"])
            clock_pairs.append(dict(group=list(group), members=clocks, time=end, **comparison))
            if not comparison["passed"]:
                errors.append("Physical timestep comparison failed: " + str(group) + " at " + str(end))
    common, recovery, energy, physics_errors = [], [], [], []
    if len(histories) == 14:
        try:
            for clock in config["clocks"]:
                a, b = (f"baseline_doublet_{prep}_g160_{clock}" for prep in ("tangent", "overlap"))
                for end in (config["checkpoint_time"], config["end"]):
                    common.append(dict(clock=clock, **compare_window(a, b, end, histories, jobs, directories, samples, config)))
            for key, job in jobs.items():
                if job["phase"] != "recovery":
                    continue
                parent = job["parent"]
                comparison = compare_window(key, parent, config["end"], histories, jobs, directories, samples, config)
                initial_error = abs(histories[key][0]["nearest_center_distance"][0] - _row_at(histories[parent], config["checkpoint_time"])["nearest_center_distance"][0])
                final_error = abs(histories[key][-1]["nearest_center_distance"][0] - histories[parent][-1]["nearest_center_distance"][0])
                contraction = 1 - final_error / initial_error if initial_error > 0 else None
                contraction_ok = contraction is not None and contraction >= config["recovery_limits"]["separation_contraction"]
                recovery.append(dict(clock=job["clock"], preparation=job["preparation"], direction=job["direction"],
                    initial_separation_error=initial_error, final_separation_error=final_error,
                    separation_error_contraction=contraction, contraction_passed=bool(contraction_ok),
                    window_match=comparison, passed=bool(comparison["passed"] and contraction_ok)))
            energy = _energy_comparisons(histories, jobs, config)
        except (OSError, ValueError, KeyError, TypeError, IndexError) as exc:
            physics_errors.append(str(exc))
    else:
        physics_errors.append("Physical assessment requires all fourteen numerically reconstructed paths")
    source_equilibria = all(cases.get(job["key"], {}).get("stationarity", {}).get("15.000", {}).get("candidate_equilibrium", False)
                            for job in records if job["phase"] == "baseline")
    final_equilibria = all(cases.get(job["key"], {}).get("stationarity", {}).get("21.000", {}).get("candidate_equilibrium", False)
                           for job in records)
    cores = all(cases.get(job["key"], {}).get("core_integrity", {}).get("passed", False) for job in records)
    common_passed = len(common) == 4 and all(item["passed"] for item in common)
    recovered = len(recovery) == 8 and all(item["passed"] for item in recovery)
    categories = {}
    for item in recovery:
        categories.setdefault((item["preparation"], item["direction"]), {})[item["clock"]] = item["passed"]
    categorical = len(categories) == 4 and all(set(values) == {"coarse", "fine"} and len(set(values.values())) == 1 for values in categories.values())
    resolved = len(energy) == 8 and all(item["resolved_negative"] for item in energy)
    complete = not pending and len(cases) == 14 and all(case.get("complete") for case in cases.values())
    passed = bool(complete and not errors and len(clock_pairs) == 10 and all(item["passed"] for item in clock_pairs))
    candidate = bool(passed and not physics_errors and source_equilibria and final_equilibria and cores and
                     common_passed and recovered and categorical and resolved)
    final_common = len([item for item in common if item["end"] == config["end"] and item["passed"]]) == 2
    return dict(schema=SCHEMA, complete=complete, passed=passed, errors=errors, pending=pending,
        cases=cases, clock_pairs=clock_pairs, provenance=provenance,
        expected_paths=14, completed_paths=sum(case.get("complete", False) for case in cases.values()),
        physics=dict(assessed=not physics_errors, errors=physics_errors, common_state_comparisons=common,
            recovery_comparisons=recovery, energy_comparisons=energy,
            source_candidate_equilibria=source_equilibria, final_candidate_equilibria=final_equilibria,
            all_time_high_core_integrity=cores, common_state_passed=common_passed,
            all_perturbations_recovered=recovered, recovery_clock_categories_agree=categorical,
            resolved_negative_excess_energy=resolved, finite_stationary_bound_pair_candidate=candidate,
            late_settling_t21_candidate=bool(passed and final_equilibria and final_common and cores),
            interpretation="Failure means not recovered by t=21, not instability or absence of a bound state. Recovery without a stationary t=15 source is restoration toward a moving finite-time reference. All binding evidence is local and finite-window."),
        new_developmental_histories=0, spatial_convergence_established=False,
        interpretation="Numerical acceptance is separate from physical equilibrium/recovery outcomes. Synthetic passive preparations, paired timesteps, one grid; no independent histories, asymptotic equilibrium or biological calibration claims.")


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", required=True, type=Path)
    print(json.dumps(review(parser.parse_args().root), indent=2, allow_nan=False))
