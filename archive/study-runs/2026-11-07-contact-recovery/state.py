"""Validated endpoint reconstruction for one fixed passive contact experiment.

This is deliberately not a general developmental checkpoint format.  The
original deterministic preparation is rebuilt, and every state component
that remains fixed in this no-division/no-chemistry experiment is checked.
Neither the reference mechanics nor the separately qualified kernel changes.
"""
from dataclasses import asdict
import copy
from functools import lru_cache
import hashlib
import json
import math
import os
from pathlib import Path
import tempfile

import numpy as np

from embryo.contact_calibration_metrics import observe
from embryo.contact_calibration_setup import make_case
from embryo.model import occupancy


SCHEMA = "passive-contact-recovery-checkpoint-v1"
_GRID = 160
_CLOCKS = (.001875, .0009375)
_ARRAYS = ("phi", "phase_carry", "target", "ids", "parents", "activator",
           "inhibitor", "chemical_correction", "fate", "polarity", "due",
           "last_contact", "last_exposure")


def _read(path):
    return json.loads(Path(path).read_text())


def _sha(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def _equal(left, right):
    """JSON structures are equal without treating bool as a numeric value."""
    if isinstance(left, dict) and isinstance(right, dict):
        return left.keys() == right.keys() and all(_equal(left[k], right[k]) for k in left)
    if isinstance(left, list) and isinstance(right, list):
        return len(left) == len(right) and all(_equal(a, b) for a, b in zip(left, right))
    if isinstance(left, bool) or isinstance(right, bool):
        return type(left) is type(right) and left == right
    return left == right


def _validate_spec(spec):
    if not isinstance(spec, dict):
        raise ValueError("A complete passive source specification is required")
    kind = spec.get("kind")
    preparation = spec.get("preparation")
    if kind == "single":
        valid = preparation == "isolated" and spec.get("adhesion") == 4.
    elif kind == "doublet":
        valid = preparation in ("tangent", "overlap") and spec.get("adhesion") == 32.
    else:
        valid = False
    if not valid or spec.get("repulsion") != 3.:
        raise ValueError("Only the registered isolated and A32/r3 doublet sources are allowed")
    if (spec.get("grid") != _GRID or spec.get("extent") != 1.12 or
            spec.get("radius") != .2 or spec.get("dt") not in _CLOCKS):
        raise ValueError("Source grid, extent, radius or physical clock is outside the registered panel")
    for name, value in (("interface_width", .0425), ("surface_tension", 2.),
                        ("mobility", 2.), ("volume_stiffness", 12.)):
        if spec.get(name) != value:
            raise ValueError("Inconsistent passive source coefficient: " + name)


def _clock(sim, time, step_number=None):
    dt = float(sim.physical_dt)
    if (isinstance(time, bool) or not isinstance(time, (int, float)) or
            not np.isfinite(time) or time < 0):
        raise ValueError("Finite nonnegative passive physical time is required")
    step = round(time / dt)
    if (step_number is not None and
            (isinstance(step_number, bool) or not isinstance(step_number, int) or step_number != step)):
        raise ValueError("Checkpoint step number and physical clock differ")
    if not math.isclose(step * dt, time, rel_tol=0., abs_tol=1e-12):
        raise ValueError("Passive time is not a whole physical timestep")
    sim.step_number = step
    sim.time = step * dt
    sim.interface_scaled_time = sim.interface_mobility * sim.config.surface_tension * sim.time


def validate_passive(sim):
    """Reject hidden active state before reconstructing, saving or perturbing."""
    spec = getattr(sim, "contact_recovery_spec", None)
    if spec is None:
        raise ValueError("Validated passive source specification is missing")
    _validate_spec(spec)
    c = sim.config
    n = 1 if spec["kind"] == "single" else 2
    expected = dict(grid=_GRID, extent=1.12, interface_width=.0425,
                    surface_tension=2., volume_stiffness=12., repulsion=3.,
                    adhesion=4. if n == 1 else 32., max_cells=n,
                    feedback=False, signaling=False, differentiation=False,
                    polarity_enabled=False, polarity_tension=0., fate_tension=0.,
                    fate_adhesion=0., signal_partition_noise=0., fate_rate=0.,
                    fate_noise=0., partition_noise=0.)
    if any(getattr(c, name) != value for name, value in expected.items()):
        raise ValueError("Only fixed passive contact material parameters are supported")
    if (sim.physical_dt != spec["dt"] or sim.interface_mobility != 2. or
            c.dt != 2. * sim.physical_dt or sim.dx != 2. * c.extent / c.grid):
        raise ValueError("Passive physical/update clocks or grid spacing are inconsistent")
    if (sim.phi.shape != (n, _GRID, _GRID, _GRID) or sim.phi.dtype != np.float32 or
            sim.phase_carry.shape != sim.phi.shape or sim.phase_carry.dtype != np.float64 or
            not sim.phi.flags.c_contiguous or not sim.phase_carry.flags.c_contiguous or
            np.shares_memory(sim.phi, sim.phase_carry) or
            not np.isfinite(sim.phi).all() or not np.isfinite(sim.phase_carry).all()):
        raise ValueError("Finite separate contiguous float32 phase and float64 carry are required")
    target = np.full(n, 4. * np.pi * spec["radius"] ** 3 / 3.)
    fixed_arrays = dict(target=target, ids=np.arange(n), parents=np.full(n, -1),
        activator=np.ones(n), inhibitor=np.ones(n), chemical_correction=np.zeros((2, n)),
        fate=np.zeros(n), polarity=np.zeros((n, 3)), due=np.full(n, np.inf),
        last_contact=np.zeros((n, n)), last_exposure=np.ones(n))
    if any(not np.array_equal(getattr(sim, name), value) for name, value in fixed_arrays.items()):
        raise ValueError("A fixed passive cell attribute differs from its source preparation")
    lineage = [dict(id=i, parent=-1, birth=0., division=None) for i in range(n)]
    if (sim.next_id != n or sim.initial_volume != float(target.sum()) or
            sim.divisions or sim.event_audits or sim.graph_events or
            sim.lineage != lineage or sim.attribute_mode != "no_feedback" or
            sim.dilution_amount_error != 0. or sim.volume_projection_max != 0. or
            sim.clipped_fraction != 0.):
        raise ValueError("Events, projection, clipping or other active developmental state are unsupported")
    for stream, seed in zip((sim.rng, sim.fate_rng, sim.signal_rng),
                           np.random.SeedSequence(c.seed).spawn(3)):
        if stream.bit_generator.state != np.random.default_rng(seed).bit_generator.state:
            raise ValueError("Passive reconstruction cannot restore a consumed random stream")
    step = round(sim.time / sim.physical_dt)
    if (sim.step_number != step or not math.isclose(sim.time, step * sim.physical_dt, rel_tol=0., abs_tol=1e-12) or
            sim.interface_scaled_time != 2. * c.surface_tension * sim.time):
        raise ValueError("Passive state clock is inconsistent")
    return True


def _source_records(root, key):
    root = Path(root).resolve()
    protocol_path, review_path = root / "protocol.json", root / "review-execution.json"
    protocol, review = _read(protocol_path), _read(review_path)
    if review.get("complete") is not True or review.get("passed") is not True:
        raise ValueError("The source study has no passing complete independent audit")
    selected = [job for job in protocol.get("jobs", []) if job.get("key") == key]
    if len(selected) != 1:
        raise ValueError("Source key is not a unique registered calibration path")
    job = selected[0]
    case = root / "cases" / key
    if case.parent != root / "cases":
        raise ValueError("Unsafe source case key")
    for name, digest in protocol.get("pinned_sha256", {}).items():
        if _sha(name) != digest:
            raise ValueError("An original calibration input changed: " + name)
    spec_path = root / job["spec"]
    spec = _read(spec_path)
    _validate_spec(spec)
    if spec.get("end") != 3.:
        raise ValueError("A registered t=3 source endpoint is required")
    result = _read(case / "result.json")
    audited = review.get("cases", {}).get(key, {})
    if (result.get("complete") is not True or result.get("passed") is not True or
            audited.get("complete") is not True or audited.get("worker_passed") is not True or
            audited.get("passed") is not True):
        raise ValueError("Source path is incomplete or has not passed the independent audit")
    artifacts = result.get("saved_sha256", {})
    if set(artifacts) != {"setup.json", "history.json", "initial.npz", "endpoint.npz"}:
        raise ValueError("Source path has incomplete artifact hashes")
    for name, digest in artifacts.items():
        if _sha(case / name) != digest:
            raise ValueError("Saved source artifact changed: " + name)
    source = dict(root=str(root), key=key, protocol_sha256=_sha(protocol_path),
                  review_sha256=_sha(review_path), spec_sha256=_sha(spec_path),
                  result_sha256=_sha(case / "result.json"), saved_sha256=artifacts)
    return case, spec, source


def _load_arrays(path):
    with np.load(path, allow_pickle=False) as payload:
        metadata = json.loads(str(payload["metadata"]))
        arrays = {name: payload[name].copy() for name in payload.files if name != "metadata"}
    return arrays, metadata


@lru_cache(maxsize=4)
def _template(spec_json, config_json):
    """Privately retained constructor output; callers receive only deep copies."""
    spec, config = json.loads(spec_json), json.loads(config_json)
    sim = make_case(spec)
    if not _equal(asdict(sim.config), config):
        raise ValueError("Saved configuration differs from the deterministic passive source")
    return sim


def _restore(spec, config, arrays, metadata, trusted_setup):
    _validate_spec(spec)
    if (not _equal(config, trusted_setup.get("mechanical_config")) or
            not _equal(metadata.get("setup"), trusted_setup)):
        raise ValueError("Saved configuration or setup differs from the hash-verified source")
    # The exact original factory is used on the first restore of each key.
    # Deep copies keep phases, coordinates, RNGs and all nested metadata local
    # to one reconstructed state. Cache size is bounded even for malformed input.
    sim = copy.deepcopy(_template(json.dumps(spec, sort_keys=True, allow_nan=False),
                                 json.dumps(config, sort_keys=True, allow_nan=False)))
    for name in ("phi", "phase_carry", "target"):
        if name not in arrays:
            raise ValueError("Checkpoint is missing " + name)
        setattr(sim, name, arrays[name])
    for name in _ARRAYS[3:]:
        if name in arrays:
            setattr(sim, name, arrays[name])
    sim.contact_recovery_spec = spec
    if metadata.get("physical_dt") != sim.physical_dt or metadata.get("mobility") != sim.interface_mobility:
        raise ValueError("Saved passive physical clock differs from its source")
    _clock(sim, metadata.get("time"), metadata.get("step_number"))
    if "interface_scaled_time" in metadata and metadata["interface_scaled_time"] != sim.interface_scaled_time:
        raise ValueError("Saved scaled physical clock is inconsistent")
    validate_passive(sim)
    return sim


def load_source(root, key):
    """Reconstruct one audited t=3 passive endpoint and remeasure it exactly."""
    case, spec, source = _source_records(root, key)
    arrays, metadata = _load_arrays(case / "endpoint.npz")
    if set(arrays) != {"phi", "phase_carry", "target"} or not _equal(metadata.get("spec"), spec):
        raise ValueError("Source endpoint does not contain its exact registered specification")
    if metadata.get("time") != spec["end"]:
        raise ValueError("Source endpoint is not at the registered physical time")
    trusted_setup = _read(case / "setup.json")["setup"]
    sim = _restore(spec, metadata.get("config"), arrays, metadata, trusted_setup)
    if not _equal(metadata.get("setup"), sim.compaction_setup):
        raise ValueError("Source setup differs from the deterministic preparation")
    history = _read(case / "history.json")
    if not history or not _equal(observe(sim), history[-1]):
        raise ValueError("Reconstructed endpoint observation differs from the saved source")
    sim.contact_recovery_source = source
    sim.contact_recovery_metadata = {}
    return sim


def save_checkpoint(path, sim, metadata):
    """Atomically create a complete restricted passive checkpoint; never replace."""
    validate_passive(sim)
    if not isinstance(metadata, dict):
        raise ValueError("Checkpoint caller metadata must be a dictionary")
    source = getattr(sim, "contact_recovery_source", None)
    if not isinstance(source, dict):
        raise ValueError("Validated source provenance is required")
    snapshot = dict(schema=SCHEMA, interpretation="Restricted fixed-passive-state reconstruction; not a developmental checkpoint",
        source_spec=sim.contact_recovery_spec, config=asdict(sim.config), setup=sim.compaction_setup,
        time=float(sim.time), step_number=int(sim.step_number), physical_dt=float(sim.physical_dt),
        mobility=float(sim.interface_mobility), interface_scaled_time=float(sim.interface_scaled_time),
        source=source, user_metadata=metadata,
        fixed_state=dict(next_id=int(sim.next_id), initial_volume=float(sim.initial_volume),
            lineage=sim.lineage, divisions=sim.divisions, event_audits=sim.event_audits,
            graph_events=sim.graph_events, attribute_mode=sim.attribute_mode,
            dilution_amount_error=float(sim.dilution_amount_error),
            volume_projection_max=float(sim.volume_projection_max), clipped_fraction=float(sim.clipped_fraction),
            random_streams=[stream.bit_generator.state for stream in (sim.rng, sim.fate_rng, sim.signal_rng)]),
        observation=observe(sim))
    encoded = json.dumps(snapshot, allow_nan=False)
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = None
    try:
        with tempfile.NamedTemporaryFile(mode="wb", dir=path.parent, prefix="." + path.name + ".", suffix=".tmp", delete=False) as stream:
            temporary = Path(stream.name)
            np.savez_compressed(stream, metadata=np.array(encoded),
                                **{name: getattr(sim, name) for name in _ARRAYS})
            stream.flush()
            os.fsync(stream.fileno())
        os.link(temporary, path)  # Atomic publication, raising if destination exists.
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)
    return path


def load_checkpoint(path):
    """Restore only this complete fixed-passive format and check its source."""
    arrays, metadata = _load_arrays(path)
    if metadata.get("schema") != SCHEMA or set(arrays) != set(_ARRAYS):
        raise ValueError("A complete restricted passive recovery checkpoint is required")
    source = metadata.get("source", {})
    case, spec, current_source = _source_records(source.get("root", ""), source.get("key"))
    if not _equal(source, current_source) or not _equal(spec, metadata.get("source_spec")):
        raise ValueError("Checkpoint source provenance changed")
    trusted_setup = _read(case / "setup.json")["setup"]
    sim = _restore(spec, metadata.get("config"), arrays, metadata, trusted_setup)
    if not _equal(metadata.get("setup"), sim.compaction_setup):
        raise ValueError("Checkpoint setup differs from its source preparation")
    actual = dict(next_id=int(sim.next_id), initial_volume=float(sim.initial_volume),
        lineage=sim.lineage, divisions=sim.divisions, event_audits=sim.event_audits,
        graph_events=sim.graph_events, attribute_mode=sim.attribute_mode,
        dilution_amount_error=float(sim.dilution_amount_error), volume_projection_max=float(sim.volume_projection_max),
        clipped_fraction=float(sim.clipped_fraction),
        random_streams=[stream.bit_generator.state for stream in (sim.rng, sim.fate_rng, sim.signal_rng)])
    if not _equal(metadata.get("fixed_state"), actual):
        raise ValueError("Checkpoint fixed passive state or random streams changed")
    if not _equal(metadata.get("observation"), observe(sim)):
        raise ValueError("Checkpoint observation does not match its saved arrays")
    sim.contact_recovery_source = source
    sim.contact_recovery_metadata = metadata.get("user_metadata", {})
    return sim


def _geometry(phi, carry, sim):
    effective = phi.astype(np.float64) + carry
    if not np.isfinite(effective).all() or np.any(effective < 0.) or np.any(effective > 1.):
        raise ValueError("Finite bounded effective phase required for a rigid translation")
    h = occupancy(effective)
    volume = h.sum(axis=(1, 2, 3)) * sim.dx ** 3
    center = np.einsum("nijk,dijk->nd", h, sim.xyz) * sim.dx ** 3 / volume[:, None]
    union = h.sum(axis=0)
    boundary = max(float(np.take(union, edge, axis=axis).max())
                   for axis in range(3) for edge in (0, -1))
    return h, volume, center, boundary


def translate_pair(sim, direction):
    """Opposing exact one-voxel x shifts, retaining both phase representations.

    Direction -1 compresses, +1 separates and 0 copies the state exactly.  The
    finite perturbation is defined by the grid spacing, not rounded from a
    requested continuous displacement.  Outside-domain tails are zero-filled;
    all gates are checked before either input array is replaced.
    """
    validate_passive(sim)
    if (isinstance(direction, (bool, np.bool_)) or not isinstance(direction, (int, np.integer)) or
            direction not in (-1, 0, 1)):
        raise ValueError("Translation direction must be the integer -1, 0 or +1")
    if len(sim.phi) != 2:
        raise ValueError("An opposing translation requires a doublet")
    h, volume, center, before_boundary = _geometry(sim.phi, sim.phase_carry, sim)
    shifted_phi, shifted_carry = np.zeros_like(sim.phi), np.zeros_like(sim.phase_carry)
    shifts = (-int(direction), int(direction))
    lost = np.zeros(2)
    for cell, shift in enumerate(shifts):
        if shift == 0:
            shifted_phi[cell] = sim.phi[cell]
            shifted_carry[cell] = sim.phase_carry[cell]
        else:
            destination = slice(1, None) if shift > 0 else slice(None, -1)
            source = slice(None, -1) if shift > 0 else slice(1, None)
            shifted_phi[cell, destination] = sim.phi[cell, source]
            shifted_carry[cell, destination] = sim.phase_carry[cell, source]
            lost[cell] = h[cell, -1 if shift > 0 else 0].sum() * sim.dx ** 3
    _, after_volume, after_center, boundary = _geometry(shifted_phi, shifted_carry, sim)
    expected = center.copy()
    expected[:, 0] += np.asarray(shifts) * sim.dx
    radius = .2
    volume_error = abs(after_volume / volume - 1.)
    centroid_error = np.linalg.norm(after_center - expected, axis=1)
    lost_relative = lost / volume
    if (np.max(lost_relative) > 1e-10 or np.max(volume_error) > 1e-10 or
            max(before_boundary, boundary) >= 1e-8 or np.max(centroid_error / radius) > 1e-8):
        raise FloatingPointError("Rigid perturbation failed volume, discarded-tail, boundary or centroid gates")
    before_distance = float(np.linalg.norm(center[1] - center[0]))
    after_distance = float(np.linalg.norm(after_center[1] - after_center[0]))
    record = dict(direction=int(direction), method="opposing integer-voxel x translations; zero-filled boundaries; no interpolation or requantization",
        dx=float(sim.dx), total_delta=float(direction * 2 * sim.dx), voxel_shifts=list(shifts),
        physical_cell_shifts=(np.asarray(shifts) * sim.dx).tolist(), radius=radius,
        relative_separation_perturbation=float(direction * 2 * sim.dx / radius),
        volumes_before=volume.tolist(), volumes_after=after_volume.tolist(),
        occupancy_volume_relative_errors=volume_error.tolist(), lost_tail_volumes=lost.tolist(),
        lost_tail_relative_volumes=lost_relative.tolist(), centers_before=center.tolist(),
        expected_centers_after=expected.tolist(), centers_after=after_center.tolist(),
        centroid_absolute_errors=centroid_error.tolist(), centroid_errors_over_radius=(centroid_error / radius).tolist(),
        separation_before=before_distance, separation_after=after_distance,
        actual_separation_delta=after_distance-before_distance,
        boundary_before=before_boundary, boundary_after=boundary,
        time=float(sim.time), step_number=int(sim.step_number),
        limits=dict(lost_tail_relative=1e-10, volume_relative=1e-10,
                    boundary=1e-8, centroid_over_radius=1e-8), passed=True)
    sim.phi, sim.phase_carry = shifted_phi, shifted_carry
    return record
