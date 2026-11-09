"""Bounded CPU audit of explicitly supplied curved interface patches.

This runner never reconstructs material topology from diffuse fields.  The
candidate receives two oriented meshes and a supplied relationship assertion;
only the evaluator receives the generating surface and independent area truth.
The meshes are open interface patches, not closed-cell mechanics states.
"""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime, timezone
import hashlib
import json
import math
from pathlib import Path
import sys
import time

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.linalg import expm
from scipy.integrate import solve_ivp
from scipy.special import expit


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))


def utcnow():
    return datetime.now(timezone.utc).isoformat()


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def array_sha256(value):
    array = np.ascontiguousarray(value)
    return hashlib.sha256(array.tobytes()).hexdigest()


def write_json(path, value):
    path = Path(path)
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + "\n")
    temporary.replace(path)


def fixture_specs(config):
    """Canonical ordering; geometry labels remain on the evaluator side."""
    specs = []
    for si in range(len(config["surfaces"])):
        for li in range(len(config["levels"])):
            for pi in range(len(config["poses"])):
                for gap in config["gap_ratios"]:
                    specs.append(dict(case_id=f"core-{len(specs):04d}", kind="core",
                                      surface_index=si, level_index=li, pose_index=pi,
                                      gap_ratio=float(gap)))
    for si in range(len(config["surfaces"])):
        for pi in range(len(config["poses"])):
            specs.append(dict(case_id=f"unknown-{si:02d}-{pi:02d}", kind="unknown",
                              surface_index=si, level_index=config["unknown_level_index"],
                              pose_index=pi, gap_ratio=0.0))
    return specs


def _surface_values(surface, x, y):
    kind = surface["kind"]
    if kind == "flat":
        return np.zeros_like(x)
    if kind in ("sphere", "spherical_cap"):
        radius = float(surface["sphere_radius"])
        r2 = x*x + y*y
        return r2 / (radius + np.sqrt(radius*radius - r2))
    if kind in ("saddle", "annulus", "annular_saddle"):
        return float(surface["k"]) * x * y
    if kind in ("ellipse", "elliptic_paraboloid"):
        return float(surface.get("k", 2.0)) * (x*x + 2.0*y*y)
    raise ValueError(f"Unknown surface kind: {kind}")


def _rotation(pose):
    angle = float(pose["angle"])
    if angle == 0:
        return np.eye(3)
    axis = np.asarray(pose["axis"], dtype=float)
    axis /= np.linalg.norm(axis)
    x, y, z = axis
    cross = np.array([[0., -z, y], [z, 0., -x], [-y, x, 0.]])
    return np.eye(3) + math.sin(angle)*cross + (1-math.cos(angle))*(cross @ cross)


def _patch_mesh(surface, level):
    """Polar triangulation with one center, or an annular inner boundary."""
    nr, nt = int(level["radial"]), int(level["angular"])
    if nr < 1 or nt < 3:
        raise ValueError("At least one radial interval and three angular sectors required")
    a, b = float(surface["a"]), float(surface.get("b", surface["a"]))
    inner = float(surface.get("inner_radius", 0.0)) / a
    theta = np.arange(nt) * (2*math.pi/nt)
    has_center = inner == 0
    radii = np.linspace(inner, 1.0, nr+1)[1:] if has_center else np.linspace(inner, 1.0, nr+1)
    uv = np.concatenate([np.column_stack([r*np.cos(theta), r*np.sin(theta)]) for r in radii])
    if has_center:
        uv = np.vstack([np.zeros((1, 2)), uv])
    x, y = a*uv[:, 0], b*uv[:, 1]
    vertices = np.column_stack([x, y, _surface_values(surface, x, y)])
    triangles = []
    offset = int(has_center)
    if has_center:
        triangles.extend((0, 1+j, 1+(j+1) % nt) for j in range(nt))
    for ring in range(len(radii)-1):
        inner_start, outer_start = offset+ring*nt, offset+(ring+1)*nt
        for j in range(nt):
            nxt = (j+1) % nt
            triangles.extend([(inner_start+j, outer_start+j, outer_start+nxt),
                              (inner_start+j, outer_start+nxt, inner_start+nxt)])
    return vertices, np.asarray(triangles, dtype=np.int64)


def build_geometry(spec, config):
    """Truth-blind candidate payload: meshes, owner IDs, and topology tokens."""
    surface = config["surfaces"][spec["surface_index"]]
    level = config["levels"][spec["level_index"]]
    pose = config["poses"][spec["pose_index"]]
    base, faces = _patch_mesh(surface, level)
    gap = float(spec["gap_ratio"]) * float(config["epsilon"])
    rotation, shift = _rotation(pose), np.asarray(pose["shift"], dtype=float)
    a, b = base.copy(), base.copy()
    a[:, 2] -= gap/2
    b[:, 2] += gap/2
    a, b = a @ rotation.T + shift, b @ rotation.T + shift
    relation = "unknown" if spec["kind"] == "unknown" else "shared" if gap == 0 else "medium_layer"
    record = dict(relationship=relation, owners=[7, 11],
                  side_a=dict(vertices=a, triangles=faces),
                  side_b=dict(vertices=b, triangles=faces[:, [0, 2, 1]]))
    if relation == "shared":
        record["shared_interface_id"] = "registered-interface-001"
    elif relation == "medium_layer":
        record["medium_region_id"] = "registered-medium-001"
    return record


def _resolved_measurement(measurement):
    status, area = measurement.get("status"), measurement.get("area")
    finite = isinstance(area, (int, float)) and not isinstance(area, bool) and math.isfinite(area)
    return bool(finite and measurement.get("conductance_over_P") == area and
                ((status == "CONTACT" and area > 0) or (status == "GAP" and area == 0)))


def reference_area(surface, order=256):
    """Independent tensor Gauss quadrature of the analytic area integrand."""
    nodes, weights = leggauss(int(order))
    a, b = float(surface["a"]), float(surface.get("b", surface["a"]))
    inner = float(surface.get("inner_radius", 0.0)) / a
    rho = inner + (nodes+1)*(1-inner)/2
    wr = weights*(1-inner)/2
    theta, wt = (nodes+1)*math.pi, weights*math.pi
    x = a*rho[:, None]*np.cos(theta)[None, :]
    y = b*rho[:, None]*np.sin(theta)[None, :]
    kind = surface["kind"]
    if kind == "flat":
        squared_gradient = np.zeros_like(x)
    elif kind in ("sphere", "spherical_cap"):
        squared_gradient = (x*x+y*y)/(float(surface["sphere_radius"])**2-x*x-y*y)
    elif kind in ("saddle", "annulus", "annular_saddle"):
        squared_gradient = float(surface["k"])**2*(x*x+y*y)
    elif kind in ("ellipse", "elliptic_paraboloid"):
        k = float(surface.get("k", 2.0))
        squared_gradient = 4*k*k*x*x + 16*k*k*y*y
    else:
        raise ValueError(f"Unknown surface kind: {kind}")
    integrand = np.sqrt(1+squared_gradient) * (a*b*rho[:, None])
    return float(np.sum(integrand*wr[:, None]*wt[None, :]))


def analytic_area(surface):
    """Closed-form references where available; ellipse uses independent quadrature."""
    a = float(surface["a"])
    kind = surface["kind"]
    if kind == "flat":
        return math.pi*a*a
    if kind in ("sphere", "spherical_cap"):
        radius = float(surface["sphere_radius"])
        return 2*math.pi*radius*a*a/(radius+math.sqrt(radius*radius-a*a))
    if kind in ("saddle", "annulus", "annular_saddle"):
        k = float(surface["k"])
        inner = float(surface.get("inner_radius", 0.0))
        if k == 0:
            return math.pi*(a*a-inner*inner)
        def primitive(radius):
            return math.expm1(1.5*math.log1p(k*k*radius*radius))
        return 2*math.pi*(primitive(a)-primitive(inner))/(3*k*k)
    if kind in ("ellipse", "elliptic_paraboloid"):
        return None
    raise ValueError(f"Unknown surface kind: {kind}")


def transport_audit(measurement, true_contact_area):
    """Scalar contrast solution versus a separately formed matrix exponential."""
    from embryo.contact_geometry import direct_conductance
    volumes = np.array([0.02, 0.05])
    initial = np.array([1.0, 0.2])
    g = float(direct_conductance(measurement, 1.0))
    clock = math.log(2)/(float(true_contact_area)*np.sum(1/volumes))
    times = np.array([0.0, clock, 2*clock])
    generator = np.array([[-g/volumes[0], g/volumes[0]],
                          [g/volumes[1], -g/volumes[1]]])
    matrix = np.array([expm(generator*t) @ initial for t in times])
    mean = float(volumes @ initial / volumes.sum())
    contrast = (initial[0]-initial[1])*np.exp(-g*np.sum(1/volumes)*times)
    scalar = np.column_stack([mean+volumes[1]/volumes.sum()*contrast,
                              mean-volumes[0]/volumes.sum()*contrast])
    return dict(volumes=volumes.tolist(), initial=initial.tolist(), times=times.tolist(),
                conductance=g, matrix_concentrations=matrix.tolist(),
                scalar_concentrations=scalar.tolist(),
                maximum_discrepancy=float(np.max(np.abs(matrix-scalar))),
                maximum_mass_error=float(np.max(np.abs(matrix @ volumes-initial @ volumes))),
                maximum_relative_mass_error=float(np.max(np.abs(matrix @ volumes-initial @ volumes))/abs(initial @ volumes)),
                minimum_concentration=float(matrix.min()),
                reference_clock="true touching-interface contrast half-time; model units")


def ambiguity_demo(epsilon=0.0425, dx=0.0105):
    """Exactly equal nodal data, different unsampled continuous simplex fields.

    The compact bump deliberately has no physical regularity/energy guarantee.
    This demonstrates a missing assumption, not a biological thin-film claim.
    """
    nodes = dx*np.array([-1.5, -0.5, 0.5, 1.5])
    dense = np.linspace(-dx, dx, 1001)
    def fields(z):
        a, b = expit(np.sqrt(2)*z/epsilon), expit(-np.sqrt(2)*z/epsilon)
        return np.column_stack([a, b, np.zeros_like(z)])
    def bump(z):
        t = 2*z/dx
        psi = np.zeros_like(t)
        inside = np.abs(t) < 1
        psi[inside] = np.exp(1-1/(1-t[inside]**2))
        return psi
    def modify(z):
        original, psi = fields(z), bump(z)
        changed = original.copy()
        changed[:, :2] *= (1-psi[:, None])
        changed[:, 2] += psi*original[:, :2].sum(axis=1)
        return changed
    original_nodes, changed_nodes = fields(nodes), modify(nodes)
    changed_dense = modify(dense)
    original_mid, changed_mid = fields(np.array([0.])), modify(np.array([0.]))
    same = bool(np.array_equal(original_nodes, changed_nodes))
    simplex = float(np.max(np.abs(changed_dense.sum(axis=1)-1)))
    return dict(epsilon=epsilon, dx=dx, nodal_positions=nodes.tolist(),
                original_nodes=original_nodes.tolist(), modified_nodes=changed_nodes.tolist(),
                original_sha256=array_sha256(original_nodes), modified_sha256=array_sha256(changed_nodes),
                nodal_arrays_exactly_equal=same, maximum_simplex_error=simplex,
                dense_minimum=float(changed_dense.min()), dense_maximum=float(changed_dense.max()),
                original_midplane=original_mid[0].tolist(), modified_midplane=changed_mid[0].tolist(),
                passed=bool(same and simplex <= 1e-15 and changed_dense.min() >= 0 and changed_dense.max() <= 1),
                candidate_called=False, claim="Finite samples plus simplex constraints do not determine unrestricted subgrid topology.",
                caveat="Two unrestricted continuous interpolants, not two states under one fixed discrete interpolant. No imposed gradient, energy, minimum-feature-size or profile bound; not evidence of physical films.")


def evaluate_fixture(spec, config):
    started = time.monotonic()
    record = dict(spec=spec, measurement=None, truth=None, transport=None,
                  mesh_hashes=None, operational_error=None)
    try:
        from embryo.contact_geometry import measure_interface, direct_conductance
        geometry = build_geometry(spec, config)
        record["mesh_hashes"] = {side: {key: array_sha256(value) for key, value in geometry[side].items()}
                                 for side in ("side_a", "side_b")}
        # The candidate receives no fixture, surface, curvature, gap or area truth.
        record["measurement"] = measure_interface(geometry)
        surface = config["surfaces"][spec["surface_index"]]
        q128, q256 = reference_area(surface, 128), reference_area(surface, 256)
        analytic = analytic_area(surface)
        reference = analytic if analytic is not None else q256
        a, b = float(surface["a"]), float(surface.get("b", surface["a"]))
        inner = float(surface.get("inner_radius", 0.0))/a
        projected = math.pi*a*b*(1-inner*inner)
        record["truth"] = dict(touching_area=reference,
                               direct_contact_area=reference if spec["gap_ratio"] == 0 else 0.0,
                               quadrature_128=q128, quadrature_256=q256, analytic=analytic,
                               projected_support_area=projected,
                               area_reference_over_projected_support=reference/projected,
                               projected_area_exchange_half_time_relative_bias=reference/projected-1,
                               quadrature_relative_difference=abs(q128/q256-1),
                               analytic_quadrature_relative_difference=abs(q256/analytic-1) if analytic is not None else None,
                               status="UNRESOLVED" if spec["kind"] == "unknown" else "CONTACT" if spec["gap_ratio"] == 0 else "GAP")
        if record["measurement"]["status"] in ("CONTACT", "GAP"):
            record["transport"] = transport_audit(record["measurement"], reference)
        else:
            try:
                direct_conductance(record["measurement"], 1.0)
            except (ValueError, TypeError):
                record["unresolved_exchange_rejected"] = True
            else:
                record["unresolved_exchange_rejected"] = False
    except Exception as exc:
        record["operational_error"] = f"{type(exc).__name__}: {exc}"
    record["wall_seconds"] = time.monotonic()-started
    return record


def summarize(records, config):
    """Apply fixed coverage, geometric, ambiguity and conservative-transport gates."""
    expected = fixture_specs(config)
    expected_ids = {s["case_id"] for s in expected}
    expected_by_id = {s["case_id"]: s for s in expected}
    complete = (len(records) == len(expected) and {r["spec"]["case_id"] for r in records} == expected_ids
                and all(r["spec"] == expected_by_id.get(r["spec"]["case_id"]) for r in records))
    gates = config["gates"]
    rows, touching = [], {}
    for record in records:
        spec, measured = record["spec"], record.get("measurement") or {}
        if spec["kind"] == "core" and spec["gap_ratio"] == 0 and _resolved_measurement(measured):
            touching[(spec["surface_index"], spec["level_index"], spec["pose_index"])] = measured.get("area")
    for record in records:
        spec, measured, truth = record["spec"], record.get("measurement") or {}, record.get("truth") or {}
        row = dict(case_id=spec["case_id"], kind=spec["kind"], passed=False)
        if record.get("operational_error") or not truth:
            row["operational_error"] = record.get("operational_error") or "Missing truth"
            rows.append(row)
            continue
        area = measured.get("area")
        resolved = _resolved_measurement(measured)
        quadrature_ok = truth["quadrature_relative_difference"] <= gates["quadrature_relative"] and (
            truth["analytic_quadrature_relative_difference"] is None or truth["analytic_quadrature_relative_difference"] <= gates["quadrature_relative"])
        if spec["kind"] == "unknown":
            row.update(passed=bool(measured.get("status") == "UNRESOLVED" and area is None and
                                   measured.get("conductance_over_P") is None and record.get("unresolved_exchange_rejected") and quadrature_ok),
                       resolved=resolved, quadrature_passed=quadrature_ok)
        else:
            zero = touching.get((spec["surface_index"], spec["level_index"], spec["pose_index"]))
            metric = abs(area/truth["touching_area"]-1) if resolved and spec["gap_ratio"] == 0 else area/zero if resolved and zero and zero > 0 else None
            bound = gates["area_relative"] if spec["gap_ratio"] == 0 else gates["gap_retention"]
            t = record.get("transport") or {}
            transport_ok = bool(t and t["maximum_discrepancy"] <= gates["transport_absolute"] and
                                t.get("maximum_relative_mass_error", math.inf) <= gates["transport_absolute"] and t["minimum_concentration"] >= -gates["transport_absolute"])
            row.update(resolved=resolved, metric=metric, bound=bound, quadrature_passed=quadrature_ok,
                       transport_passed=transport_ok,
                       passed=bool(resolved and measured.get("status") == truth["status"] and metric is not None and metric <= bound and quadrature_ok and transport_ok))
        rows.append(row)
    core = [r for r in rows if r["kind"] == "core"]
    unknown = [r for r in rows if r["kind"] == "unknown"]
    poses, refinement = [], []
    for si in range(len(config["surfaces"])):
        for li in range(len(config["levels"])):
            values = [touching.get((si, li, pi)) for pi in range(len(config["poses"]))]
            valid = all(isinstance(v, (int, float)) and math.isfinite(v) and v > 0 for v in values)
            spread = (max(values)-min(values))/values[0] if valid else None
            poses.append(dict(surface_index=si, level_index=li, relative_spread=spread,
                              passed=bool(valid and spread <= gates["pose_relative"])))
        for pi in range(len(config["poses"])):
            errors = []
            for li in range(len(config["levels"])):
                row = next((r for r in records if r["spec"]["kind"] == "core" and r["spec"]["surface_index"] == si and r["spec"]["level_index"] == li and r["spec"]["pose_index"] == pi and r["spec"]["gap_ratio"] == 0), None)
                if row and row.get("truth") and (row.get("measurement") or {}).get("status") == "CONTACT":
                    errors.append(abs(row["measurement"]["area"]/row["truth"]["touching_area"]-1))
            passed = len(errors) == len(config["levels"]) and all(b <= a+gates["monotonic_slack"] for a, b in zip(errors, errors[1:]))
            refinement.append(dict(surface_index=si, pose_index=pi, relative_errors=errors, passed=bool(passed)))
    ambiguity = ambiguity_demo(config["epsilon"], config.get("ambiguity_dx", 0.0105))
    success = complete and all(r["passed"] for r in rows+poses+refinement) and ambiguity["passed"]
    return dict(complete=complete, total=len(records), expected_total=len(expected),
                core_total=len(core), core_resolved=sum(bool(r.get("resolved")) for r in core),
                core_passed=sum(r["passed"] for r in core), unknown_total=len(unknown),
                unknown_rejected=sum(r["passed"] for r in unknown),
                operational_errors=sum(bool(r.get("operational_error")) for r in records),
                case_checks=rows, pose_checks=poses, refinement_checks=refinement,
                ambiguity_demonstration=ambiguity, supplied_curved_geometry_passed=bool(success),
                diffuse_field_reconstruction_qualified=False, closed_cell_mechanics_qualified=False,
                developmental_promotion_allowed=False)


def _tracking_config(config):
    """Reject accidental expansion of this registered, bounded tracking audit."""
    expected_cases = [("contact_cycle", 0., .2), ("medium_layer", .1, .2),
                      ("zero_permeability", 0., 0.)]
    expected_budget = dict(paths=9, reference_paths=6, reference_solver_segments=24,
                           audit_reference_paths=3, audit_reference_solver_segments=12,
                           developmental_histories=0, experimental_datasets=0, parameter_fits=0)
    cases = [(c["name"], c["gap"], c["permeability"]) for c in config["cases"]]
    if (config.get("kind") != "closed_partition_tracking" or cases != expected_cases
            or config["domain"] != dict(lower=[-1, -1, 0], upper=[1, 1, 1])
            or config.get("height", 1) != 1 or config["amplitude"] != .3
            or config["reversal_time"] != 1 or config["duration"] != 2
            or config["timesteps"] != [1/32, 1/64, 1/128]
            or config["initial_concentrations"] != [1, .2, .8, .1]
            or config["budget"] != expected_budget):
        raise ValueError("Tracking audit differs from the fixed registered nine-path design")
    return config


def tracking_fixture_specs(config):
    _tracking_config(config)
    return [dict(case_id=f"tracking-{ci}-{di}", case_index=ci, dt=dt)
            for ci in range(len(config["cases"])) for di, dt in enumerate(config["timesteps"])]


def tracking_geometry(t, gap, config):
    """Only material boxes and persistent cell owners reach the tracker."""
    amplitude, reversal = float(config["amplitude"]), float(config["reversal_time"])
    # Factored trajectory gives exact zero at both dyadic contact exchanges;
    # this is not a proximity tolerance or a contact-area cutoff.
    a = 2*amplitude*(.5-abs(t/reversal-1))
    b, halfgap = -a, gap/2
    cells = [dict(owner=1, lower=[-1., -1., 0.], upper=[b, -halfgap, 1.]),
             dict(owner=2, lower=[b, -1., 0.], upper=[1., -halfgap, 1.]),
             dict(owner=3, lower=[-1., halfgap, 0.], upper=[a, 1., 1.]),
             dict(owner=4, lower=[a, halfgap, 0.], upper=[1., 1., 1.])]
    medium = [dict(lower=[-1., -halfgap, 0.], upper=[1., halfgap, 1.])] if gap > 0 else []
    return dict(domain=config["domain"], cells=cells, medium=medium)


def tracking_truth(t, gap, config):
    """Evaluator-only analytic rectangle measures, independent of candidate cuts."""
    amplitude, reversal = float(config["amplitude"]), float(config["reversal_time"])
    a = (-amplitude+2*amplitude*t/reversal if t <= reversal
         else -amplitude+2*amplitude*(2-t/reversal))
    b, height = -a, 1-gap/2
    volumes = height*np.array([1+b, 1-b, 1+a, 1-a])
    areas = np.zeros((4, 4))
    areas[0, 1] = areas[2, 3] = height
    if gap == 0:
        areas[0, 2], areas[1, 3] = 1+min(a, b), 1-max(a, b)
        areas[0, 3], areas[1, 2] = max(b-a, 0), max(a-b, 0)
    return volumes, areas+areas.T


def _amount_generator(areas, volumes, permeability):
    conductances = permeability*np.asarray(areas)
    stiffness = np.diag(conductances.sum(axis=1))-conductances
    return -stiffness/np.asarray(volumes)[None, :]


def tracking_reference(case, times, config, method):
    """Analytic A(t), V(t) amount ODE, independently split at every corner."""
    initial_volumes, _ = tracking_truth(0., case["gap"], config)
    state = initial_volumes*np.asarray(config["initial_concentrations"], dtype=float)
    result = np.empty((len(times), 4))
    result[0] = state
    def rhs(t, amounts):
        volumes, areas = tracking_truth(t, case["gap"], config)
        return _amount_generator(areas, volumes, case["permeability"]) @ amounts
    for lower, upper in zip([0., .5, 1., 1.5], [.5, 1., 1.5, 2.]):
        solution = solve_ivp(rhs, (lower, upper), state, method=method, dense_output=True,
                             rtol=1e-11, atol=1e-13, max_step=.02)
        if not solution.success:
            raise RuntimeError(f"{method} analytic reference failed: {solution.message}")
        selected = (times > lower) & (times <= upper)
        result[selected] = solution.sol(times[selected]).T
        state = solution.y[:, -1]
    return result


def _tracking_snapshot_audit(snapshot, t, gap, config):
    volumes, areas = tracking_truth(t, gap, config)
    candidate_volumes, candidate_areas = np.asarray(snapshot["volumes"]), np.asarray(snapshot["areas"])
    resolved = (snapshot["owners"] == [1, 2, 3, 4]
                and candidate_volumes.shape == (4,) and candidate_areas.shape == (4, 4)
                and np.isfinite(candidate_volumes).all() and np.isfinite(candidate_areas).all()
                and (candidate_volumes > 0).all() and (candidate_areas >= 0).all()
                and np.array_equal(candidate_areas, candidate_areas.T)
                and np.array_equal(np.diag(candidate_areas), np.zeros(4)))
    area_error = float(np.max(np.abs(snapshot["areas"]-areas)))
    volume_error = float(np.max(np.abs(snapshot["volumes"]/volumes-1)))
    closure_error, mesh_volume_error = 0., 0.
    for index, owner in enumerate(snapshot["owners"]):
        mesh = snapshot["meshes"][owner]
        triangles = np.asarray(mesh["vertices"])[np.asarray(mesh["triangles"])]
        cross = np.cross(triangles[:, 1]-triangles[:, 0], triangles[:, 2]-triangles[:, 0])
        closure_error = max(closure_error, float(np.max(np.abs(cross.sum(axis=0)/2))))
        signed_volume = np.einsum("ij,ij->i", triangles[:, 0], cross).sum()/6
        mesh_volume_error = max(mesh_volume_error, abs(signed_volume/volumes[index]-1))
    return dict(all_states_resolved=bool(resolved), maximum_area_absolute_error=area_error,
                maximum_volume_relative_error=volume_error,
                maximum_mesh_volume_relative_error=float(mesh_volume_error),
                maximum_mesh_closure_absolute_error=float(closure_error))


def _tracking_events_valid(snapshots):
    previous, used_ids = {}, set()
    for snapshot in snapshots:
        current = {tuple(interface["owners"]): interface["shared_interface_id"]
                   for interface in snapshot["interfaces"]}
        active = {(snapshot["owners"][i], snapshot["owners"][j])
                  for i in range(4) for j in range(i+1, 4) if snapshot["areas"][i, j] > 0}
        formed, lost = set(current)-set(previous), set(previous)-set(current)
        if (set(current) != active or len(current) != len(snapshot["interfaces"])
                or {tuple(p) for p in snapshot["formed"]} != formed
                or {tuple(p) for p in snapshot["lost"]} != lost
                or any(current[pair] != previous[pair] for pair in set(current) & set(previous))
                or any(not isinstance(current[pair], str) or not current[pair] or current[pair] in used_ids for pair in formed)
                or len(set(current.values())) != len(current)):
            return False
        for interface in snapshot["interfaces"]:
            a, b = interface["owners"]
            if interface["area"] != snapshot["areas"][a-1, b-1]:
                return False
        used_ids.update(current[pair] for pair in formed)
        previous = current
    return True


def evaluate_tracking_path(spec, config, reference):
    """Conservative midpoint exponential in amounts; no geometry-reference input."""
    from embryo.contact_geometry import RectilinearPartitionTracker
    case, dt = config["cases"][spec["case_index"]], spec["dt"]
    times = np.arange(round(config["duration"]/dt)+1)*dt
    tracker = RectilinearPartitionTracker()
    snapshots, events, audits = [], [], []
    for t in times:
        snapshot = tracker.update(**tracking_geometry(float(t), case["gap"], config))
        snapshots.append(snapshot)
        events.append(dict(time=float(t), formed=[list(p) for p in snapshot["formed"]],
                           lost=[list(p) for p in snapshot["lost"]],
                           interfaces=[dict(owners=i["owners"], shared_interface_id=i["shared_interface_id"])
                                       for i in snapshot["interfaces"]]))
        audits.append(_tracking_snapshot_audit(snapshot, float(t), case["gap"], config))
    volumes = np.stack([s["volumes"] for s in snapshots])
    areas = np.stack([s["areas"] for s in snapshots])
    amounts = np.empty_like(volumes)
    amounts[0] = volumes[0]*np.asarray(config["initial_concentrations"], dtype=float)
    midpoint_volumes, midpoint_areas = [], []
    for index, t in enumerate(times[:-1]):
        midpoint = RectilinearPartitionTracker().update(**tracking_geometry(float(t+dt/2), case["gap"], config))
        midpoint_volumes.append(midpoint["volumes"])
        midpoint_areas.append(midpoint["areas"])
        audits.append(_tracking_snapshot_audit(midpoint, float(t+dt/2), case["gap"], config))
        amounts[index+1] = expm(dt*_amount_generator(midpoint["areas"], midpoint["volumes"], case["permeability"])) @ amounts[index]
    concentrations = amounts/volumes
    fine_stride = round(dt/min(config["timesteps"]))
    reference_amounts = reference[::fine_stride]
    reference_volumes = np.stack([tracking_truth(float(t), case["gap"], config)[0] for t in times])
    reference_concentrations = reference_amounts/reference_volumes
    first_mass = amounts[0].sum()
    counts = {f"{a}-{b}": sum([a, b] in event["formed"] for event in events)
              for a, b in [(1, 4), (2, 3)]}
    record = dict(spec=spec, case_name=case["name"], operational_error=None,
                  events=events, episode_counts=counts,
                  contact_episodes_valid=_tracking_events_valid(snapshots),
                  all_states_resolved=all(a["all_states_resolved"] for a in audits),
                  maximum_relative_mass_error=float(np.max(np.abs(amounts.sum(axis=1)/first_mass-1))),
                  minimum_amount=float(amounts.min()),
                  maximum_concentration_absolute_error=float(np.max(np.abs(concentrations-reference_concentrations))),
                  maximum_amount_change=float(np.max(np.abs(amounts-amounts[0]))),
                  maximum_cross_row_area=float(np.max(areas[:, :2, 2:])))
    for key in audits[0]:
        if key != "all_states_resolved":
            record[key] = max(a[key] for a in audits)
    arrays = dict(times=times, amounts=amounts, concentrations=concentrations, volumes=volumes,
                  areas=areas, reference_amounts=reference_amounts,
                  midpoint_times=times[:-1]+dt/2, midpoint_volumes=np.stack(midpoint_volumes),
                  midpoint_areas=np.stack(midpoint_areas),
                  vertices=np.stack([[s["meshes"][o]["vertices"] for o in s["owners"]] for s in snapshots]),
                  triangles=np.stack([snapshots[0]["meshes"][o]["triangles"] for o in snapshots[0]["owners"]]))
    return record, arrays


def summarize_tracking(records, references, config):
    expected = tracking_fixture_specs(config)
    complete = (len(records) == len(expected)
                and sorted((r["spec"] for r in records), key=lambda s: s["case_id"]) == expected)
    gates, rows, refinement = config["gates"], [], []
    for record in records:
        case = config["cases"][record["spec"]["case_index"]]
        geometry_ok = all(record[k] <= gates["geometry_absolute"] for k in
                          ["maximum_area_absolute_error", "maximum_mesh_closure_absolute_error"])
        volumes_ok = all(record[k] <= gates["volume_relative"] for k in
                         ["maximum_volume_relative_error", "maximum_mesh_volume_relative_error"])
        control_ok = ((case["gap"] == 0 or record["maximum_cross_row_area"] == 0)
                      and (case["permeability"] != 0 or record["maximum_amount_change"] <= gates["amount_relative"]))
        expected_episodes = {"1-4": 0, "2-3": 0} if case["gap"] else {"1-4": 2, "2-3": 1}
        passed = (not record.get("operational_error") and record["all_states_resolved"] and record["contact_episodes_valid"]
                  and geometry_ok and volumes_ok and control_ok and record["episode_counts"] == expected_episodes
                  and record["maximum_relative_mass_error"] <= gates["amount_relative"]
                  and record["minimum_amount"] >= -gates["amount_relative"]
                  and record["maximum_concentration_absolute_error"] <= gates["concentration_absolute"])
        rows.append(dict(case_id=record["spec"]["case_id"], passed=bool(passed)))
    for ci, case in enumerate(config["cases"]):
        selected = sorted((r for r in records if r["spec"]["case_index"] == ci), key=lambda r: -r["spec"]["dt"])
        errors = [r["maximum_concentration_absolute_error"] for r in selected]
        passed = (len(errors) == len(config["timesteps"]) and all(b <= a+gates["monotonic_slack"] for a, b in zip(errors, errors[1:]))
                  and errors[-1] <= gates["finest_concentration_absolute"])
        refinement.append(dict(case_name=case["name"], errors=errors, passed=bool(passed)))
    reference_ok = len(references) == len(config["cases"]) and all(r["maximum_concentration_absolute_difference"] <= gates["reference_agreement"] for r in references)
    passed = complete and reference_ok and all(r["passed"] for r in rows+refinement)
    return dict(complete=bool(complete), total=len(records), expected_total=len(expected),
                case_checks=rows, refinement_checks=refinement, reference_checks=references,
                references_agree=bool(reference_ok), closed_partition_tracking_passed=bool(passed),
                developmental_promotion_allowed=False, mechanics_qualified=False,
                diffuse_field_reconstruction_qualified=False,
                scope="Prescribed axis-aligned closed partition; contact discovery and conservative moving-volume transport only.")


def prepare_tracking(output, config_path, config):
    from embryo.contact_geometry import rectilinear_protocol as candidate_protocol
    specs = tracking_fixture_specs(config)
    sources = [ROOT/p for p in config["sources"]]+[config_path, Path(config["design_path"])]
    # Resolve every source before creating the one-shot output directory.
    pins = [dict(path=str(p), sha256=sha256(p)) for p in sources]
    output.mkdir(parents=True, exist_ok=False)
    manifest = dict(created_utc=utcnow(), config=config, config_path=str(config_path), fixtures=specs,
                    candidate_parameters=candidate_protocol(), pins=pins,
                    scope="Prescribed closed rectilinear cells; no mechanics, diffuse topology or development.",
                    developmental_promotion_allowed=False)
    write_json(output/"protocol.json", manifest)
    write_json(output/"progress.json", dict(state="prepared", completed=0, total=len(specs), updated_utc=utcnow()))
    return manifest


def run_tracking(output, manifest):
    """One attempt; saved start marker prohibits implicit restart or replacement."""
    marker = output/"execution_started.json"
    if marker.exists() or (output/"summary.json").exists() or (output/"paths.npz").exists():
        raise ValueError("Tracking study already started; automatic rerun/overwrite refused")
    with marker.open("x") as handle:
        handle.write(json.dumps(dict(started_utc=utcnow()))+"\n")
    protocol_sha = sha256(output/"protocol.json")
    if validate_pins(output) != manifest:
        raise ValueError("Frozen protocol changed before execution")
    config, records, paths, references = manifest["config"], [], {}, []
    fine_times = np.arange(round(config["duration"]/min(config["timesteps"]))+1)*min(config["timesteps"])
    started = time.monotonic()
    for ci, case in enumerate(config["cases"]):
        radau, bdf = [tracking_reference(case, fine_times, config, method) for method in ["Radau", "BDF"]]
        truth_volumes = np.stack([tracking_truth(t, case["gap"], config)[0] for t in fine_times])
        references.append(dict(case_name=case["name"], maximum_concentration_absolute_difference=float(np.max(np.abs((radau-bdf)/truth_volumes)))))
        paths[f"reference_{ci}_times"], paths[f"reference_{ci}_radau"], paths[f"reference_{ci}_bdf"] = fine_times, radau, bdf
        for spec in (s for s in manifest["fixtures"] if s["case_index"] == ci):
            record, arrays = evaluate_tracking_path(spec, config, radau)
            records.append(record)
            paths.update({f"{spec['case_id']}_{key}": value for key, value in arrays.items()})
            write_json(output/"progress.json", dict(state="running", completed=len(records), total=len(manifest["fixtures"]), updated_utc=utcnow()))
    summary = summarize_tracking(records, references, config)
    if sha256(output/"protocol.json") != protocol_sha:
        raise ValueError("Frozen protocol changed during execution")
    validate_pins(output)
    np.savez_compressed(output/"paths.npz", **paths)
    review = dict(source_protocol_sha256=protocol_sha, source_pins=manifest["pins"],
                  reviewed_utc=utcnow(), run_wall_seconds=time.monotonic()-started,
                  records=records, summary=summary, paths_sha256=sha256(output/"paths.npz"))
    write_json(output/"summary.json", review)
    write_json(output/"progress.json", dict(state="complete", completed=len(records), total=len(manifest["fixtures"]), updated_utc=utcnow(), closed_partition_tracking_passed=summary["closed_partition_tracking_passed"]))
    return review


def prepare(output, config_path):
    output, config_path = Path(output), Path(config_path).resolve()
    config = json.loads(config_path.read_text())
    if config.get("kind") == "closed_partition_tracking":
        return prepare_tracking(output, config_path, config)
    from embryo.contact_geometry import protocol as candidate_protocol
    sources = [Path(__file__).resolve(), ROOT/"embryo/contact_geometry.py",
               ROOT/"docs/contact_geometry.md", config_path]
    output.mkdir(parents=True, exist_ok=False)
    manifest = dict(created_utc=utcnow(), config=config, config_path=str(config_path),
                    fixtures=fixture_specs(config), candidate_parameters=candidate_protocol(),
                    pins=[dict(path=str(p), sha256=sha256(p)) for p in sources],
                    scope="Supplied open interface patches and material topology; not reconstruction or closed cells.",
                    developmental_promotion_allowed=False)
    write_json(output/"protocol.json", manifest)
    write_json(output/"progress.json", dict(state="prepared", completed=0, total=len(manifest["fixtures"]), updated_utc=utcnow()))
    return manifest


def validate_pins(output):
    manifest = json.loads((Path(output)/"protocol.json").read_text())
    for pin in manifest["pins"]:
        if sha256(pin["path"]) != pin["sha256"]:
            raise ValueError(f"Frozen source changed: {pin['path']}")
    return manifest


def run(output, workers=4):
    output = Path(output)
    manifest = validate_pins(output)
    if manifest["config"].get("kind") == "closed_partition_tracking":
        return run_tracking(output, manifest)
    protocol_sha = sha256(output/"protocol.json")
    config, specs = manifest["config"], manifest["fixtures"]
    cases = output/"cases"
    cases.mkdir(exist_ok=True)
    records, pending = [], []
    for spec in specs:
        checkpoint = cases/(spec["case_id"]+".json")
        if checkpoint.exists():
            saved = json.loads(checkpoint.read_text())
            if saved.get("source_protocol_sha256") != protocol_sha or saved["spec"] != spec:
                raise ValueError(f"Checkpoint protocol mismatch: {checkpoint}")
            records.append(saved)
        else:
            pending.append(spec)
    started = time.monotonic()
    def progress(state):
        write_json(output/"progress.json", dict(state=state, completed=len(records), total=len(specs), workers=workers,
                   operational_errors=sum(bool(r.get("operational_error")) for r in records),
                   run_wall_seconds=time.monotonic()-started, source_protocol_sha256=protocol_sha, updated_utc=utcnow()))
    progress("running")
    with ProcessPoolExecutor(max_workers=workers) as pool:
        futures = {pool.submit(evaluate_fixture, spec, config): spec for spec in pending}
        for future in as_completed(futures):
            spec = futures[future]
            try:
                record = future.result()
            except Exception as exc:
                record = dict(spec=spec, measurement=None, truth=None, transport=None,
                              operational_error=f"{type(exc).__name__}: {exc}", wall_seconds=None)
            record["source_protocol_sha256"] = protocol_sha
            write_json(cases/(spec["case_id"]+".json"), record)
            records.append(record)
            progress("running")
    records.sort(key=lambda r: r["spec"]["case_id"])
    review = dict(source_protocol_sha256=protocol_sha, source_pins=manifest["pins"],
                  candidate_parameters=manifest["candidate_parameters"], reviewed_utc=utcnow(),
                  summary=summarize(records, config))
    write_json(output/"review.json", review)
    progress("complete")
    return review


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    p = sub.add_parser("prepare")
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--config", type=Path, required=True)
    p = sub.add_parser("run")
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    if args.command == "prepare":
        result = prepare(args.output, args.config)
        print(json.dumps(dict(state="prepared", cases=len(result["fixtures"]))))
    else:
        if args.workers < 1:
            parser.error("workers must be positive")
        result = run(args.output, args.workers)
        print(json.dumps({key: value for key, value in result["summary"].items()
                          if key == "complete" or key.endswith("_passed") or key == "developmental_promotion_allowed"}))


if __name__ == "__main__":
    main()
