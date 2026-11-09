"""Measure registered interfaces and track a restricted material partition.

``measure_interface`` does not reconstruct contacts from phase fields, discover
cell adjacency, or infer that two nearby surfaces touch.  Material relationship
and vertex correspondence are inputs.  A shared interface has two
oppositely oriented copies of one triangular surface; a registered medium layer
has matched, oppositely oriented surfaces related by one translation.  The
latter graph-layer consistency check is not a minimum-Euclidean-gap certificate.

Local mesh checks establish oriented manifold patches with boundary, including
holes and nonconvex patches.  They do not prove absence of global geometric
self-intersections or certify a complete cell partition.  Uncertain or invalid
measurements remain UNRESOLVED, with null area and conductance/P.

``RectilinearPartitionTracker`` separately discovers exact face contacts from
complete, closed axis-aligned material boxes.  It assumes that restricted
representation, rather than inferring a partition from diffuse or curved data.
"""

from __future__ import annotations

from collections import defaultdict
from itertools import product
from math import fsum
from numbers import Integral

import numpy as np


PROFILE_ID = "explicit-curved-material-interface-v1"
ROUND_OFF_MULTIPLIER = 64.0
RELATIVE_TOLERANCE = ROUND_OFF_MULTIPLIER * np.finfo(float).eps


def protocol():
    """Return the fixed representation contract before benchmark execution."""
    return {
        "profile_id": PROFILE_ID,
        "input": "explicit paired triangular surfaces and registered material relationship",
        "relationships": ["shared", "medium_layer", "unknown"],
        "known_metadata": ["two cell owners", "vertex correspondence", "material topology"],
        "candidate_receives_analytic_geometry": False,
        "roundoff_multiplier": ROUND_OFF_MULTIPLIER,
        "coordinate_tolerance": "64*machine_epsilon*max(abs(coordinates), joint coordinate span)",
        "double_area_tolerance": "64*machine_epsilon*max_axis_span(mesh)^2",
        "direction_tolerance": "64*machine_epsilon*face_double_area*translation_length",
        "shared_registration": "nonempty shared_interface_id; coincident corresponding vertices; opposite corresponding faces",
        "medium_registration": "nonempty medium_region_id; constant nonzero vertex translation; opposed corresponding faces; consistently signed transverse face projection",
        "area_rule": "sum of triangle cross-product norms/2 on side_a, counted once",
        "mesh_checks": ["finite coordinates", "integer indices", "nondegenerate triangles",
                        "no duplicate faces", "consistent edge orientation", "edge-connected patch",
                        "two-manifold vertex links with boundary"],
        "unsupported": ["contact discovery", "minimum Euclidean gap certification",
                        "global self-intersection certification", "phase-field decoding",
                        "extracellular transport"],
        "unresolved_conversion": "null area and conductance_over_P; exchange conversion raises even at P=0",
    }


class _InvalidInterface(ValueError):
    """Expected input-validation failure, distinct from operational errors."""


def _reject(reason):
    raise _InvalidInterface(reason)


def _owners(record):
    owners = record.get("owners")
    if (not isinstance(owners, (list, tuple, np.ndarray))
            or (isinstance(owners, np.ndarray) and owners.ndim != 1)
            or len(owners) != 2):
        _reject("two cell owners are required")
    if any(isinstance(owner, (bool, np.bool_)) or not isinstance(owner, Integral)
           or owner < 0 for owner in owners):
        _reject("cell owners must be nonnegative integers")
    result = [int(owner) for owner in owners]
    if result[0] == result[1]:
        _reject("cell owners must be distinct")
    return result


def _token(record, key):
    value = record.get(key)
    if not isinstance(value, str) or not value.strip():
        _reject(f"nonempty {key} is required")
    return value


def _connected(adjacency):
    if not adjacency:
        return False
    unseen = set(adjacency)
    stack = [unseen.pop()]
    while stack:
        fresh = set(adjacency[stack.pop()]) & unseen
        unseen.difference_update(fresh)
        stack.extend(fresh)
    return not unseen


def _mesh(value, name):
    if not isinstance(value, dict):
        _reject(f"{name} must contain vertices and triangles")
    try:
        raw_vertices = np.asarray(value.get("vertices"))
        if np.iscomplexobj(raw_vertices):
            _reject(f"{name} vertices must be real")
        vertices = np.asarray(raw_vertices, dtype=float)
        triangles = np.asarray(value.get("triangles"))
    except (TypeError, ValueError, OverflowError) as error:
        _reject(f"{name} arrays cannot be read: {error}")
    if vertices.ndim != 2 or vertices.shape[1:] != (3,) or len(vertices) < 3:
        _reject(f"{name} requires at least three 3D vertices")
    if not np.isfinite(vertices).all():
        _reject(f"{name} vertices must be finite")
    if (triangles.ndim != 2 or triangles.shape[1:] != (3,) or len(triangles) < 1
            or not np.issubdtype(triangles.dtype, np.integer)):
        _reject(f"{name} requires integer triangle indices")
    if np.any(triangles < 0) or np.any(triangles >= len(vertices)):
        _reject(f"{name} triangle index is out of bounds")
    triangles = triangles.astype(np.int64, copy=False)
    canonical = np.sort(triangles, axis=1)
    if np.any(np.diff(canonical, axis=1) == 0):
        _reject(f"{name} triangle repeats a vertex")
    if len(np.unique(canonical, axis=0)) != len(triangles):
        _reject(f"{name} contains duplicate faces")
    with np.errstate(over="ignore", invalid="ignore"):
        span = float(np.max(np.ptp(vertices, axis=0)))
        cross = np.cross(vertices[triangles[:, 1]] - vertices[triangles[:, 0]],
                         vertices[triangles[:, 2]] - vertices[triangles[:, 0]])
        double_area = np.linalg.norm(cross, axis=1)
        area_tolerance = RELATIVE_TOLERANCE * span * span
    if (not np.isfinite(span) or span <= 0 or not np.isfinite(cross).all()
            or not np.isfinite(double_area).all() or not np.isfinite(area_tolerance)
            or np.any(double_area <= area_tolerance)):
        _reject(f"{name} has degenerate or numerically unresolved triangles")

    edge_faces = defaultdict(list)
    links = defaultdict(lambda: defaultdict(set))
    for face_number, face in enumerate(triangles):
        a, b, c = (int(index) for index in face)
        for first, second in ((a, b), (b, c), (c, a)):
            edge_faces[tuple(sorted((first, second)))].append(
                (face_number, 1 if first < second else -1))
        for center, first, second in ((a, b, c), (b, c, a), (c, a, b)):
            links[center][first].add(second)
            links[center][second].add(first)
    adjacency = {index: set() for index in range(len(triangles))}
    for occurrences in edge_faces.values():
        if len(occurrences) > 2:
            _reject(f"{name} has a nonmanifold edge")
        if len(occurrences) == 2:
            (face_a, sign_a), (face_b, sign_b) = occurrences
            if sign_a == sign_b:
                _reject(f"{name} has inconsistent internal edge orientation")
            adjacency[face_a].add(face_b)
            adjacency[face_b].add(face_a)
    if not _connected(adjacency):
        _reject(f"{name} is not an edge-connected face patch")
    for link in links.values():
        degrees = [len(neighbors) for neighbors in link.values()]
        if (not _connected(link) or any(degree not in (1, 2) for degree in degrees)
                or sum(degree == 1 for degree in degrees) not in (0, 2)):
            _reject(f"{name} has a nonmanifold vertex link")

    # Cyclic permutations preserve orientation, odd permutations reverse it.
    inversions = ((triangles[:, 0] > triangles[:, 1]).astype(int)
                  + (triangles[:, 0] > triangles[:, 2]).astype(int)
                  + (triangles[:, 1] > triangles[:, 2]).astype(int))
    orientation = np.where(inversions % 2, -1, 1)
    order = np.lexsort((canonical[:, 2], canonical[:, 1], canonical[:, 0]))
    return vertices, canonical[order], orientation[order], cross, double_area


def _unresolved(reason, owners=None, relationship=None):
    return {"profile_id": PROFILE_ID, "status": "UNRESOLVED", "area": None,
            "conductance_over_P": None, "owners": owners, "relationship": relationship,
            "reason": reason}


def measure_interface(record):
    """Measure supplied shared topology, never infer contact from proximity.

    ``relationship='shared'`` requires a shared-interface registration token.
    ``relationship='medium_layer'`` requires a medium-region token and matched
    translated graph patches.  The zero direct-contact area in that branch comes
    from registered material topology; it is not a discovered impermeable gap.
    Unknown relationships always remain UNRESOLVED, even for identical meshes.
    Expected malformed input is reported as unresolved; operational errors are
    intentionally not swallowed.
    """
    owners = None
    relationship = None
    try:
        if not isinstance(record, dict):
            _reject("interface record must be a dictionary")
        owners = _owners(record)
        relationship = record.get("relationship")
        if not isinstance(relationship, str) or relationship not in ("shared", "medium_layer", "unknown"):
            _reject("unsupported or absent material relationship")
        if relationship == "unknown":
            _reject("material relationship is unknown; proximity cannot establish contact")
        registration_key = "shared_interface_id" if relationship == "shared" else "medium_region_id"
        registration = _token(record, registration_key)
        va, faces_a, orientation_a, cross_a, double_area_a = _mesh(record.get("side_a"), "side_a")
        vb, faces_b, orientation_b, _, _ = _mesh(record.get("side_b"), "side_b")
        if va.shape != vb.shape or not np.array_equal(faces_a, faces_b):
            _reject("sides require matched vertex correspondence and canonical triangle sets")
        if not np.array_equal(orientation_a, -orientation_b):
            _reject("corresponding side orientations must oppose")
        with np.errstate(over="ignore", invalid="ignore"):
            joint = np.concatenate((va, vb), axis=0)
            scale = max(float(np.max(np.abs(joint))), float(np.max(np.ptp(joint, axis=0))))
            tolerance = RELATIVE_TOLERANCE * scale
            displacement = vb - va
        if not np.isfinite(scale) or not np.isfinite(displacement).all():
            _reject("coordinate differences cannot be represented finitely")

        diagnostics = {"coordinate_tolerance": tolerance}
        if relationship == "shared":
            mismatch = float(np.max(np.abs(displacement)))
            if mismatch > tolerance:
                _reject("registered shared surfaces have noncoincident corresponding vertices")
            area = float(0.5 * np.sum(double_area_a))
            if not np.isfinite(area) or area <= 0:
                _reject("shared area cannot be represented as a finite positive number")
            status = "CONTACT"
            diagnostics["maximum_coordinate_mismatch"] = mismatch
        else:
            delta = displacement[0]
            residual = float(np.max(np.abs(displacement - delta)))
            distance = float(np.linalg.norm(delta))
            if residual > tolerance:
                _reject("registered medium-layer surfaces require one constant translation")
            if not np.isfinite(distance) or distance <= tolerance:
                _reject("medium-layer separation is numerically unresolved")
            with np.errstate(over="ignore", invalid="ignore"):
                projection = cross_a @ delta
                direction_tolerance = RELATIVE_TOLERANCE * double_area_a * distance
            if (not np.isfinite(projection).all() or not np.isfinite(direction_tolerance).all()
                    or not (np.all(projection > direction_tolerance)
                            or np.all(projection < -direction_tolerance))):
                _reject("translation must cross all oriented patch faces with one strict sign")
            area = 0.0
            status = "GAP"
            diagnostics.update(translation=delta.tolist(), translation_length=distance,
                               maximum_translation_residual=residual)
        return {"profile_id": PROFILE_ID, "status": status, "area": area,
                "conductance_over_P": area, "owners": owners, "relationship": relationship,
                "registration_id": registration, "reason": "registered material topology measured",
                "diagnostics": diagnostics}
    except _InvalidInterface as error:
        return _unresolved(str(error), owners, relationship)


def direct_conductance(result, permeability):
    """Return P*A only for a resolved material-interface measurement."""
    if not isinstance(result, dict) or result.get("status") not in ("CONTACT", "GAP"):
        raise ValueError("direct conductance requires resolved CONTACT or GAP")
    try:
        area = float(result["area"])
        coefficient = float(permeability)
    except (KeyError, TypeError, ValueError, OverflowError) as error:
        raise ValueError("finite area and permeability are required") from error
    if not np.isfinite(area) or area < 0 or not np.isfinite(coefficient) or coefficient < 0:
        raise ValueError("area and permeability must be finite and nonnegative")
    if result["status"] == "CONTACT" and area <= 0:
        raise ValueError("CONTACT requires positive area")
    if result["status"] == "GAP" and area != 0:
        raise ValueError("GAP requires exactly zero direct-contact area")
    conductance = coefficient * area
    if not np.isfinite(conductance):
        raise ValueError("direct conductance overflowed")
    return float(conductance)


class RectilinearPartitionTracker:
    """Discover contacts in a supplied closed, axis-aligned box partition.

    This restricted kinematic representation assumes each material region is
    exactly its input box: there are no unresolved films or hidden subregions.
    It does not decode phase fields, deform curved cells, solve mechanics, or
    resolve arbitrary physical gaps.  Cells and optional nonchemical medium
    boxes must have disjoint interiors and fill every elementary box induced by
    their exact boundary coordinates.  Numerical volume closure additionally
    uses relative tolerance 1e-12.  No supplied contact labels are accepted.

    A contact is the positive-area intersection of *exactly* coplanar opposed
    box faces.  No coordinate snapping or distance threshold is used; even a
    one-ULP positive gap has zero direct-contact area.  Interface identifiers
    persist while a pair remains in contact, and receive a new episode number
    after a lost contact reforms.  Invalid updates raise ``ValueError`` without
    changing that history.  Permeability and chemical states are not inputs.
    """

    profile_id = "closed-rectilinear-partition-v1"
    coverage_relative_tolerance = 1e-12

    def __init__(self):
        self._active = {}
        self._episodes = {}

    @staticmethod
    def _box(record, name, *, cell=False):
        allowed = {"lower", "upper", "owner"} if cell else {"lower", "upper"}
        if not isinstance(record, dict) or set(record) != allowed:
            raise ValueError(f"{name} requires exactly {sorted(allowed)}")
        bounds = []
        for key in ("lower", "upper"):
            try:
                raw = np.asarray(record[key])
                if raw.dtype.kind not in "iuf" or raw.shape != (3,):
                    raise ValueError("expected three real numeric coordinates")
                array = np.asarray(raw, dtype=float)
            except (TypeError, ValueError, OverflowError) as error:
                raise ValueError(f"{name} {key}: invalid bounds") from error
            if not np.isfinite(array).all():
                raise ValueError(f"{name} {key}: coordinates must be finite")
            bounds.append(array.copy())
        lower, upper = bounds
        with np.errstate(over="ignore", invalid="ignore", under="ignore"):
            width = upper - lower
            volume = float(np.prod(width))
        if np.any(width <= 0) or not np.isfinite(volume) or volume <= 0:
            raise ValueError(f"{name} requires finite positive box volume")
        return lower, upper, volume

    @staticmethod
    def _closed_mesh(lower, upper):
        vertices = np.array([
            [lower[0], lower[1], lower[2]], [upper[0], lower[1], lower[2]],
            [upper[0], upper[1], lower[2]], [lower[0], upper[1], lower[2]],
            [lower[0], lower[1], upper[2]], [upper[0], lower[1], upper[2]],
            [upper[0], upper[1], upper[2]], [lower[0], upper[1], upper[2]],
        ])
        triangles = np.array([
            [0, 2, 1], [0, 3, 2], [4, 5, 6], [4, 6, 7],
            [0, 4, 7], [0, 7, 3], [1, 2, 6], [1, 6, 5],
            [0, 1, 5], [0, 5, 4], [3, 7, 6], [3, 6, 2],
        ], dtype=np.int64)
        return {"vertices": vertices, "triangles": triangles}

    @staticmethod
    def _shared_face(first, second):
        lower_a, upper_a, _ = first
        lower_b, upper_b, _ = second
        for axis in range(3):
            if upper_a[axis] == lower_b[axis]:
                coordinate, sign = upper_a[axis], 1
            elif lower_a[axis] == upper_b[axis]:
                coordinate, sign = lower_a[axis], -1
            else:
                continue
            transverse = [index for index in range(3) if index != axis]
            low = np.maximum(lower_a[transverse], lower_b[transverse])
            high = np.minimum(upper_a[transverse], upper_b[transverse])
            if np.any(high <= low):
                continue  # Edge and vertex intersections carry no face area.
            vertices = np.empty((4, 3), dtype=float)
            vertices[:, axis] = coordinate
            vertices[:, transverse] = [[low[0], low[1]], [high[0], low[1]],
                                       [high[0], high[1]], [low[0], high[1]]]
            triangles = np.array([[0, 1, 2], [0, 2, 3]], dtype=np.int64)
            # In increasing transverse-axis order, the normal is -y for axis 1.
            if sign != (-1 if axis == 1 else 1):
                triangles = triangles[:, [0, 2, 1]]
            with np.errstate(over="ignore", invalid="ignore", under="ignore"):
                cross = np.cross(vertices[triangles[:, 1]] - vertices[triangles[:, 0]],
                                 vertices[triangles[:, 2]] - vertices[triangles[:, 0]])
                area = float(np.sum(np.linalg.norm(cross, axis=1)) / 2)
            if not np.isfinite(area) or area <= 0:
                raise ValueError("shared face area is not finitely representable")
            return area, {"vertices": vertices, "triangles": triangles}, {
                "vertices": vertices.copy(), "triangles": triangles[:, [0, 2, 1]].copy()}
        return None

    def update(self, domain, cells, medium=None):
        """Return measured areas, volumes, meshes, and formed/lost owner pairs.

        ``domain`` and each optional ``medium`` box contain ``lower``/``upper``
        length-three arrays.  Each cell additionally has a unique positive
        integer ``owner``.  Matrix rows use returned sorted ``owners``.
        ``meshes`` maps owners to eight vertices and twelve outward triangles.
        ``interfaces`` includes matched rectangle meshes for independent area
        checks, plus the tracker-generated ``shared_interface_id``.
        """
        domain_box = self._box(domain, "domain")
        if not isinstance(cells, (list, tuple)):
            raise ValueError("cells must be a sequence of boxes")
        if medium is None:
            medium = []
        if not isinstance(medium, (list, tuple)):
            raise ValueError("medium must be a sequence of boxes")
        chemical = {}
        for index, record in enumerate(cells):
            box = self._box(record, f"cell {index}", cell=True)
            owner = record["owner"]
            if (isinstance(owner, (bool, np.bool_)) or not isinstance(owner, Integral)
                    or owner <= 0 or int(owner) in chemical):
                raise ValueError("cell owners must be unique positive integers")
            chemical[int(owner)] = box
        medium_boxes = [self._box(record, f"medium {index}")
                        for index, record in enumerate(medium)]
        all_boxes = list(chemical.values()) + medium_boxes
        lower_domain, upper_domain, volume_domain = domain_box
        for index, (lower, upper, _) in enumerate(all_boxes):
            if np.any(lower < lower_domain) or np.any(upper > upper_domain):
                raise ValueError(f"material box {index} lies outside the domain")
            for lower_b, upper_b, _ in all_boxes[:index]:
                if np.all(np.minimum(upper, upper_b) > np.maximum(lower, lower_b)):
                    raise ValueError("material box interiors overlap")
        # Boundary-plane subdivision tests coverage without rounded midpoints.
        # Volume tolerance alone could otherwise hide a thin, omitted medium
        # layer.  Every positive interval between distinct floats is retained.
        planes = [np.unique([lower_domain[axis], upper_domain[axis]]
                            + [value for box in all_boxes for value in (box[0][axis], box[1][axis])])
                  for axis in range(3)]
        intervals = [list(zip(axis_planes[:-1], axis_planes[1:])) for axis_planes in planes]
        for elementary in product(*intervals):
            lower = np.array([interval[0] for interval in elementary])
            upper = np.array([interval[1] for interval in elementary])
            if not any(np.all(box[0] <= lower) and np.all(box[1] >= upper) for box in all_boxes):
                raise ValueError("material boxes leave an uncovered domain region")
        try:
            volume_sum = fsum(box[2] for box in all_boxes)
        except OverflowError as error:
            raise ValueError("partition volume cannot be represented finitely") from error
        residual = volume_sum - volume_domain
        if (not np.isfinite(residual)
                or abs(residual) > self.coverage_relative_tolerance * volume_domain):
            raise ValueError("material boxes do not cover the domain volume")

        owners = sorted(chemical)
        areas = np.zeros((len(owners), len(owners)), dtype=float)
        interfaces = []
        active, episodes = {}, self._episodes.copy()
        for row, owner_a in enumerate(owners):
            for column in range(row + 1, len(owners)):
                owner_b = owners[column]
                shared = self._shared_face(chemical[owner_a], chemical[owner_b])
                if shared is None:
                    continue
                pair = (owner_a, owner_b)
                if pair in self._active:
                    identifier = self._active[pair]
                else:
                    episodes[pair] = episodes.get(pair, 0) + 1
                    identifier = f"pair-{owner_a}-{owner_b}-episode-{episodes[pair]}"
                area, side_a, side_b = shared
                areas[row, column] = areas[column, row] = area
                active[pair] = identifier
                interfaces.append({"owners": list(pair), "area": area,
                                   "shared_interface_id": identifier,
                                   "side_a": side_a, "side_b": side_b})
        result = {"profile_id": self.profile_id, "owners": owners,
                  "volumes": np.array([chemical[owner][2] for owner in owners]),
                  "areas": areas, "interfaces": interfaces,
                  "formed": sorted(set(active) - set(self._active)),
                  "lost": sorted(set(self._active) - set(active)),
                  "meshes": {owner: self._closed_mesh(*chemical[owner][:2]) for owner in owners},
                  "domain_volume": volume_domain,
                  "medium_volume": fsum(box[2] for box in medium_boxes),
                  "coverage_residual": residual}
        self._active, self._episodes = active, episodes
        return result


def rectilinear_protocol():
    """Return the tracker contract independently of the curved-patch profile."""
    return {"profile_id": RectilinearPartitionTracker.profile_id,
            "input": "closed axis-aligned domain, positive-owner cell boxes, optional medium boxes",
            "material_assumption": "each supplied box is its complete material region; no hidden films",
            "interiors": "strictly disjoint across cells and medium",
            "coverage": "every exact boundary-plane elementary box has one material owner; volume sum agrees to relative tolerance 1e-12",
            "coverage_relative_tolerance": RectilinearPartitionTracker.coverage_relative_tolerance,
            "contact": "exactly coplanar opposed faces with strictly positive transverse overlap",
            "coordinate_snapping": False,
            "distance_cutoff": None,
            "positive_gap_direct_area": 0.,
            "zero_measure_intersection_direct_area": 0.,
            "chemical_graph_owners": "positive integer cell owners only; medium excluded",
            "area_rule": "sum of two rectangle triangle cross-product norms/2, counted once",
            "episode_rule": "stable pair ID during contact; increment episode after loss and reformation",
            "closed_mesh": "eight vertices and twelve outward oriented triangles per box",
            "invalid_input": "ValueError without advancing tracker history",
            "unsupported": ["mechanics", "phase-field decoding", "curved-cell contact discovery",
                            "arbitrary physical gap resolution", "extracellular chemical exchange"]}
