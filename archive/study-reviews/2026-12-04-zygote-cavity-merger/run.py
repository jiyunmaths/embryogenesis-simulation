"""Develop dry zygotes, inflate contact lenses and measure finite apertures."""

from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
import hashlib
import importlib.util
import json
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import trapezoid
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import ConvexHull, HalfspaceIntersection

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT))
from benchmarks import blastocyst_dividing_zygote_cavitation as division

SEEDS = (1311, 1312, 1313)
RADIUS = division.R0_ENV
NORMALS = division.ENV_NORMALS
WATER_FRACTION = 0.01
FILM = 0.025
THETA = np.pi / 4
CAP_HEIGHT = np.tan(THETA / 2)
CAP_VOLUME = np.pi * CAP_HEIGHT * (3 + CAP_HEIGHT**2) / 3
WET = 0.001
APERTURE = 0.002
END = 120.0
SAMPLE = 0.5
CLOCKS = (0.04, 0.02)
PROTOCOL_HASH = "802d13001d86183c39dddfe347bb75ebc9cb6a8f696fc6001df9ba6bf454733a"


@dataclass(frozen=True)
class Arm:
    uniform: bool = False
    coupling: bool = True
    pump: bool = True
    conductance: float = 0.08
    stiffness: float = 30.0
    slack: float = 0.8
    permissive: bool = False
    fusion: bool = True


ARMS = {
    "uniform": Arm(uniform=True),
    "core": Arm(),
    "coupling_off": Arm(coupling=False),
    "pump_off": Arm(pump=False),
    "core_slit": Arm(conductance=0.08 * division.SLIT_CONDUCTANCE_SCALE),
    "core_slack": Arm(slack=3.0),
    "core_unconfined": Arm(stiffness=0.0),
    "permissive": Arm(permissive=True, slack=3.0),
    "permissive_no_fusion": Arm(permissive=True, slack=3.0, fusion=False),
    "permissive_slit": Arm(permissive=True, slack=3.0, conductance=0.08 * division.SLIT_CONDUCTANCE_SCALE),
}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_resources():
    path = HERE.parent / "2026-12-04-demand-driven-cavitation" / "run.py"
    spec = importlib.util.spec_from_file_location("demand_assay", path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def section_polygon(vertices, normal):
    center = vertices.mean(axis=0)
    u = vertices[0] - center
    u /= np.linalg.norm(u)
    v = np.cross(normal, u)
    centered = vertices - center
    boundary = vertices[ConvexHull(np.column_stack((centered @ u, centered @ v))).vertices]
    nxt = np.roll(boundary, -1, axis=0)
    weights = np.linalg.norm(np.cross(boundary - center, nxt - center), axis=1) / 2
    centroid = np.average((boundary + nxt + center) / 3, weights=weights, axis=0)
    return centroid, weights.sum()


@dataclass
class Contacts:
    pairs: list
    x: np.ndarray
    normal: np.ndarray
    areas: np.ndarray
    hull_volume: float
    i: np.ndarray
    j: np.ndarray
    length: np.ndarray
    p: np.ndarray
    d: np.ndarray
    q: np.ndarray
    e: np.ndarray

    def radii(self, volume):
        return np.cbrt(volume * WATER_FRACTION * self.hull_volume / CAP_VOLUME)

    def apertures(self, volume):
        r = self.radii(volume)
        ri, rj = r[self.i], r[self.j]
        hi = np.sqrt(np.maximum((ri - self.d) * (ri + self.d), 0))
        hj = np.sqrt(np.maximum((rj - self.e) * (rj + self.e), 0))
        lo = np.maximum(np.maximum(self.p - hi, self.q - hj), 0)
        high = np.minimum(np.minimum(self.p + hi, self.q + hj), self.length)
        return ((volume[self.i] >= WET) & (volume[self.j] >= WET)
                & (ri > self.d) & (rj > self.e) & (high - lo >= APERTURE))

    def clearance(self, radii):
        # Support of a closed symmetric double spherical cap against each outer plane.
        cos = abs(self.normal @ NORMALS.T)
        sin = np.sqrt(np.maximum(0, 1 - cos**2))
        sphere = (1 + CAP_HEIGHT**2) / (2 * CAP_HEIGHT)
        shift = sphere - CAP_HEIGHT
        relative_support = np.where(cos >= shift / sphere, sphere - shift * cos, sin)
        return np.min(1 - self.x @ NORMALS.T - radii[:, None] * relative_support, axis=1)


def contact_geometry(step):
    base = np.full(len(NORMALS), RADIUS)
    sites = step["sites_ref"]
    fit = division.constrain_compartments(sites, step["vols"], np.zeros(3), NORMALS, base, tol=1e-9)
    if fit is None or not np.allclose(fit["areas"], step["areas_cc_ref"], atol=1e-5):
        raise ValueError("Could not reproduce reference contact areas")
    weights = fit["weights"] / RADIUS**2
    sites = sites / RADIUS
    n = len(sites)
    faces = {}
    borders = {}
    for cell in range(n):
        others = np.delete(np.arange(n), cell)
        normal = sites[others] - sites[cell]
        length = np.linalg.norm(normal, axis=1)
        offset = (np.sum(sites[others]**2, axis=1) - sites[cell] @ sites[cell]
                  - weights[others] + weights[cell]) / (2 * length)
        directions = normal / length[:, None]
        normals = np.vstack((directions, NORMALS))
        offsets = np.r_[offset, np.ones(len(NORMALS))]
        hs = HalfspaceIntersection(np.column_stack((normals, -offsets)), fit["hints"][cell] / RADIUS)
        vertices = hs.intersections
        on = abs(vertices @ directions.T - offset) < 2e-8
        near = np.flatnonzero(step["areas_cc_ref"][cell, others] > 0)
        for idx, a in enumerate(near):
            face = tuple(sorted((cell, int(others[a]))))
            if cell < others[a]:
                center, area = section_polygon(vertices[on[:, a]], directions[a])
                expected = fit["areas"][face] / RADIUS**2
                if not np.isclose(area, expected, atol=1e-7):
                    raise ValueError(("face-area mismatch", area, expected))
                faces[face] = (center, directions[a], area)
            for b in near[idx + 1:]:
                segment = vertices[on[:, a] & on[:, b]]
                if len(segment) < 2:
                    continue
                edge = tuple(sorted((face, tuple(sorted((cell, int(others[b])))))))
                if len(segment) != 2 or np.linalg.norm(segment[1] - segment[0]) < 1e-8:
                    raise ValueError("Unexpected finite shared edge")
                borders[edge] = segment
    ordered = sorted(faces)
    index = {pair: idx for idx, pair in enumerate(ordered)}
    x = np.array([faces[f][0] for f in ordered])
    normal = np.array([faces[f][1] for f in ordered])
    areas = np.array([faces[f][2] for f in ordered])
    i, j = np.array([(index[a], index[b]) for a, b in borders]).T
    ends = np.array(list(borders.values()))
    start = ends[:, 0]
    delta = ends[:, 1] - start
    length = np.linalg.norm(delta, axis=1)
    direction = delta / length[:, None]

    def project(k):
        d = x[k] - start
        param = np.sum(d * direction, axis=1)
        return param, np.linalg.norm(d - param[:, None] * direction, axis=1)

    p, d = project(i)
    q, e = project(j)
    pairs = [tuple(sorted((step["addrs"][a], step["addrs"][b]))) for a, b in ordered]
    return Contacts(pairs, x, normal, areas, fit["v_env"] / RADIUS**3, i, j, length, p, d, q, e)


def pack_history(seed):
    ref = division.build_reference_cleavage_schedule(seed)
    steps = []
    last = None
    for step in ref["steps"]:
        if step["n_now"] < 16:
            continue
        if last is None or last["n"] != step["n_now"]:
            item = dict(t=step["t_start"], n=step["n_now"], seal=step["s_tj_raw"],
                        geom=contact_geometry(step))
            steps.append(item)
            last = item
    assert ref["steps"][0]["n_now"] == 2 and steps[-1]["n"] == 64
    return steps, {k: ref[k] for k in ("max_ref_vol_err", "max_ref_recip_err")}


def radial_state(resource, g, cells, uniform):
    config = resource.Scenario(diffusivity_factor=0.7, outside_shell=True,
                               uptake_radius=1.0 if uniform else 0.5,
                               oxygen_end_fmol_s=5.51, glucose_end_pmol_h=7.0)
    lo, hi = config.flux_endpoints()
    uptake = lo + np.clip((cells - 16) / 48, 0, 1) * (hi - lo)
    concentration, _ = resource.profile(config, uptake, np.minimum(np.linalg.norm(g.x, axis=1), 1))
    if concentration is None:
        raise ValueError("Uptake exceeds supply")
    return np.prod(np.clip(concentration / np.array([0.8, 0.85]), 0, 1), axis=1)


def remap(old, new, values):
    index = {pair: j for j, pair in enumerate(new.pairs)}
    new_state = np.zeros((len(new.pairs), 2))
    lost = np.zeros(2)
    for j, (a, b) in enumerate(old.pairs):
        if not np.any(values[j]):
            continue
        if (a, b) in index:
            recipient = index[a, b]
        else:
            candidates = [k for k, (x, y) in enumerate(new.pairs)
                          if (x.startswith(a) and y.startswith(b)) or (x.startswith(b) and y.startswith(a))]
            if not candidates:
                lost += values[j]
                continue
            recipient = min(candidates, key=lambda k: np.linalg.norm(new.x[k] - old.x[j]))
        new_state[recipient] += values[j]
    return new_state, lost


def components(g, apertures):
    n = len(g.x)
    if not np.any(apertures):
        return np.arange(n)
    adjacency = coo_matrix((np.ones(apertures.sum()), (g.i[apertures], g.j[apertures])), shape=(n, n))
    return connected_components(adjacency.tocsr(), directed=False)[1]


def pressure(v):
    # A curvature ratio of ten relative to the elastic slope at v = 0.025.
    stiffness = 1.5
    gamma = 10 * 3 * stiffness * (0.025 + FILM)**(4 / 3)
    return 0.25 + stiffness * v + gamma * ((v + FILM)**(-1 / 3) - FILM**(-1 / 3))


def increments(g, arm, state, active, supply, labels, dt):
    volume, amount = state.T
    c = (amount + FILM) / (volume + FILM)
    totals = np.bincount(labels, volume)
    p = np.maximum(0, pressure(totals)[labels] + arm.stiffness * max(volume.sum() - arm.slack, 0))
    area = g.areas * active
    bath = 0.8 * area / max(area.sum(), 1e-15) * (c - 1 - p)
    bath = np.maximum(bath, 0) + np.minimum(bath, 0) * volume / (volume + FILM)
    source = 0.18 * np.minimum(area / np.median(g.areas), 1) * (1 - c + arm.pump * 1.10 * supply)

    i, j = g.i, g.j
    force = p[i] - p[j]
    up = np.where(force >= 0, i, j)
    down = np.where(force >= 0, j, i)
    flow = (arm.conductance * (g.length / 0.1) * abs(force) * active[down]
            * volume[up] / (volume[up] + FILM))
    # Limited explicit export preserves positivity and antisymmetric transfer.
    discharge = np.bincount(up, flow, minlength=len(volume)) + np.maximum(-bath, 0)
    fraction = np.minimum(1, volume / np.maximum(dt * discharge, 1e-30))
    flow *= fraction[up]
    bath = np.maximum(bath, 0) + np.minimum(bath, 0) * fraction
    advected = c[up] * flow
    change_v = bath + np.bincount(down, flow, minlength=len(volume)) - np.bincount(up, flow, minlength=len(volume))
    change_m = source + np.bincount(down, advected, minlength=len(volume)) - np.bincount(up, advected, minlength=len(volume))

    water = np.maximum(0, totals + dt * np.bincount(labels, change_v))
    amount_pool = np.bincount(labels, amount) + dt * np.bincount(labels, change_m)
    old_shares = volume / np.maximum(totals[labels], 1e-30)
    shares = np.where(totals[labels] > 0, old_shares, 1)
    shares /= np.bincount(labels, shares)[labels]
    vnew = water[labels] * shares
    # Account for the dormant film on every constituent when mixing retained salt.
    films = np.bincount(labels) * FILM
    if len(totals) != len(films):
        raise ValueError("Component index mismatch")
    cnew = (amount_pool + films) / (water + films)
    mnew = cnew[labels] * (vnew + FILM) - FILM
    return np.column_stack((vnew, mnew)), dt * np.array([bath.sum(), source.sum()])


def score_snapshot(g, t, state, labels, balance, lost):
    v = state[:, 0]
    wet = v >= WET
    total = v.sum()
    wet_total = np.bincount(labels, np.where(wet, v, 0))
    lead = wet_total.argmax()
    members = np.flatnonzero(wet & (labels == lead))
    clearance = g.clearance(g.radii(v))
    return dict(t=float(t), water=float(total), open_water=int(wet.sum()),
                groups=int(np.count_nonzero(wet_total)), share=float(wet_total[lead] / max(total, 1e-30)),
                clearance=float(clearance[members].min()) if len(members) else None,
                exposed_water=float(v[clearance <= 0].sum()),
                crossing=int(np.count_nonzero(wet & (clearance <= 0))),
                lead_members=members.tolist(), lost=lost.tolist(), net_bath=balance.tolist())


def simulate(resource, steps, arm, dt):
    first_wet = None
    first_open = None
    max_error = np.zeros(2)
    balance = np.zeros(2)
    lost = np.zeros(2)
    row = None
    events = []
    snapshots = [dict(t=0., n=1, water=0., open_water=0)]
    previous = None
    t_final_geometry = steps[-1]["t"]
    for idx, row in enumerate(steps):
        t, n, g = row["t"], row["n"], row["geom"]
        end = steps[idx + 1]["t"] if idx + 1 < len(steps) else END
        supply = radial_state(resource, g, n, arm.uniform)
        r = np.linalg.norm(g.x, axis=1)
        f = lambda x: np.exp(-0.5 * ((x - 0.7) / 0.12)**2)
        x = np.linspace(0, 1, 2001)
        load = np.full(len(r), 1.02) if arm.permissive else 0.78 + 0.3985 * (
            f(r) - trapezoid(3 * x * x * f(x), x))
        if previous is None:
            stress = 1 - supply
            state = np.zeros((len(g.x), 2))
        else:
            state, drop = remap(previous, g, state)
            lost += drop
            nearest = np.argmin(np.linalg.norm(g.x[:, None, :] - previous.x[None, :, :], axis=2), axis=1)
            stress = stress[nearest]
        old_labels = np.arange(len(g.x))
        was_wet = np.zeros(len(g.x), dtype=bool)
        previous = g
        while t < end - 1e-10:
            if not np.isfinite(state).all() or state[:, 0].min() < -1e-12 or state[:, 1].min() <= -FILM:
                raise ValueError(("invalid state", t, state.min(axis=0)))
            opening = load > 1 - 0.85 * stress * arm.coupling
            active = ((opening & (t >= 6 - 1e-10)) | (state[:, 0] >= WET))
            if first_open is None and np.any(active):
                first_open = [float(t), int(n), int(active.sum())]
            wet = state[:, 0] >= WET
            if first_wet is None and wet.any():
                first_wet = [float(t), int(n), int(wet.sum())]
            aperture = g.apertures(state[:, 0])
            labels = components(g, aperture) if arm.fusion else np.arange(len(g.x))
            if arm.fusion and aperture.any():
                joined = aperture & (old_labels[g.i] != old_labels[g.j]) & was_wet[g.i] & was_wet[g.j]
                if joined.any():
                    events.append(dict(t=float(t), n=n, edges=np.column_stack((g.i[joined], g.j[joined])).tolist(),
                                       minimum_clearance=float(g.clearance(g.radii(state[:, 0]))[
                                           np.unique(np.r_[g.i[joined], g.j[joined]])].min())))
            if abs(t - round(t / SAMPLE) * SAMPLE) < 1e-9:
                snapshots.append(score_snapshot(g, t, state, labels, balance, lost) | dict(n=n, apertures=int(aperture.sum())))
            next_sample = (np.floor((t + 1e-9) / SAMPLE) + 1) * SAMPLE
            step = min(dt, end - t, next_sample - t)
            state, budget = increments(g, arm, state, active, supply, labels, step)
            balance += budget
            max_error = np.maximum(max_error, abs(state.sum(axis=0) + lost - balance))
            stress += -np.expm1(-step / 0.8) * (1 - supply - stress)
            t += step
            old_labels, was_wet = labels, wet

    aperture = g.apertures(state[:, 0])
    labels = components(g, aperture) if arm.fusion else np.arange(len(g.x))
    snapshots.append(score_snapshot(g, END, state, labels, balance, lost) | dict(n=n, apertures=int(aperture.sum())))
    tail = [s for s in snapshots if s["t"] >= END - 10]
    final = tail[-1]
    family = set(final["lead_members"])
    terminal_events = [e for e in events if e["t"] >= t_final_geometry + 1e-10]
    completed = (bool(family)
                 and any(e["minimum_clearance"] >= 0.01 and any(i in family and j in family for i, j in e["edges"])
                         for e in terminal_events)
                 and all(s["share"] >= 0.8 and s["clearance"] >= 0.01
                         and family.intersection(s["lead_members"]) for s in tail)
                 and all(s.get("crossing", 0) == 0 for s in snapshots))
    if max(max_error) >= 1e-8:
        raise ValueError(("water or solute balance did not close", max_error))
    return dict(first_open=first_open, first_wet=first_wet, snapshots=snapshots,
                final=final, coupled_dominance=bool(completed), budget_error=max_error.tolist(),
                events=events), state[:, 0]


def run_seed(seed):
    res = load_resources()
    steps, validation = pack_history(seed)
    print(f"{seed}: fresh 1-to-{steps[-1]['n']} schedule ready, terminal geometry at {steps[-1]['t']}", flush=True)
    results = {}
    final_geometry = steps[-1]["geom"]
    geom_names = "x normal areas i j length p d q e hull_volume".split()
    arrays = {name: getattr(final_geometry, name) for name in geom_names}
    arrays["pairs"] = np.array(final_geometry.pairs)
    for name, arm in ARMS.items():
        for dt in CLOCKS:
            model, volume = simulate(res, steps, arm, dt)
            label = f"{name}:{dt:g}"
            results[label] = model
            arrays[f"{name}_{dt:g}"] = volume
        print(f"{seed} {name}: {model['first_wet']}, {len(model['events'])} joins, "
              f"lead {model['final']['share']:.4f}, crossing {model['final']['crossing']}", flush=True)
    np.savez_compressed(HERE / f"geometry_{seed}.npz", **arrays)
    result = dict(seed=seed, validation=validation,
                  stages=[{k: s[k] for k in ("t", "n", "seal")} | {"contacts": len(s["geom"].x)} for s in steps],
                  records=results)
    (HERE / f"history_{seed}.json").write_text(json.dumps(result, allow_nan=False, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    if digest(HERE / "protocol.md") != PROTOCOL_HASH:
        raise RuntimeError("Protocol changed")
    with ProcessPoolExecutor(max_workers=3) as pool:
        list(pool.map(run_seed, SEEDS))
