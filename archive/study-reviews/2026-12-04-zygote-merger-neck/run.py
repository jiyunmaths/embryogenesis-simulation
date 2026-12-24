"""Matched replay of a finite slit and a pressure-loaded local elastic mode."""

from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict, dataclass
import json
from math import expm1
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from prepare import HERE, PRE, earlier

START, END = 16., 30.
SAMPLE = .02
LENGTH = .02
REF_WIDTH, REF_GAP = .02, .01
G_SCALE = .08 / (REF_WIDTH * REF_GAP**3 / 2)
COMPLIANCE = .04
RESISTIVE_PRESSURE = .02
WALL_TIME = .25
WIDTH_GATE, AREA_GATE = .002, 1e-6
CLEARANCE_GATE = .01
LOCK = "a10cba8fcd1e946dd44aacfb41b787b6856fb6d4ebd291ffee0e89226dcfc7ce"
GAUSS = np.array([-.7745966692414834, 0., .7745966692414834])
WEIGHTS = np.array([5., 8., 5.]) / 18


@dataclass(frozen=True)
class Arm:
    pooling: bool = False
    mobility: float = 1.
    compliance: float = 0.
    storage: bool = True


ARMS = {
    "original": Arm(pooling=True, storage=False),
    "fixed": Arm(),
    "mobile": Arm(compliance=COMPLIANCE),
    "fixed_no_storage": Arm(storage=False),
    "fixed_slow": Arm(mobility=.1),
    "fixed_fast": Arm(mobility=10.),
    "mobile_stiff": Arm(compliance=COMPLIANCE / 4),
    "mobile_soft": Arm(compliance=4 * COMPLIANCE),
}
NOMINAL = ("original", "fixed", "mobile")
LEVELS = ((.02, 256), (.01, 256), (.005, 256), (.005, 64), (.005, 128), (.0025, 512))


def start_and_direction(g, edge):
    i, j = g.i[edge], g.j[edge]
    x, y = g.x[[i, j]]
    n, m = g.normal[[i, j]]
    direction = np.cross(n, m)
    direction /= np.linalg.norm(direction)
    if direction @ (y - x) * (g.q[edge] - g.p[edge]) < 0:
        direction *= -1
    start = np.linalg.solve(np.stack((n, m, direction)), np.array([n @ x, m @ y, direction @ x - g.p[edge]]))
    for center, proj, dist in zip((x, y), (g.p[edge], g.q[edge]), (g.d[edge], g.e[edge])):
        offset = center - start
        np.testing.assert_allclose(offset @ direction, proj, atol=1e-10)
        np.testing.assert_allclose(np.linalg.norm(offset - proj * direction), dist, atol=1e-10)
    return start, direction


@dataclass
class Section:
    width: float = 0.
    area: float = 0.
    conductance: float = 0.
    force: float = 0.
    max_gap: float = 0.
    bounds: tuple = (0., 0.)


class InfeasibleNeck(ValueError):
    """A prescribed opening would require more liquid than its donor holds."""


class Slit:
    def __init__(self, ref, geom, edge, intervals):
        self.ref = ref
        self.geom = geom
        self.edge = edge
        self.pair = np.array([geom.i[edge], geom.j[edge]])
        self.length = float(geom.length[edge])
        self.z = np.linspace(0., self.length, intervals + 1)
        self.dz = self.z[1] - self.z[0]
        center = (geom.p[edge] + geom.q[edge]) / 2
        relative = (self.z - center) / .06
        self.mode = np.maximum(0, 1 - relative**2)**2
        self.radial_sq = np.array([(self.z - geom.p[edge])**2 + geom.d[edge]**2,
                                   (self.z - geom.q[edge])**2 + geom.e[edge]**2])
        self.start, self.direction = start_and_direction(geom, edge)
        self.volume_unit = geom.hull_volume * ref.WATER_FRACTION

    def lines(self, v, lift):
        r = self.geom.radii(v)
        cap = self.ref.CAP_HEIGHT
        sphere = r * (1 + cap**2) / (2 * cap)
        shift = sphere - cap * r
        inside = 2 * (np.sqrt(np.maximum(0., sphere[:, None]**2 - self.radial_sq)) - shift[:, None])
        # Continue the contact gap with the tangent at the cap rim. A dry
        # lobe then retains a finite separation deficit at the shared line.
        radial = np.sqrt(self.radial_sq)
        deficit = 2 * np.tan(self.ref.THETA) * (r[:, None] - radial)
        gap = np.where(radial <= r[:, None], inside, deficit)
        return gap + lift * self.mode

    def section(self, gaps, p=(0., 0.)):
        a, b = gaps[:, :-1], gaps[:, 1:]
        if np.all(gaps[0] <= 0) or np.all(gaps[1] <= 0):
            return Section()
        slope = b - a
        hit = -a / np.where(slope != 0, slope, 1.)
        lo = np.max(np.where(a < 0, np.clip(hit, 0., 1.), 0.), axis=0)
        hi = np.min(np.where(b < 0, np.clip(hit, 0., 1.), 1.), axis=0)
        active = (hi > lo) & (np.maximum(a, b) > 0).all(axis=0)
        if not active.any():
            return Section()
        lo, hi = lo[active], hi[active]
        at = (hi + lo)[:, None] / 2 + (hi - lo)[:, None] / 2 * GAUSS
        h = np.maximum(a[:, active, None] + slope[:, active, None] * at, 0.)
        weight = (hi - lo)[:, None] * self.dz * WEIGHTS
        h1, h2 = h**3
        inverse = np.maximum(h1 + h2, 1e-99)
        throat_pressure = (p[0] * h1 + p[1] * h2) / inverse
        phi = self.mode[:-1][active, None] + np.diff(self.mode)[active, None] * at
        force = np.sum((throat_pressure - RESISTIVE_PRESSURE) * phi * weight) / REF_WIDTH
        indices = np.flatnonzero(active)
        return Section(width=float(weight.sum()), area=float(np.sum(np.minimum(h[0], h[1]) * weight)),
                       conductance=float(G_SCALE * np.sum(h1 * h2 / inverse * weight)), force=float(force),
                       max_gap=float(np.minimum(h[0], h[1]).max()),
                       bounds=(float(self.z[indices[0]] + self.dz * lo[0]),
                               float(self.z[indices[-1]] + self.dz * hi[-1])))

    def reconstruct(self, owned, lift, arm):
        if min(owned) <= 1e-14:
            return owned.copy(), 0.
        if not arm.storage:
            return owned.copy(), 0.

        def capacity(v):
            return LENGTH / self.volume_unit * self.section(self.lines(v, lift)).area

        if capacity(owned) == 0.:
            return owned.copy(), 0.
        smallest = min(owned)
        difference = owned - smallest
        available = 2 * smallest
        required = capacity(difference)
        if required >= available:
            raise InfeasibleNeck({"available": float(available), "needed_at_limit": float(required),
                                  "lift": float(lift), "pair_owned": owned.tolist()})
        # The cap radii are smooth in the cube root of the smaller free
        # volume. Solving in that variable avoids subtractive loss at drying.
        def balance(radius):
            free = radius**3
            return 2 * (smallest - free) - capacity(difference + free)

        radius = brentq(balance, 0., np.cbrt(smallest), xtol=5e-15)
        free = radius**3
        led = difference + free
        storage = 2 * (smallest - free)
        if abs(storage - capacity(led)) > 1e-11:
            raise ValueError(("Geometric storage reconstruction did not close", storage, capacity(led),
                              available, required, lift, owned.tolist()))
        return led, storage

    def clearance(self, section, lift):
        if section.width == 0.:
            return float("inf")
        points = self.start + np.array(section.bounds)[:, None] * self.direction
        # Bound the whole extruded connector by an expanded line segment.
        return float(np.min(1. - points @ self.ref.NORMALS.T) - (LENGTH + section.max_gap + lift) / 2)


def geometry_and_state(ref):
    with np.load(PRE / "geometry_1311.npz") as pack:
        geom = ref.Contacts(**{key: pack[key] for key in ref.Contacts.__dataclass_fields__})
    with np.load(HERE / "checkpoint_t16.npz") as pack:
        checkpoint = {key: pack[key] for key in pack.files}
    i, j = checkpoint["pair"]
    edge = np.flatnonzero((geom.i == i) & (geom.j == j))
    if len(edge) != 1:
        raise ValueError("Missing target edge")
    return geom, int(edge[0]), checkpoint


def hydraulic_state(ref, g, slit, arm, state, lift, shell):
    lobe = state[:, 0].copy()
    pair = slit.pair
    lobe[pair], storage = slit.reconstruct(lobe[pair], lift, arm)
    mask = g.apertures(lobe)
    target = bool(mask[slit.edge])
    if not arm.pooling:
        mask[slit.edge] = False
    labels = ref.components(g, mask)
    p = np.maximum(0., ref.pressure(np.bincount(labels, lobe))[labels] + shell)
    if storage > 0. or min(lobe[pair]) > 1e-14:
        section = slit.section(slit.lines(lobe[pair], lift), p[pair])
    else:
        section = Section()
    return lobe, storage, labels, mask, p, section, target


def integrate_flux(ref, geom, slit, arm, state, lobe, labels, pressure, section, active, supply, dt):
    # State owns an extra half-neck on each targeted side. Only the free
    # lobe inventory can supply outgoing flow during this substep.
    v, salt = state.T
    pair = slit.pair
    c = (salt + ref.FILM) / (v + ref.FILM)
    area = geom.areas * active
    bath = .8 * area / max(area.sum(), 1e-15) * (c - 1 - pressure)
    bath = np.maximum(bath, 0.) + np.minimum(bath, 0.) * lobe / (lobe + ref.FILM)
    source = .18 * np.minimum(area / np.median(geom.areas), 1.) * (1. - c + 1.10 * supply)
    dp = pressure[geom.i] - pressure[geom.j]
    up = np.where(dp >= 0., geom.i, geom.j)
    down = np.where(dp >= 0., geom.j, geom.i)
    background = (ref.ARMS["core"].conductance * geom.length / .1 * abs(dp) * active[down]
                  * lobe[up] / (lobe[up] + ref.FILM))
    transfer = arm.mobility * section.conductance * abs(dp[slit.edge])
    # Both sides of a wet neck can accept fluid. Existing donor and bath
    # fluxes share exactly the same positivity limiter.
    donor = up[slit.edge]
    discharge = np.bincount(up, background, minlength=len(v)) + np.maximum(-bath, 0.)
    discharge[donor] += transfer
    fraction = np.minimum(1., lobe / np.maximum(dt * discharge, 1e-30))
    flow = background * fraction[up]
    actual_transfer = transfer * fraction[donor]
    flow[slit.edge] += actual_transfer
    bath = np.maximum(bath, 0.) + np.minimum(bath, 0.) * fraction
    advected = c[up] * flow

    def redistribute(flux, external):
        return external + np.bincount(down, flux, minlength=len(v)) - np.bincount(up, flux, minlength=len(v))

    dv = redistribute(flow, bath)
    dm = redistribute(advected, source)
    raw_lobe = lobe + dt * dv
    if raw_lobe.min() < -1e-13:
        raise ValueError("Negative free chamber volume")
    old = np.bincount(labels, lobe)
    totals = np.bincount(labels, np.maximum(0., raw_lobe))
    shares = np.divide(lobe, old[labels], out=np.ones_like(lobe), where=old[labels] > 0.)
    shares /= np.bincount(labels, shares)[labels]
    vnext = totals[labels] * shares + (v - lobe)
    films = np.bincount(labels) * ref.FILM
    mtotal = np.bincount(labels, salt + dt * dm)
    cnext = (mtotal + films) / (np.bincount(labels, vnext) + films)
    mnext = cnext[labels] * (vnext + ref.FILM) - ref.FILM
    state_next = np.column_stack((vnext, mnext))
    signed = np.copysign(actual_transfer, dp[slit.edge])
    target_budget = dt * np.column_stack((dv[pair], dm[pair]))
    # If a target lobe pools with a third lobe, expose its extra allotment.
    shared = (np.bincount(labels)[labels[pair]] > 1).any()
    pair_resid = (state_next - state)[pair] - target_budget
    if not shared and np.max(abs(pair_resid)) > 2e-12:
        raise ValueError(("Pair balance", pair_resid.tolist()))
    return (state_next, dt * np.array([bath.sum(), source.sum()]), signed,
            float(np.max(abs(pair_resid))) if not shared else 0., bool(shared))


def audit_constant_slit(slit):
    a = np.full_like(slit.z, REF_GAP)
    ans = slit.section(np.vstack((a, a)), (1., 0.))
    exact = .08 * slit.length / REF_WIDTH
    np.testing.assert_allclose([ans.width, ans.area, ans.conductance],
                               [slit.length, REF_GAP * slit.length, exact], rtol=2e-13)
    blocked = slit.section(np.vstack((a, -a)), (1., 0.))
    assert blocked.conductance == blocked.area == 0.
    reverse = slit.section(np.vstack((a, a)), (0., 1.))
    np.testing.assert_allclose(ans.conductance, reverse.conductance, rtol=1e-14)
    assert (1. - 0.) * ans.conductance == -(0. - 1.) * reverse.conductance


def witnessed_geometric_clearance(ref, g, slit, section, lobe, lift):
    free = g.clearance(g.radii(lobe))
    clean = free[slit.pair] - lift / 2
    return min(float(clean.min()), slit.clearance(section, lift)), bool(
        np.any((lobe >= ref.WET) & (free <= 0)))


def longest_streak(flags, dt):
    transitions = np.diff(np.r_[False, flags, False].astype(int))
    lengths = np.flatnonzero(transitions == -1) - np.flatnonzero(transitions == 1)
    return float(dt * max(0, int(lengths.max()) - 1)) if lengths.size else 0.


def trial(key, censor_infeasible=False):
    name, dt, n = key
    ref = earlier()
    g, edge, ck = geometry_and_state(ref)
    slit = Slit(ref, g, edge, n)
    audit_constant_slit(slit)
    arm = ARMS[name]
    pair = slit.pair
    base_arm = ref.ARMS["core"]
    state, stress = ck["state"].copy(), ck["stress"].copy()
    supply, load = ck["supply"], ck["load"]
    init_total = state.sum(axis=0)
    budget, max_error = np.zeros(2), np.zeros(2)
    max_pair_error = 0.
    ownership_error = 0.
    wall = 0.
    net = 0.
    gross = 0.
    a_shape = []
    every = int(round(SAMPLE / dt))
    snapshots = []
    max_crossings = False
    had_indirect_join = False
    auxiliary_edges = set()
    local_pooling_steps = 0
    stored_before = capture_left = capture_right = 0.
    max_port_balance_error = 0.
    wall_factor = -expm1(-dt / WALL_TIME)
    t_stress = -expm1(-dt / .8)
    censor = None
    for step in range(int(round((END - START) / dt)) + 1):
        t = START + step * dt
        if not np.isfinite(state).all() or state[:, 0].min() < -2e-13 or state[:, 1].min() <= -ref.FILM:
            raise ValueError((name, t, "invalid inventories", state.min(axis=0)))
        shell = base_arm.stiffness * max(state[:, 0].sum() - base_arm.slack, 0.)
        try:
            lobe, stored, labels, other_apertures, p, section, old_open = hydraulic_state(ref, g, slit, arm, state, wall, shell)
        except InfeasibleNeck as exc:
            if not censor_infeasible:
                raise
            censor = {"time": t, **exc.args[0]}
            break
        ownership_error = max(ownership_error, abs(lobe.sum() + stored - state[:, 0].sum()))
        enclosure, crossing = witnessed_geometric_clearance(ref, g, slit, section, lobe, wall)
        max_crossings |= crossing or enclosure <= 0.
        adequate = bool(section.width >= WIDTH_GATE and section.area >= AREA_GATE
                        and min(lobe[pair]) >= ref.WET and enclosure >= CLEARANCE_GATE)
        indirect = bool(labels[pair[0]] == labels[pair[1]]) and (not arm.pooling or not old_open)
        had_indirect_join |= indirect
        other_apertures[edge] = False
        auxiliary_edges.update(np.flatnonzero(other_apertures).tolist())
        a_shape.append([t, section.area, section.width, adequate, old_open, enclosure, stored, wall, float(lobe[pair].min())])
        if not arm.pooling and step > 0:
            swept = (stored - stored_before) / 2
            capture_left += previous_transfer * dt + swept
            capture_right += previous_transfer * dt - swept
            # Independent cumulative port areas must fill the measured throat.
            max_port_balance_error = max(max_port_balance_error, abs(capture_left - capture_right - stored))
        if step % every == 0:
            snapshots.append(dict(t=t, width=section.width, area=section.area, gap=section.max_gap,
                                  conductance=arm.mobility * section.conductance if not arm.pooling else None,
                                  pressure=p[pair].tolist(), clearance=enclosure,
                                  pocket_volumes=lobe[pair].tolist(), neck_volume=stored, lift=wall,
                                  all_water=float(state[:, 0].sum()), original_open=old_open, neck_open=adequate,
                                  slit_net=net if not arm.pooling else None,
                                  pair_share=float(state[pair, 0].sum() / state[:, 0].sum())))
        if step == int(round((END - START) / dt)):
            break
        active = (load > 1 - .85 * stress) | (lobe >= ref.WET)
        if arm.pooling:
            state, b = ref.increments(g, base_arm, state, active, supply, labels, dt)
        else:
            state, b, previous_transfer, err, shared = integrate_flux(
                ref, g, slit, arm, state, lobe, labels, p, section, active, supply, dt)
            net += previous_transfer * dt
            gross += abs(previous_transfer) * dt
            local_pooling_steps += int(shared)
            max_pair_error = max(max_pair_error, err)
        budget += b
        wall += wall_factor * (max(0., arm.compliance * section.force) - wall)
        stress += t_stress * (1. - supply - stress)
        stored_before = stored
        max_error = np.maximum(max_error, abs(state.sum(axis=0) - init_total - budget))

    trace = np.asarray(a_shape)
    opened = np.flatnonzero(trace[:, 3])
    times = trace[:, 0]
    old_gate = np.flatnonzero(trace[:, 4])
    sustained = bool(censor is None and np.all(trace[times >= 25., 3]))
    result = dict(arm=name, config=asdict(arm), dt=dt, intervals=n, checkpoints=snapshots,
                  first_open=float(times[opened[0]]) if len(opened) else None,
                  last_open=float(times[opened[-1]]) if len(opened) else None,
                  last_positive_section=float(times[trace[:, 1] > 0][-1]) if np.any(trace[:, 1] > 0) else None,
                  first_original_criterion=float(times[old_gate[0]]) if len(old_gate) else None,
                  last_original_criterion=float(times[old_gate[-1]]) if len(old_gate) else None,
                  open_duration=longest_streak(trace[:, 3].astype(bool), dt), sustained=sustained,
                  max_area=float(trace[:, 1].max()), max_width=float(trace[:, 2].max()),
                  max_wall_lift=float(trace[:, 7].max()), max_neck_storage=float(trace[:, 6].max()),
                  terminal_lobe_min=float(trace[-1, 8]), max_mass_error=max_error.tolist(),
                  lobe_balance_error=max_pair_error if not arm.pooling else None,
                  ownership_error=ownership_error, port_balance_error=max_port_balance_error if not arm.pooling else None,
                  in_port_integral=capture_left if not arm.pooling else None,
                  out_port_integral=capture_right if not arm.pooling else None,
                  slit_net=net if not arm.pooling else None, slit_gross=gross if not arm.pooling else None,
                  crossing=max_crossings, indirect_join=had_indirect_join,
                  censor=censor,
                  auxiliary_edges=sorted(auxiliary_edges), target_shared_steps=local_pooling_steps)
    if max(max_error) > 1e-8 or max_pair_error > 1e-8 or max_port_balance_error > 1e-8:
        raise ValueError((name, "budget did not close", max_error, max_pair_error, max_port_balance_error))
    return result


def compare_original(row):
    pre = json.loads((PRE / "history_1311.json").read_text())["records"]["core:0.02"]
    expected = {round(s["t"], 8): s for s in pre["snapshots"] if 16 - 1e-8 <= s["t"] <= 30 + 1e-8}
    match = [s for s in row["checkpoints"] if round(s["t"], 8) in expected]
    assert len(match) == len(expected) == 29
    for a in match:
        b = expected[round(a["t"], 8)]
        np.testing.assert_allclose(a["all_water"], b["water"], atol=1e-11, rtol=0)
        assert a["original_open"] == bool(b["apertures"])
    assert row["first_original_criterion"] == 16.4


def main():
    ref = earlier()
    if ref.digest(HERE / "protocol.md") != LOCK:
        raise ValueError("Protocol changed")
    cases = [(name, dt, n) for name in NOMINAL for dt, n in LEVELS]
    cases.extend((name, dt, n) for name in ARMS if name not in NOMINAL for dt, n in ((.005, 256), (.0025, 512)))
    rows = []
    output = HERE / "branches"
    output.mkdir(exist_ok=True)
    paths = {key: output / f"{key[0]}-{key[1]:g}-{key[2]}.json" for key in cases}
    with ProcessPoolExecutor(max_workers=4) as pool:
        for key, row in zip(cases, pool.map(trial, cases)):
            paths[key].write_text(json.dumps(row, allow_nan=False, separators=(",", ":")) + "\n")
            print(row["arm"], row["dt"], row["intervals"], row["first_open"], row["last_open"],
                  row["max_area"], row["slit_net"], row["max_wall_lift"], flush=True)
    for key, path in paths.items():
        row = json.loads(path.read_text())
        assert key == (row["arm"], row["dt"], row["intervals"]) and row["config"] == asdict(ARMS[key[0]])
        if key == ("original", .02, 256):
            compare_original(row)
        rows.append({k: v for k, v in row.items() if k != "checkpoints"})
    (HERE / "results.json").write_text(json.dumps(rows, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
