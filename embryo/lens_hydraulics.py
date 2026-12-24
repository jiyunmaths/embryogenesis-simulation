"""Water-only pocket hydraulics with lens-law opening on a contact network.

Every contact carries a seed.  An unopened seed stores no water and sits at the quasi-static
pressure p_i of the intercellular gap:

    K_i (s_i L - p_i) + sum_j G_ij (p_j - p_i) = 0

where L is the pump stall pressure, s_i the pump gate, K_i the membrane conductance of the contact
and G_ij the gap conductance between contacts sharing an edge.  A seed opens when p_i reaches its
opening pressure.  An opened pocket of volume v follows the lens law

    P = theta c v^(-1/3) + ambient(total water),      dv/dt = K (s L - P) + sum_j G_ij (p_j - P)

and closes when it returns to its seed volume.  Units: um, s, Pa.

This is the mechanism of the 6 December nucleation studies (benchmarks/blastocyst_nucleation_race.py
and successors), written for a network that is rebuilt as cells move.
"""
from __future__ import annotations

from dataclasses import dataclass
import hashlib

import numpy as np
from scipy.integrate import solve_ivp
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import splu

MAX_EVENTS = 2000
GAUSS_X = np.array([-np.sqrt(.6), 0., np.sqrt(.6)])
GAUSS_W = np.array([5., 8., 5.])/9.


def cap_coefficient(angle):
    """Lens volume / radius^3 at contact angle ``angle`` (radians)."""
    s = np.tan(angle/2)
    return np.pi*s*(3.+s*s)/3.


def lens_coefficient(tension_pa_um, angle):
    """c in P = c v^(-1/3) (Pa um)."""
    return 2.*tension_pa_um*np.sin(angle)*np.cbrt(cap_coefficient(angle))


def contact_kinds(pairs, rim):
    """0 inner-inner, 1 outer-inner, 2 outer-outer.  A cell is outer if it is on any rim contact."""
    outer = {c for pair, r in zip(pairs, rim) if r for c in pair}
    return np.array([sum(c in outer for c in pair) for pair in pairs], dtype=int)


def pump_gate(name, kinds, supply=None, seal_factor=1.):
    if name == "polar":
        return .5*kinds
    if name == "uniform":
        return np.ones(len(kinds))
    if name == "supply":
        return float(seal_factor)*np.asarray(supply, float)
    raise ValueError(f"Unknown pump gate {name!r}")


def seed_deviate(key, pair):
    """A standard normal deviate fixed by (key, pair), so a contact keeps its seed as the graph changes."""
    text = f"{key}|{pair[0]}|{pair[1]}".encode()
    return float(np.random.default_rng(int.from_bytes(hashlib.sha256(text).digest()[:8], "little")).standard_normal())


def sphere_coefficient(tension_pa_um):
    """Pressure of a sphere of volume v at wall tension gamma is this coefficient times v^(-1/3)."""
    return 2.*tension_pa_um*np.cbrt(4.*np.pi/3.)


def rounding(volume, birth, ratio, power=1.):
    """Factor on the lens pressure coefficient of a pocket body.

    One at the promotion volume ``birth`` (and below), rising to ``ratio`` (sphere over lens) as the body
    grows: 1 + (ratio - 1) * (1 - (birth / volume)^power).  Nodes with ``birth`` zero are lenses (factor one).
    """
    volume, birth = np.asarray(volume, float), np.asarray(birth, float)
    grown = np.clip(1.-(birth/np.maximum(volume, 1e-300))**power, 0., 1.)
    return np.where(birth > 0., 1.+(ratio-1.)*grown, 1.)


@dataclass
class LensNetwork:
    k: np.ndarray          # membrane conductance per contact, um^3 s^-1 Pa^-1
    lap: object            # symmetric gap conductance matrix (csr), um^3 s^-1 Pa^-1
    source: np.ndarray     # pump gate per contact
    theta: np.ndarray      # tension factor per contact
    opening: np.ndarray    # opening pressure per contact, Pa
    seed: np.ndarray       # seed volume per contact, um^3
    c: float               # lens coefficient, Pa um
    birth: object = None   # per node: volume (um^3) at which a pocket body was promoted; 0 for a lens
    round_ratio: float = 1.    # sphere coefficient / lens coefficient
    round_power: float = 1.

    @classmethod
    def build(cls, area_um2, xyz_um, edge, length_um, source, theta, *, lp, gap_um, viscosity, tension_pa_um,
              angle, seed_radius_um, seed_scale=None, barrier=None):
        n = len(area_um2)
        scale = np.ones(n) if seed_scale is None else np.asarray(seed_scale, float)
        factor = np.ones(n) if barrier is None else np.asarray(barrier, float)
        edge = np.asarray(edge, int).reshape(-1, 2)
        a, b = edge.T
        dist = np.linalg.norm(xyz_um[a]-xyz_um[b], axis=1)
        g = gap_um**3*np.asarray(length_um, float)/(12.*viscosity*dist)
        lap = coo_matrix((np.r_[g, g], (np.r_[a, b], np.r_[b, a])), shape=(n, n)).tocsr()
        c = lens_coefficient(tension_pa_um, angle)
        radius = seed_radius_um*scale
        seed = cap_coefficient(angle)*radius**3
        return cls(lp*np.asarray(area_um2, float), lap, np.asarray(source, float), np.asarray(theta, float),
                   factor*theta*c/np.cbrt(seed), seed, c)


class LensHydraulics:
    """Advance pocket volumes on one fixed network over a time interval."""

    def __init__(self, net, level, ambient=None, rtol=1e-8, capacity=None):
        self.net, self.level, self.rtol = net, level, rtol
        # ``capacity(t)``: the most water (um^3/s) the opened pockets together can gain, set by ion supply.
        # None (the default) leaves the law as it was.  When set, the pump level is lowered at every contact
        # by a common factor so that the pockets' total gain does not exceed it (see drive()).
        self.capacity = capacity
        self.capped = 0.                       # largest fraction by which the pump level was cut
        self.ambient = ambient or (lambda total: 0.)
        self.n = len(net.k)
        self.degree = np.asarray(net.lap.sum(axis=1)).ravel()
        self.full = (diags(net.k+self.degree)-net.lap).tocsr()
        self.events = []                       # (t, 'open' | 'close', contact)
        self.seed_max = float(np.max(net.seed[np.isfinite(net.opening)], initial=0.))
        # Water ledger (um^3), kept apart from the volume update: membrane flux integrated by quadrature
        # on the solver's interpolant, and the seed water that appears at opening and vanishes at closure.
        self.ledger = dict(influx=0., efflux=0., seed_filled=0., closed_removed=0., exchange_residual=0.)

    def prepare(self):
        self.u, self.o = np.flatnonzero(~self.opened), np.flatnonzero(self.opened)
        self.lu = splu(self.full[self.u][:, self.u].tocsc()) if len(self.u) else None
        lap = self.net.lap
        self.l_uo, self.l_ou, self.l_oo = lap[self.u][:, self.o], lap[self.o][:, self.u], lap[self.o][:, self.o]

    def pocket_pressure(self, logv):
        net = self.net
        local = net.theta[self.o]*net.c*np.exp(-logv/3.)
        if net.birth is not None:
            local = local*rounding(np.exp(logv), net.birth[self.o], net.round_ratio, net.round_power)
        return local+self.ambient(float(np.exp(logv).sum()))

    def raw_flow(self, level, po):
        """dv/dt of every opened pocket and the seed pressures at pump level ``level`` and pocket pressures ``po``."""
        net = self.net
        if len(self.u):
            rhs = net.k[self.u]*net.source[self.u]*level
            pu = self.lu.solve(rhs+self.l_uo@po if len(self.o) else rhs)
        else:
            pu = np.zeros(0)
        dv = net.k[self.o]*(net.source[self.o]*level-po)-self.degree[self.o]*po
        dv = dv+self.l_oo@po+(self.l_ou@pu if len(self.u) else 0.)
        return dv, pu

    def drive(self, t, po):
        """Pump level acting at time t.  With a supply limit, the level is lowered just enough that the opened
        pockets together gain no more than ``capacity(t)``; the gain is linear in the level, so this is exact."""
        level = self.level(t)
        if self.capacity is None or not len(self.o):
            return level
        full = float(self.raw_flow(level, po)[0].sum())
        limit = float(self.capacity(t))
        if full <= limit:
            return level
        none = float(self.raw_flow(0., po)[0].sum())
        share = min(max((limit-none)/(full-none), 0.), 1.)
        self.capped = max(self.capped, 1.-share)
        return share*level

    def flow(self, t, logv):
        """dv/dt of every opened pocket, the seed pressures and the pocket pressures."""
        po = self.pocket_pressure(logv)
        dv, pu = self.raw_flow(self.drive(t, po), po)
        return dv, pu, po

    def membrane(self, t, logv):
        """Water crossing the membranes of every contact (um^3/s), opened or not, and the pockets' net gain."""
        net = self.net
        dv, pu, po = self.flow(t, logv)
        level = self.drive(t, po)
        m = np.r_[net.k[self.o]*(net.source[self.o]*level-po), net.k[self.u]*(net.source[self.u]*level-pu)]
        return m, float(dv.sum())

    def tally(self, sol):
        """Three-point Gauss quadrature of the membrane flux over each solver step."""
        for a, b in zip(sol.t[:-1], sol.t[1:]):
            for x, w in zip(GAUSS_X, GAUSS_W):
                time = .5*(a+b)+.5*(b-a)*x
                m, gain = self.membrane(time, sol.sol(time))
                self.ledger["influx"] += .5*(b-a)*w*float(m[m > 0.].sum())
                self.ledger["efflux"] += .5*(b-a)*w*float(m[m < 0.].sum())
                self.ledger["exchange_residual"] = max(self.ledger["exchange_residual"],
                                                       abs(gain-float(m.sum()))/max(float(np.abs(m).sum()), 1e-300))

    def margin(self, pu, total):
        # The ambient pressure is taken with the candidate's seed already counted.  Otherwise an ambient
        # term that rises with total volume lets a seed open, sit a hair above the gap pressure, drain
        # and close, over and over (seen with the shell envelope law: 824 open-close cycles on one contact).
        return pu-self.net.opening[self.u]-self.ambient(total+self.seed_max)

    def open_ready(self, t):
        while len(self.u):
            logv = self.logv[self.o]
            _, pu, _ = self.flow(t, logv)
            m = self.margin(pu, float(np.exp(logv).sum()))
            j = int(np.argmax(m))
            if not np.isfinite(m[j]) or m[j] < -1e-9*self.net.opening[self.u[j]]:
                break
            i = self.u[j]
            self.opened[i] = True
            self.logv[i] = np.log(self.net.seed[i])
            self.ledger["seed_filled"] += float(self.net.seed[i])
            self.events.append((float(t), "open", int(i)))
            self.prepare()

    def advance(self, volume, t0, t1, breaks=()):
        """Volumes (um^3, zero = unopened) from t0 to t1 (s).  ``breaks`` are times where ``level`` kinks."""
        volume = np.asarray(volume, float)
        self.opened = volume > 0.
        self.logv = np.log(np.where(self.opened, volume, self.net.seed))
        self.prepare()
        stops = sorted({float(x) for x in breaks if t0 < x < t1} | {float(t1)})
        t, status = float(t0), "completed"
        while t < t1:
            self.open_ready(t)
            if len(self.events) > MAX_EVENTS:
                status = "event limit"
                break
            stop = next(x for x in stops if x > t)
            if not len(self.o):
                # Nothing open: seed pressures are linear in the level, so step to the next stop and
                # locate a first opening inside the step by bisection on the (monotonic) level.
                if self.margin(self.flow(stop, np.zeros(0))[1], 0.).max(initial=-1.) < 0.:
                    t = stop
                    continue
                low, high = t, stop
                for _ in range(200):
                    mid = .5*(low+high)
                    if self.margin(self.flow(mid, np.zeros(0))[1], 0.).max() < 0.:
                        low = mid
                    else:
                        high = mid
                    if high-low <= 1e-12*max(1., abs(high)):
                        break
                t = high
                continue
            o = self.o.copy()
            floor = np.log(self.net.seed[o])

            def rhs(time, y):
                return self.flow(time, y)[0]/np.exp(y)

            def opening(time, y):
                pu = self.flow(time, y)[1]
                return float(self.margin(pu, float(np.exp(y).sum())).max()) if len(pu) else -1.
            opening.terminal, opening.direction = True, 1.

            def closing(time, y):
                return float((y-floor).min())+1e-9
            closing.terminal, closing.direction = True, -1.

            sol = solve_ivp(rhs, (t, stop), self.logv[o], method="BDF", rtol=self.rtol, atol=1e-9,
                            events=(opening, closing), dense_output=True)
            if sol.status < 0:
                status = "integrator failed"
                break
            self.tally(sol)
            t = float(sol.t[-1])
            self.logv[o] = sol.y[:, -1]
            if sol.status == 1 and len(sol.t_events[1]):
                i = o[int(np.argmin(self.logv[o]-floor))]
                self.opened[i] = False
                self.ledger["closed_removed"] += float(np.exp(self.logv[i]))
                self.events.append((t, "close", int(i)))
                self.prepare()
        return np.where(self.opened, np.exp(self.logv), 0.), status
