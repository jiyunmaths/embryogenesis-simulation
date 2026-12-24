"""Pocket bodies: a pocket that outlives and outgrows its contact.

In the lens model (embryo/lens_hydraulics.py) a pocket is a volume on one cell-cell contact.  Here a lens
whose radius reaches ``body_fraction`` of its contact's radius, or whose contact is lost as cells move, is
promoted to a *body*: an extra compartment of the power diagram that represents the cells.  A body has its
own site and a volume equal to its water, touches any number of cells, is carried with the tissue, and
merges with another body when they share a face.

Hydraulics: a body is one always-open node of the gap network.  It exchanges water across each face with a
cell (half the contact permeability per membrane, pumped according to that cell) and is linked through
the gap to every cell-cell contact that meets one of its faces along an edge.  Its pressure follows the
same law in volume as a lens, plus the envelope term.

Mechanics: body-cell faces carry the reference lumen tension; a relaxation step that would put a body on
the embryo surface is rejected.

Design and limits: docs/pocket_body_design_DRAFT.md.  With no body present every method defers to the lens
model, so a run in which nothing is promoted is identical to the lens model.
"""
from __future__ import annotations

from math import expm1
from types import SimpleNamespace

import numpy as np
from scipy.sparse import coo_matrix
from scipy.spatial.distance import cdist

from embryo import lens_hydraulics as lens
from embryo import live_cavity as lc

ref = lc.ref
R0, VUNIT = lc.R0, lc.VUNIT_FRACTION
PER_COMPARTMENT = ("volumes", "targets", "walls", "weights", "vol_ctrs")
PER_PAIR = ("areas", "side")
PER_LIST = ("near_o", "near_e", "hints")


def body_name(k):
    return f"B{k:05d}"


def is_body(name):
    return name.startswith("B")


def cell_view(fit, n):
    """The cells' part of a geometry fit that also holds bodies."""
    out = dict(fit)
    for key in PER_COMPARTMENT:
        out[key] = fit[key][:n]
    for key in PER_PAIR:
        out[key] = fit[key][:n, :n]
    for key in PER_LIST:
        out[key] = fit[key][:n]
    return out


def relax_enclosed(sites, geom, shares, normals, offsets, tensions, wall, n_cells, step_dt, enclosed=True):
    """One guarded descent step (the reference rule) that rejects a body touching the embryo surface."""
    e0 = ref.interfacial_energy(geom, tensions, wall)
    grad = ref.adjoint_site_gradient(sites, geom, normals, tensions, wall)
    if float(np.sum(grad*grad)) == 0.:
        return sites, geom, 0
    rejected = 0
    for k in range(16):
        candidate = sites-step_dt*(.5**k)*grad
        new = ref.constrain_compartments(candidate, shares, np.zeros(3), normals, offsets, geom["weights"], tol=1e-9)
        if new is None:
            continue
        if enclosed and np.any(new["walls"][n_cells:] > 0.):
            rejected += 1
            continue
        if ref.interfacial_energy(new, tensions, wall) <= e0+1e-12:
            return candidate, new, rejected
    return sites, geom, rejected


class RoutedNetwork(lc.AmountRegulatoryNetwork):
    """The amount network with each cell's secretion, ligand reading and uptake split between extracellular sites.

    ``route`` has one row per site and one column per cell; column c gives the shares of cell c's secretion.
    ``sense`` has one row per cell and one column per site; row c gives the weights with which cell c reads the
    sites' concentrations.  ``take`` has the same shape and gives where cell c's uptake acts.  Shares sum to
    one, so total secretion and each cell's uptake capacity are those of the parent class.
    """

    def with_route(self, route, sense=None, take=None):
        own = np.eye(self.m)[self.sites]
        route = np.asarray(route, float)
        sense = own if sense is None else np.asarray(sense, float)
        take = own if take is None else np.asarray(take, float)
        if route.shape != (self.m, self.n) or np.any(route < 0.) or not np.allclose(route.sum(axis=0), 1., atol=1e-12):
            raise ValueError("Secretion routes must be nonnegative with columns summing to one")
        for x in (sense, take):
            if x.shape != (self.n, self.m) or np.any(x < 0.) or not np.allclose(x.sum(axis=1), 1., atol=1e-12):
                raise ValueError("Reading and uptake weights must be nonnegative with rows summing to one")
        self.route, self.sense = route, sense
        self.receptor = take                       # the parent class places uptake through this matrix
        return self

    gain, offset = 1., 0.                          # the genes read gain * (weighted level) + offset

    def reading(self, F):
        return self.gain*(self.sense@F)+self.offset

    def signal_terms(self, N, Q):
        terms = super().signal_terms(N, Q)
        terms["secretion"] = self.route@(self.secretion*np.asarray(N, float))/self.parameters["tau_f"]
        return terms

    def rhs(self, amounts):
        y = self.concentrations(amounts)
        n = self.n
        N, G, F = y[:n], y[n:2*n], y[2*n:]
        genes = self.kinetics.rhs(np.r_[N, G, self.reading(F)])[:2*n]
        terms = self.signal_terms(N, np.asarray(amounts)[2*n:])
        return np.r_[self.gene_rate_scale*np.tile(self.volumes, 2)*genes,
                     terms["secretion"]-terms["bulk_loss"]-terms["uptake_loss"]+terms["exchange"]]

    def jacobian(self, amounts):
        y = self.concentrations(amounts)
        n, tau = self.n, self.parameters["tau_f"]
        local = self.kinetics.jacobian(np.r_[y[:2*n], self.reading(y[2*n:])])
        v = np.tile(self.volumes, 2)
        loss = self.capacities*self.bulk_decay+self.receptor.T@self.uptake
        s = self.gene_rate_scale
        return np.block([
            [s*v[:, None]*local[:2*n, :2*n]/v[None, :], s*v[:, None]*(local[:2*n, 2*n:]@(np.reshape(self.gain, (-1, 1))*self.sense))/self.capacities[None, :]],
            [self.route*(self.secretion/self.volumes)[None, :]/tau, np.zeros((self.m, n)),
             -(np.diag(loss)+self.length_squared*self.laplacian)/self.capacities[None, :]/tau]])


class BodyCavity(lc.LiveCavity):
    """The live lens model with pocket bodies."""

    def __init__(self, params=None):
        super().__init__(params)
        p = self.p
        if not self.is_lens or p.body_fraction is None:
            raise ValueError("BodyCavity needs LiveCavityParams.lens(body_fraction=...)")
        self.body_sites = np.zeros((0, 3))
        self.body_water = np.zeros(0)          # model water units
        self.body_birth = np.zeros(0)          # water at promotion
        self.body_ligand = np.zeros(0)         # ligand amount in each body ("compartment" rule)
        self.pending_ligand = 0.               # ligand of a closed body, returned to the cells at the next step
        self.body_coupling = None              # cell-to-body ligand conductances, set in signal()
        self.ligand_trace = []
        self.raw_trace = []                       # per step: the ligand level of each cell's surroundings (kept off the result)
        self.commit_trace = []
        if p.cavity_ligand not in ("capacity", "compartment"):
            raise ValueError("cavity_ligand must be 'capacity' or 'compartment'")
        self.compartment = p.cavity_ligand == "compartment"
        self.body_ids = []
        self.next_body = 0
        self.full_fit = None                   # geometry of cells and bodies, when bodies exist
        self.cell_vols = None
        self.cell_rho = None
        self.dry = None
        self.body_log = []
        self.body_trace = []
        self.rejected_steps = 0
        self.surface_nudges = 0
        if p.body_pressure_law not in ("blend", "lens"):
            raise ValueError("body_pressure_law must be 'blend' or 'lens'")
        self.round_ratio = float(lens.sphere_coefficient(self.tension)
                                 / lens.lens_coefficient(self.tension, np.deg2rad(p.cap_angle_deg)))
        self.surface_area_max = 0.
        self.failed_promotions = 0
        self.divisions_with_bodies = 0

    # -- small helpers ---------------------------------------------------------------------
    @property
    def nb(self):
        return len(self.body_water)

    def names(self, addresses):
        return list(addresses)+[body_name(k) for k in self.body_ids]

    def shares(self, vols, lens_water):
        """Volume shares: cells take the dry volume and the lens water, each body its own water."""
        return np.r_[vols/vols.sum()*(1.+VUNIT*lens_water), VUNIT*self.body_water]

    def solve_all(self, sites, lens_water, bounds, guess=None):
        normals, offsets = bounds
        shares = self.shares(self.cell_vols, lens_water)
        allsites = np.vstack((sites, self.body_sites))
        out = None
        if guess is not None:
            out = ref.constrain_compartments(allsites, shares, np.zeros(3), normals, offsets, guess, tol=1e-9)
        if out is None:
            out = ref.constrain_compartments(allsites, shares, np.zeros(3), normals, offsets, tol=1e-9)
        return out

    def lens_pressure(self, water, rho):
        """As the lens model, with the bodies' water counted in the envelope term."""
        p = self.p
        tension = 1. if rho is None else 1.+p.identity_tension*rho
        opened = water > 0.
        local = tension*self.laplace*np.where(opened, np.maximum(water, 1e-300), 1.)**(-1./3.)
        return np.where(opened, local, 0.)+self.ambient_pa((float(water.sum())+float(self.body_water.sum()))*self.water)

    def body_pressure(self):
        theta = 1.+self.p.identity_tension*self.body_theta_rho() if self.nb else np.zeros(0)
        local = theta*self.laplace*self.body_water**(-1./3.)
        if self.p.body_pressure_law == "blend":
            local = local*lens.rounding(self.body_water, self.body_birth, self.round_ratio, self.p.body_blend_power)
        return local+self.ambient_pa(self.total_um3)

    def placement(self, b, n, um):
        """Where a body sits: thickness of tissue between it and the surface on its near and far side,
        and whether the inner cells lie on the far side (cosine of the angle between the body's and the
        inner cells' mean position; -1 is opposite)."""
        fit = self.full_fit
        centre = fit["vol_ctrs"][n+b]
        d, r_env = float(np.linalg.norm(centre)), float(fit["r_env"])
        radius = float(np.cbrt(3.*fit["volumes"][n+b]/(4.*np.pi)))
        inner = fit["walls"][:n] <= 1e-7
        cos = None
        if inner.any() and d > 0.:
            mean = fit["vol_ctrs"][:n][inner].mean(axis=0)
            if np.linalg.norm(mean) > 0.:
                cos = float(mean@centre/(np.linalg.norm(mean)*d))
        return dict(radius_um=radius*um, near_um=(r_env-d-radius)*um, far_um=(r_env+d-radius)*um,
                    embryo_radius_um=r_env*um, inner_total=int(inner.sum()), inner_side_cos=cos)

    def record(self, t, event, **fields):
        self.body_log.append(dict(t=float(t), event=event, **fields))

    # -- hooks -------------------------------------------------------------------------------
    def contact_contrast(self, rho, graph):
        self.cell_rho = rho
        if not self.nb:
            return super().contact_contrast(rho, graph)
        extra = max(int(graph.cells.max())+1-len(rho), self.nb)      # a graph may still name a closed body
        return np.r_[rho, np.zeros(extra)][graph.cells].mean(axis=1)

    def signal(self, sites, fit, vols, graph, unit, fluids):
        if not self.nb:
            if self.compartment:                       # lens water holds no ligand under the compartment rule
                return lc.signal_network(sites, fit, vols, None, unit, None)
            return super().signal(sites, fit, vols, graph, unit, fluids)
        g, capacity = lc.signal_network(sites, fit, vols, None, unit, None)
        n = len(vols)
        if self.compartment:
            # A body is a ligand site of its own, coupled to each facing cell like a cell-cell contact.
            d = cdist(sites, self.body_sites)
            faces = self.full_fit["areas"][:n, n:]
            self.body_coupling = self.p.cavity_exchange*ref.G_SCALE*faces*R0/d
            # Share of each cell's secretion that enters each body: cavity_secretion times the fraction of the
            # cell's surface on that body, scaled down where the shares of one cell would exceed one.
            surface = self.full_fit["areas"][:n].sum(axis=1)+self.full_fit["walls"][:n]
            share = self.p.cavity_secretion*faces/surface[:, None]
            self.body_share = share/np.maximum(share.sum(axis=1), 1.)[:, None]
            read = self.p.cavity_sensing*faces/surface[:, None]
            self.body_read = read/np.maximum(read.sum(axis=1), 1.)[:, None]
            self.ligand_unit = unit
            return g, capacity
        cc = self.cell_contacts(graph)
        extra = np.bincount(graph.cells[cc].ravel(), np.repeat(.5*unit*fluids[cc, 0], 2), minlength=n)
        for b, (faces, cells) in enumerate(self.body_faces(graph, n)):
            if len(faces):
                extra += np.bincount(cells, unit*self.body_water[b]*graph.areas[faces]/graph.areas[faces].sum(), minlength=n)
        return g, capacity+self.p.cavity_ligand_capacity*extra

    def grn_step(self, vols, rates, g, capacity, amounts, reaction, t, dt, clock):
        n, nb = len(vols), self.nb
        treat = self.treatment(t)
        if treat is not None and not self.compartment:
            raise ValueError("signal_treatment needs the compartment rule")
        if treat is not None and self.p.signal_treatment_cells:      # only these cells and their descendants
            hit = np.array([a.startswith(tuple(self.p.signal_treatment_cells)) for a in self.grn_addresses])
            treat = np.where(hit, treat[0], 1.), np.where(hit, treat[1], 0.)
        if self.p.signal_replay:
            table = self.__dict__.setdefault("_replay", {(a, round(when, 6)): v for a, when, v in self.p.signal_replay})
            given = [table.get((a, round(t+dt, 6))) for a in self.grn_addresses]
            if any(v is not None for v in given):
                hit = np.array([v is not None for v in given])
                gain, offset = treat or (1., 0.)
                treat = (np.where(hit, 0., gain), np.where(hit, np.array([0. if v is None else v for v in given]), offset))
        memory = lock = None
        if self.p.commit_strength or self.p.commit_lock_nanog:
            if not self.compartment:
                raise ValueError("commitment memory needs the compartment rule")
            keep = 1.-self.p.commit_dilution          # share of a mother's memory each daughter starts with
            carried = lambda held: np.array([held[a] if a in held else keep*held.get(a[:-1], 0.) for a in self.grn_addresses])
            memory = carried(getattr(self, "commit", {}))
            gain, offset = treat or (1., 0.)
            if self.p.commit_lock_nanog:
                lock = carried(getattr(self, "commit_nanog", {}))
                gain, offset = gain*(1.-lock), offset*(1.-lock)
            treat = gain, offset+self.p.commit_strength*memory
        if not self.compartment or (not nb and self.pending_ligand == 0. and treat is None):
            return super().grn_step(vols, rates, g, capacity, amounts, reaction, t, dt, clock)
        plain = lc.kinetics(vols, rates, g, capacity, **self.grn_options)
        if self.pending_ligand:
            amounts = amounts.copy()
            amounts[:, 2] += self.pending_ligand*capacity/capacity.sum()
            self.pending_ligand = 0.
        if not nb and treat is None:
            return super().grn_step(vols, rates, g, capacity, amounts, reaction, t, dt, clock)
        cfg = lc.CFG
        if nb:
            room = self.ligand_unit*self.body_water
            coupling = np.block([[g, self.body_coupling], [self.body_coupling.T, np.zeros((nb, nb))]])
            share, look = self.body_share, self.body_read
        else:                                          # a treated step before any body exists
            room, coupling = np.zeros(0), g
            share = look = np.zeros((n, 0))
        decay = np.r_[np.broadcast_to(self.grn_options.get("decay", cfg["theta"]), n),
                      np.full(nb, cfg["theta"]*self.p.cavity_ligand_decay)]
        net = RoutedNetwork(vols, np.r_[capacity, room], coupling, np.arange(n), rates[:, 0], rates[:, 1],
                            decay, cfg["length_squared"], alpha=cfg["alpha"], K=cfg["K"],
                            tau_g=self.grn_options.get("tau_g", cfg["tau_g"]), tau_f=cfg["tau_f"],
                            gene_rate_scale=self.grn_options.get("gene_rate_scale", 1.))
        sense = np.hstack((np.diag(1.-look.sum(axis=1)), look))
        net.with_route(np.vstack((np.diag(1.-share.sum(axis=1)), share.T)), sense,
                       sense if self.p.cavity_uptake else None)
        if treat is not None:
            net.gain, net.offset = treat
        packed = np.r_[amounts[:, 0], amounts[:, 1], amounts[:, 2], self.body_ligand, reaction]
        _, trajectory = ref.integrate_grn_interval(net, packed, t, dt, None, clock)
        end = trajectory[:, -1]
        self.body_ligand = end[3*n:3*n+nb].copy()
        if memory is not None:
            times = self.p.commit_time
            if self.p.commit_spread:
                times = times*np.exp(self.p.commit_spread*np.array([self.commit_deviate(a) for a in self.grn_addresses]))
            rate = 1.-np.exp(-dt/times)
            drive = (end[n:2*n]/vols)**4
            memory = memory+rate*(drive/(self.p.commit_threshold**4+drive)-memory)
            self.commit = dict(zip(self.grn_addresses, memory.tolist()))
            row = dict(t=float(t+dt), memory=memory.tolist())
            if lock is not None:
                drive = (end[:n]/vols/self.p.commit_lock_nanog)**8
                lock = lock+rate*(drive/(1.+drive)-lock)
                self.commit_nanog = dict(zip(self.grn_addresses, lock.tolist()))
                row["nanog"] = lock.tolist()
            self.commit_trace.append(row)
        read = net.reading(end[2*n:3*n+nb]/np.r_[capacity, room])  # the ligand level each cell reads
        self.raw_trace.append(dict(t=float(t+dt), addresses=list(self.grn_addresses),
                                   raw=(net.sense@(end[2*n:3*n+nb]/np.r_[capacity, room])).tolist()))
        self.ligand_trace.append(dict(t=float(t+dt), read=read.tolist(),
                                      bodies=[dict(id=k, ligand=float(q), concentration=float(q/r))
                                              for k, q, r in zip(self.body_ids, self.body_ligand, room)]))
        return plain, end[:3*n].reshape(3, n).T, end[-3:], float(self.body_ligand.sum())

    def commit_deviate(self, address):
        """The standard normal deviate that sets one cell's memory time (fixed by history seed and address)."""
        cache = self.__dict__.setdefault("_commit_deviates", {})
        if address not in cache:
            cache[address] = lens.seed_deviate(f"commit|{self.p.seed}", (address, ""))
        return cache[address]

    def treatment(self, t):
        """(gain, offset) of the signal treatment acting on a step that starts at ``t``, or None."""
        for start, stop, gain, offset in self.p.signal_treatment:
            if start-1e-9 <= t < stop-1e-9:
                return float(gain), float(offset)
        return None

    def cell_contacts(self, graph):
        return np.array([not is_body(a) and not is_body(b) for a, b in graph.pairs])

    def body_faces(self, graph, n):
        """For each body: indices of its faces with cells in the graph, and those cells."""
        out = []
        for b in range(self.nb):
            hit = (graph.cells == n+b).any(axis=1) & (graph.cells < n).any(axis=1)
            faces = np.flatnonzero(hit)
            out.append((faces, graph.cells[faces].min(axis=1)))
        return out

    # -- mechanics ---------------------------------------------------------------------------
    def move(self, sites, volume, fit, current_affine, strain, contact, fluid, rho, pol, dt, dry_volume):
        self.cell_vols, self.dry, self.cell_rho = volume, dry_volume, rho
        if not self.nb:
            if contact is not None and len(contact.cells) and int(contact.cells.max()) >= len(sites):
                # the last body closed in the water step: until the regraph, the graph still names it
                cc = self.cell_contacts(contact)
                contact = SimpleNamespace(cells=contact.cells[cc], normals=contact.normals[cc],
                                          pairs=[pr for pr, flag in zip(contact.pairs, cc) if flag])
                fluid = fluid[cc]
            return super().move(sites, volume, fit, current_affine, strain, contact, fluid, rho, pol, dt, dry_volume)
        n = len(sites)
        moment = np.zeros((3, 3))
        force = np.zeros_like(sites)
        cc = self.cell_contacts(contact)
        w = np.where(cc, fluid[:, 0], 0.)
        if w.sum() > 0.:
            traction = w*self.driver(contact, w, self.cached_free, self.contact_contrast(rho, contact))
            traction = np.where(w > 0., traction, 0.)
            moment = np.einsum("i,ij,ik->jk", traction, contact.normals, contact.normals)
            moment -= lc.EYE*np.trace(moment)/3
            moment /= max(float(traction.sum()), .8)
            push = traction[:, None]*contact.normals
            np.add.at(force, contact.cells[cc, 0], -push[cc])
            np.add.at(force, contact.cells[cc, 1], push[cc])
        strain += -expm1(-dt/lc.DONOR_RELAX)*(.09*moment-strain)
        lens_water = float(fluid[:, 0].sum())
        total = lens_water+float(self.body_water.sum())
        normals, offsets, affine = lc.envelope(strain, total)
        carry = np.linalg.solve(current_affine, affine)
        new_sites = sites@carry
        self.body_sites = self.body_sites@carry
        new_sites += dt*.06*R0*force/max(.8, float(np.sum(np.linalg.norm(force, axis=1))))
        guess = self.full_fit["weights"]*(np.linalg.det(affine)/np.linalg.det(current_affine))**(2/3)
        gm = self.solve_all(new_sites, lens_water, (normals, offsets), guess)
        if gm is None:
            raise ValueError(("Constrained power-cell fit with bodies failed", self.lens_age))
        # Carrying sites with the tissue can leave a body on the embryo surface, where the guarded
        # relaxation would then reject every step.  Move such a body towards the centre first.
        for _ in range(30 if self.p.body_enclosed else 0):
            exposed = gm["walls"][n:] > 0.
            if not exposed.any():
                break
            self.body_sites[exposed] *= .97
            self.surface_nudges += 1
            gm = self.solve_all(new_sites, lens_water, (normals, offsets), gm["weights"])
            if gm is None:
                raise ValueError(("Constrained power-cell fit with bodies failed", self.lens_age))
        tensions = np.full((n+self.nb, n+self.nb), ref.GAMMA_CAV0)
        tensions[:n, :n] = ref.GAMMA_CC0*(1.+.25*(rho[:, None]+rho[None, :])/2)
        p = self.p
        if p.body_inner_cohesion != 1. or p.body_outer_face != 1.:
            outer = gm["walls"][:n] > 1e-7
            inner = np.flatnonzero(~outer)
            tensions[np.ix_(inner, inner)] *= p.body_inner_cohesion
            cols = np.flatnonzero(outer)
            tensions[n:, cols] *= p.body_outer_face
            tensions[cols, n:] *= p.body_outer_face
        np.fill_diagonal(tensions, 0.)
        wall = np.r_[ref.WALL_CELL*(1.+.15*pol), np.full(self.nb, ref.WALL_CAV_SUBMURAL)]
        allsites = np.vstack((new_sites, self.body_sites))
        allsites, gm, rejected = relax_enclosed(allsites, gm, self.shares(volume, lens_water), normals, offsets,
                                                tensions, wall, n, .10*dt, self.p.body_enclosed)
        self.rejected_steps += rejected
        self.surface_area_max = max(self.surface_area_max, float(gm["walls"][n:].max()))
        err = abs(gm["v_env"]-dry_volume*(1+VUNIT*total))/dry_volume
        if err > 1e-9:
            raise ValueError(("Envelope and water volume inconsistency", err))
        self.body_sites, self.full_fit = allsites[n:].copy(), gm
        self.bounds = (normals, offsets)
        return allsites[:n], cell_view(gm, n), (normals, offsets), affine

    def divide(self, plan, addresses, batch, sites, vols, amounts, rates, pol, fit, normals, offsets, fluids):
        """Cell division with bodies present: the dividing cells are cut within the geometry that holds the
        bodies, and the refit keeps every body at its water volume."""
        if not self.nb:
            return super().divide(plan, addresses, batch, sites, vols, amounts, rates, pol, fit, normals, offsets, fluids)
        n, nb = len(addresses), self.nb
        old = self.full_fit
        out = lc.split(plan, addresses, batch, np.vstack((sites, self.body_sites)), vols, amounts, rates, pol,
                       old, normals, offsets, self.p.cue)
        new_addresses, placed, new_vols, new_amounts, new_rates, new_pol = out
        new_sites = np.vstack((placed[:n], placed[n+nb:]))          # split appends the newborn cells last
        mothers = [addresses.index(a) for a in batch]
        guess = np.r_[old["weights"][:n], old["weights"][mothers], old["weights"][n:]]
        self.cell_vols = new_vols
        lens_water = float(fluids[:, 0].sum()) if fluids is not None else 0.
        bounds = (normals, offsets)
        gm = self.solve_all(new_sites, lens_water, bounds, guess)
        if gm is None:
            raise ValueError(("Constrained power-cell fit after a division with bodies failed", self.lens_age))
        m = len(new_addresses)
        for _ in range(30 if self.p.body_enclosed else 0):          # as in move(): keep bodies off the surface
            exposed = gm["walls"][m:] > 0.
            if not exposed.any():
                break
            self.body_sites[exposed] *= .97
            self.surface_nudges += 1
            gm = self.solve_all(new_sites, lens_water, bounds, gm["weights"])
            if gm is None:
                raise ValueError(("Constrained power-cell fit after a division with bodies failed", self.lens_age))
        self.full_fit = gm
        self.divisions_with_bodies += 1
        self.record(self.lens_age, "division", cells=m, bodies=nb)
        return new_addresses, new_sites, new_vols, new_amounts, new_rates, new_pol, cell_view(gm, m)

    # -- contact graph, promotion and merging ---------------------------------------------------
    def extract_all(self, sites, fit, bounds, addresses, dry_volume):
        if not self.nb:
            return lc.extract(sites, fit, bounds, addresses, dry_volume, self.cap)
        return lc.extract(np.vstack((sites, self.body_sites)), self.full_fit, bounds, self.names(addresses),
                          dry_volume, self.cap)

    def add_body(self, sites, fit, bounds, position, water, lens_water, pair_sites, t, cause, pair):
        """Insert a body of ``water`` at ``position``; returns whether the geometry accepted it."""
        n = len(sites)
        old = (self.body_sites, self.body_water, self.body_birth, list(self.body_ids), self.full_fit)
        ligand = self.body_ligand
        self.body_ligand = np.r_[ligand, 0.]
        weights = (self.full_fit if self.nb else fit)["weights"]
        d = float(np.linalg.norm(pair_sites[0]-pair_sites[1]))
        radius = np.cbrt(3.*VUNIT*self.dry*water/(4.*np.pi))
        mine = float(np.mean(weights[list(pair)]))-(d/2)**2+radius**2
        guess = np.r_[weights, mine]
        self.body_water = np.r_[self.body_water, water]
        self.body_birth = np.r_[self.body_birth, water]
        self.body_ids = self.body_ids+[self.next_body]
        position = np.asarray(position, float).copy()
        accepted, shift = None, 0
        for shift in range(30):
            self.body_sites = np.vstack((old[0], position[None, :]))
            gm = self.solve_all(sites, lens_water, bounds, guess)
            if gm is not None and (gm["walls"][-1] <= 0. or not self.p.body_enclosed):
                accepted = gm
                break
            position = position*.97                       # towards the centre, off the surface
        if accepted is None:
            self.body_sites, self.body_water, self.body_birth, self.body_ids, self.full_fit = old
            self.body_ligand = ligand
            self.failed_promotions += 1
            self.record(t, "promotion failed", cause=cause, water_pl=water*self.water_pl)
            return False
        self.full_fit = accepted
        self.record(t, "promoted", body=self.next_body, cause=cause, water_pl=water*self.water_pl, inward_steps=shift,
                    depth=float(np.linalg.norm(position)/accepted["r_env"]))
        self.next_body += 1
        return True

    def drop_bodies(self, keep):
        keep = np.asarray(keep, bool)
        self.body_sites, self.body_water = self.body_sites[keep], self.body_water[keep]
        self.body_birth = self.body_birth[keep]
        if len(self.body_ligand) != len(keep):         # bodies set up directly, without add_body
            self.body_ligand = np.zeros(len(keep))
        self.pending_ligand += float(self.body_ligand[~keep].sum())
        self.body_ligand = self.body_ligand[keep]
        self.body_ids = [k for k, flag in zip(self.body_ids, keep) if flag]

    def regraph(self, graph, fluids, sites, fit, bounds, addresses, dry_volume):
        if graph is None or not self.angle_switched:
            if self.nb:
                raise ValueError("Bodies before activation are not supported")
            return super().regraph(graph, fluids, sites, fit, bounds, addresses, dry_volume)
        p, n, t = self.p, len(addresses), self.lens_age
        fluids = fluids.copy()
        moved = np.zeros(2)
        index = {a: i for i, a in enumerate(addresses)}
        scale = p.length_um_per_unit(dry_volume)
        new = self.extract_all(sites, fit, bounds, addresses, dry_volume)
        where = {pair: k for k, pair in enumerate(new.pairs)}
        coeff = lens.cap_coefficient(np.deg2rad(p.cap_angle_deg))
        changed = False
        for k in np.flatnonzero(fluids[:, 0] > 0.):
            pair = graph.pairs[k]
            if is_body(pair[0]) or is_body(pair[1]):
                continue
            if pair[0] not in index or pair[1] not in index:
                continue                              # a cell of this contact has divided: the remap below places its water
            i, j = index[pair[0]], index[pair[1]]
            water = float(fluids[k, 0])
            if pair in where:
                radius = np.cbrt(water*self.water/coeff)
                limit = p.body_fraction*np.sqrt(new.areas[where[pair]]*scale**2/np.pi)
                if radius < limit:
                    continue
                position, cause = new.xyz[where[pair]]*R0, "size"
            else:
                position, cause = .5*(sites[i]+sites[j]), "contact lost"
            lens_water = float(fluids[:, 0].sum())-water
            if self.add_body(sites, fit, bounds, position, water, lens_water, (sites[i], sites[j]), t, cause, (i, j)):
                moved += fluids[k]
                fluids[k] = 0.
                changed = True
        if changed:
            new = self.extract_all(sites, fit, bounds, addresses, dry_volume)
        # Bodies sharing a face merge.
        while self.nb > 1:
            pairs = [(k, pr) for k, pr in enumerate(new.pairs) if is_body(pr[0]) and is_body(pr[1])
                     and new.areas[k]*scale**2 > p.body_merge_area_um2]
            if not pairs:
                break
            k, (a, b) = max(pairs, key=lambda item: new.areas[item[0]])
            ia, ib = (self.names(addresses).index(x)-n for x in (a, b))
            total = self.body_water[ia]+self.body_water[ib]
            site = (self.body_water[ia]*self.body_sites[ia]+self.body_water[ib]*self.body_sites[ib])/total
            self.record(t, "merged", bodies=[self.body_ids[ia], self.body_ids[ib]], water_pl=float(total)*self.water_pl)
            self.body_sites[ia], self.body_water[ia] = site, total
            self.body_birth[ia] = self.body_birth[ia]+self.body_birth[ib]
            self.body_ligand[ia] += self.body_ligand[ib]
            self.body_ligand[ib] = 0.
            guess = np.delete(self.full_fit["weights"], n+ib)
            keep = np.ones(self.nb, bool)
            keep[ib] = False
            self.drop_bodies(keep)
            gm = self.solve_all(sites, float(fluids[:, 0].sum()), bounds, guess)
            if gm is None:
                raise ValueError(("Geometry after a merge failed", t))
            self.full_fit = gm
            new = self.extract_all(sites, fit, bounds, addresses, dry_volume)
        fluids, loss = self.remap(graph, new, fluids)
        return new, fluids, loss+moved, (cell_view(self.full_fit, n) if self.nb else fit)

    # -- hydraulics ------------------------------------------------------------------------------
    def body_theta_rho(self):
        return getattr(self, "_body_rho", np.zeros(self.nb))

    @property
    def total_um3(self):
        return (float(self.cached_free.sum() if self.cached_free is not None else 0.)+float(self.body_water.sum()))*self.water

    def body_network(self, g, supply, rho, seal):
        """Gap network with one node per cell-cell contact followed by one node per body."""
        p = self.p
        n = len(self.cell_rho)
        scale = p.length_um_per_unit(g.dry_volume)
        cc = self.cell_contacts(g)
        ncc = int(cc.sum())
        node = np.full(len(g.pairs), -1)
        node[cc] = np.arange(ncc)
        pairs = [g.pairs[k] for k in np.flatnonzero(cc)]
        kinds = lens.contact_kinds(pairs, g.rim[cc])
        outer = {c for pair, r in zip(pairs, g.rim[cc]) if r for c in pair}
        factor = float(ref.smoothstep01((seal-ref.S_SEAL)/ref.DELTA_S_SEAL))
        area, xyz = g.areas*scale**2, g.xyz*scale
        spread = np.ones(ncc)
        if p.seed_spread > 0.:
            for i, pair in enumerate(pairs):
                if pair not in self.seed_cache:
                    self.seed_cache[pair] = lens.seed_deviate(p.seed, pair)
                spread[i] = np.exp(p.seed_spread*self.seed_cache[pair])
        angle = np.deg2rad(p.cap_angle_deg)
        c = lens.lens_coefficient(self.tension, angle)
        theta = 1.+p.identity_tension*rho[cc]
        seed = lens.cap_coefficient(angle)*(p.seed_radius_um*spread)**3
        opening = np.where(kinds == 2, p.junction_barrier, 1.)*theta*c/np.cbrt(seed)
        k = p.membrane_lp_um_s_pa*area[cc]
        source = lens.pump_gate(p.pump_gate, kinds, supply[cc], factor)
        names = self.names([None]*n)
        kb, sb, tb = np.zeros(self.nb), np.zeros(self.nb), np.ones(self.nb)
        body_rho = np.zeros(self.nb)
        for b, (faces, cells) in enumerate(self.body_faces(g, n)):
            for f, cell in zip(faces, cells):
                node[f] = ncc+b
            if not len(faces):
                continue
            membrane = .5*p.membrane_lp_um_s_pa*area[faces]
            address = [next(x for x in g.pairs[f] if not is_body(x)) for f in faces]
            if p.pump_gate == "polar":
                gate = np.array([1. if a in outer else 0. for a in address])
            elif p.pump_gate == "uniform":
                gate = np.ones(len(faces))
            else:
                gate = factor*supply[faces]
            kb[b] = membrane.sum()
            sb[b] = float(membrane@gate/membrane.sum())
            body_rho[b] = float(area[faces]@self.cell_rho[cells]/area[faces].sum())
            tb[b] = 1.+p.identity_tension*body_rho[b]
        self._body_rho = body_rho
        rows, cols, vals = [], [], []
        if len(g.edge):
            a, b = g.edge.T
            na, nbn = node[a], node[b]
            ok = (na >= 0) & (nbn >= 0) & (na != nbn) & ~((na >= ncc) & (nbn >= ncc))
            dist = np.linalg.norm(xyz[a]-xyz[b], axis=1)
            cond = (p.gap_nm*1e-3)**3*g.length*scale/(12.*p.viscosity_pa_s*np.maximum(dist, 1e-12))
            rows, cols, vals = np.r_[na[ok], nbn[ok]], np.r_[nbn[ok], na[ok]], np.r_[cond[ok], cond[ok]]
        size = ncc+self.nb
        lap = coo_matrix((vals, (rows, cols)), shape=(size, size)).tocsr()
        net = lens.LensNetwork(np.r_[k, kb], lap, np.r_[source, sb], np.r_[theta, tb],
                               np.r_[opening, np.full(self.nb, np.inf)],
                               np.r_[seed, p.body_close_fraction*self.body_birth*self.water], c,
                               birth=np.r_[np.zeros(ncc), self.body_birth*self.water] if p.body_pressure_law == "blend" else None,
                               round_ratio=self.round_ratio, round_power=p.body_blend_power)
        return net, kinds, cc, pairs

    def lens_step(self, t, g, fluid, stress, supply, rho, seal, dt):
        if not self.nb:
            out = super().lens_step(t, g, fluid, stress, supply, rho, seal, dt)
            self.body_trace.append(dict(t=float(t+dt), bodies=[]))
            return out
        p = self.p
        self.contact_rho = rho
        self.lens_age = float(t+dt)
        stress = stress-expm1(-dt/.8)*(1.-supply-stress)
        fluid = fluid.copy()
        budget = np.zeros(2)
        net, kinds, cc, pairs = self.body_network(g, supply, rho, seal)
        ncc, n = int(cc.sum()), len(self.cell_rho)
        before = float(fluid[:, 0].sum())
        volume = np.r_[fluid[cc, 0], self.body_water]*self.water
        small = (volume > 0.) & (volume <= net.seed)
        small[ncc:] = False
        self.lens_dropped += float(volume[small].sum())/self.water
        volume = np.where(small, 0., volume)
        solver = lens.LensHydraulics(net, self.pump_level, self.ambient_pa, p.lens_rtol, self.pump_capacity())
        start = (t-p.activate)*self.clock
        entered = float(volume.sum())
        volume, status = solver.advance(volume, start, start+dt*self.clock, breaks=(0., p.pump_ramp_s))
        self.account(solver, entered, float(volume.sum()))
        if status != "completed":
            self.lens_status.add(status)
        fluid[:, 0] = 0.
        fluid[cc, 0] = volume[:ncc]/self.water
        fluid[:, 1] = 0.
        self.body_water = volume[ncc:]/self.water
        budget[0] = float(fluid[:, 0].sum())-before
        self.native_budget += budget
        for when, what, i in solver.events:
            when = p.activate+when/self.clock
            if i >= ncc:
                self.record(when, "closed", body=self.body_ids[i-ncc])
            else:
                where = int(np.flatnonzero(cc)[i])
                self.lens_events.append(dict(t=when, event=what, pair=list(pairs[i]), kind=int(kinds[i]),
                                             radius=float(np.linalg.norm(g.xyz[where]))))
        water = fluid[:, 0]
        self.cached_free = water
        opened = water > 0.
        clear = g.clearance(g.radius(water))
        crossing = int((opened & (clear <= 0.)).sum())
        faces = self.body_faces(g, n)
        outer = {c for pair, r in zip(pairs, g.rim[cc]) if r for c in pair}
        pressure = self.body_pressure() if self.nb else np.zeros(0)
        bodies = []
        um = p.length_um_per_unit(g.dry_volume)/R0            # micrometres per raw length unit
        for b in range(self.nb):
            f, cells = faces[b]
            is_outer = np.array([g.pairs[x][0] in outer for x in f], bool) if len(f) else np.zeros(0, bool)
            total_area = float(g.areas[f].sum()) if len(f) else 0.
            bodies.append(dict(
                id=self.body_ids[b], water=float(self.body_water[b]), pressure_pa=float(pressure[b]) if self.body_water[b] > 0 else None,
                depth=float(np.linalg.norm(self.full_fit["vol_ctrs"][n+b])/self.full_fit["r_env"]),
                cells=sorted(g.pairs[x][0] for x in f), outer_cells=int(is_outer.sum()), inner_cells=int((~is_outer).sum()),
                inner_area_fraction=float(g.areas[f][~is_outer].sum()/total_area) if total_area else None,
                surface_area=float(self.full_fit["walls"][n+b]),
                **self.placement(b, n, um),
                roundness=float(np.cbrt(36.*np.pi*self.full_fit["volumes"][n+b]**2)
                                / max(self.full_fit["areas"][n+b].sum()+self.full_fit["walls"][n+b], 1e-300))))
        total = float(water.sum())+float(self.body_water.sum())
        row = dict(t=float(t+dt), open=int(opened.sum())+self.nb, water=total, crossing=crossing,
                   level_pa=self.pump_level((t+dt-p.activate)*self.clock), label=None, share=0., lenses=int(opened.sum()),
                   bodies=self.nb)
        if total > 0.:
            lead_lens = float(water.max()) if opened.any() else 0.
            lead_body = float(self.body_water.max()) if self.nb else 0.
            if lead_body >= lead_lens:
                b = int(np.argmax(self.body_water))
                row.update(label=[body_name(self.body_ids[b])], share=lead_body/total, kind=-1, radius=bodies[b]["depth"])
            else:
                i = int(np.argmax(water))
                row.update(label=list(g.pairs[i]), share=lead_lens/total, radius=float(np.linalg.norm(g.xyz[i])))
        self.lens_trace.append(row)
        self.body_trace.append(dict(t=float(t+dt), bodies=bodies))
        closed = self.body_water <= 0.
        if closed.any():                          # a closed body leaves the geometry at the next move
            weights = self.full_fit["weights"]
            self.full_fit = dict(self.full_fit, weights=np.r_[weights[:n], weights[n:][~closed]])
            self.drop_bodies(~closed)
        return fluid, stress, budget, 1., crossing

    def lens_readout(self, g, fluid):
        out, wet, links = super().lens_readout(g, fluid)
        if self.nb:
            lens_total = out["water"]
            lens_lead = out["share"]*lens_total
            total = lens_total+float(self.body_water.sum())
            lead = float(self.body_water.max())
            out.update(water=total, wet=out["wet"]+self.nb, pools=out["pools"]+self.nb)
            if lead >= lens_lead:
                b = int(np.argmax(self.body_water))
                n = len(self.cell_rho)
                out.update(share=lead/total, pocket_centroid=(self.full_fit["vol_ctrs"][n+b]/R0).tolist(),
                           lead=[body_name(self.body_ids[b])])
            else:
                out["share"] = lens_lead/total
        return out, wet, links

    def finish(self, result, sites, affine):
        result = super().finish(result, sites, affine)
        result.update(ligand_trace=self.ligand_trace, body_ligand_final=self.body_ligand.tolist())
        result.update(body_log=self.body_log, body_trace=self.body_trace, rejected_steps=self.rejected_steps,
                      body_surface_area_max=self.surface_area_max, surface_nudges=self.surface_nudges, failed_promotions=self.failed_promotions, divisions_with_bodies=self.divisions_with_bodies,
                      bodies_final=[dict(id=k, water_pl=float(w)*self.water_pl) for k, w in zip(self.body_ids, self.body_water)])
        return result


def run(params):
    return BodyCavity(params).run()
