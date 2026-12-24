"""Conservative N/G/ligand amount coordinates and explicit compartment events.

This CPU reference kernel accepts geometry; it does not infer extracellular
channels from cell phase fields. State order: V*N, V*G, E*F. Secretion and
uptake capacities belong to living cells, independently of changing E.
"""
import numpy as np
from scipy.integrate import solve_ivp

from .regulation import RegulatoryNetwork
from .extracellular import clearance_rates


def _positive(values, name):
    x = np.asarray(values, float)
    if x.ndim != 1 or not len(x) or not np.isfinite(x).all() or np.any(x <= 0):
        raise ValueError(name + ' must be a positive finite vector')
    return x.copy()


def _nonnegative(values, size, name):
    x = np.asarray(values, float)
    if x.shape != (size,) or not np.isfinite(x).all() or np.any(x < 0):
        raise ValueError(name + ' must be a nonnegative finite vector')
    return x.copy()


def transfer_amount(amount, transfer):
    """Apply a closed, nonnegative column-stochastic map to extensive state.

    Columns label old sites, rows new sites. This operation does not infer the
    new capacities and does not silently normalize an invalid transfer map.
    """
    a = np.asarray(amount, float)
    T = np.asarray(transfer, float)
    if (a.ndim != 1 or not np.isfinite(a).all() or np.any(a < 0)
            or T.ndim != 2 or T.shape[1] != len(a) or not T.shape[0]
            or not np.isfinite(T).all() or np.any(T < 0)
            or not np.allclose(T.sum(axis=0), 1., atol=1e-12, rtol=0)):
        raise ValueError('Closed remapping requires nonnegative amounts and columns summing to one')
    return T @ a


class AmountRegulatoryNetwork:
    """N/G/F dynamics in amount coordinates at a supplied geometry snapshot.

    Changing volumes/capacities without changing state conserves amounts and
    automatically dilutes/concentrates N, G and F. Reactions are the existing
    concentration equations multiplied by current cell volume. Continuous
    intracellular dilution is a declared extension, not a calibrated GRN law.
    """
    def __init__(self, volumes, capacities, conductance, cell_sites,
                 secretion, uptake, bulk_decay, length_squared,
                 alpha=10., K=.9, tau_g=.1, tau_f=.1, gene_rate_scale=1.):
        self.volumes = _positive(volumes, 'Cell volumes')
        self.capacities = _positive(capacities, 'Extracellular capacities')
        self.n, self.m = len(self.volumes), len(self.capacities)
        self.sites = np.asarray(cell_sites).copy()
        if self.sites.shape != (self.n,):
            raise ValueError('One extracellular site per living cell required')
        self.secretion = _nonnegative(secretion, self.n, 'Secretion capacity')
        self.uptake = _nonnegative(uptake, self.n, 'Uptake capacity')
        k = np.asarray(bulk_decay, float)
        self.bulk_decay = np.full(self.m, float(k)) if k.ndim == 0 else k.copy()
        # Shares input validation with the accepted frozen split-clearance model.
        clearance_rates(self.capacities, self.sites, self.bulk_decay, self.uptake)
        self.conductance = np.asarray(conductance, float).copy()
        g = self.conductance
        if (g.shape != (self.m, self.m) or not np.isfinite(g).all()
                or np.any(g < 0) or np.any(np.diag(g) != 0)
                or not np.allclose(g, g.T, atol=1e-12, rtol=1e-12)):
            raise ValueError('Symmetric nonnegative conductances with zero diagonal required')
        if not np.isfinite(length_squared) or length_squared < 0:
            raise ValueError('Nonnegative finite exchange scale required')
        self.length_squared = float(length_squared)
        self.kinetics = RegulatoryNetwork(np.eye(self.n), alpha=alpha, K=K,
                                          tau_g=tau_g, tau_f=tau_f)
        # Uniform factor on the intracellular gene rates only (N and G), leaving
        # extracellular secretion, decay, uptake and exchange on their own clock.
        # 1 reproduces the frozen configuration exactly.
        if not np.isfinite(gene_rate_scale) or gene_rate_scale <= 0:
            raise ValueError('Positive finite gene rate scale required')
        self.gene_rate_scale = float(gene_rate_scale)
        self.parameters = dict(alpha=alpha, K=K, tau_g=tau_g, tau_f=tau_f)
        self.receptor = np.eye(self.m)[self.sites]
        self.laplacian = np.diag(g.sum(axis=1)) - g
        self.scale = np.r_[self.volumes, self.volumes, self.capacities]

    def with_geometry(self, **changes):
        """Replace explicit geometry; retain cell-associated q and U by default."""
        values = dict(volumes=self.volumes, capacities=self.capacities,
                      conductance=self.conductance, cell_sites=self.sites,
                      secretion=self.secretion, uptake=self.uptake,
                      bulk_decay=self.bulk_decay, length_squared=self.length_squared,
                      gene_rate_scale=self.gene_rate_scale, **self.parameters)
        values.update(changes)
        return type(self)(**values)

    def _state(self, state):
        y = np.asarray(state, float)
        if y.shape != (2*self.n+self.m,) or not np.isfinite(y).all():
            raise ValueError('Finite state of size 2*n + m required')
        return y

    def concentrations(self, amounts):
        return self._state(amounts) / self.scale

    def amounts(self, concentrations):
        return self._state(concentrations) * self.scale

    def signal_terms(self, N, Q):
        N = np.asarray(N, float)
        Q = np.asarray(Q, float)
        if N.shape != (self.n,) or Q.shape != (self.m,):
            raise ValueError('Living-cell N and extracellular Q vectors required')
        F = Q / self.capacities
        tau = self.parameters['tau_f']
        return dict(secretion=self.receptor.T @ (self.secretion*N) / tau,
                    bulk_loss=self.bulk_decay*Q / tau,
                    uptake_loss=(self.receptor.T @ self.uptake)*F / tau,
                    exchange=-self.length_squared*(self.laplacian @ F) / tau)

    def rhs(self, amounts):
        y = self.concentrations(amounts)
        N, G, F = y[:self.n], y[self.n:2*self.n], y[2*self.n:]
        genes = self.kinetics.rhs(np.r_[N, G, F[self.sites]])[:2*self.n]
        terms = self.signal_terms(N, np.asarray(amounts)[2*self.n:])
        return np.r_[self.gene_rate_scale*np.tile(self.volumes, 2)*genes,
                     terms['secretion']-terms['bulk_loss']-terms['uptake_loss']+terms['exchange']]

    def jacobian(self, amounts):
        y = self.concentrations(amounts)
        local = self.kinetics.jacobian(np.r_[y[:2*self.n], y[2*self.n:][self.sites]])
        v = np.tile(self.volumes, 2)
        tau = self.parameters['tau_f']
        loss = self.capacities*self.bulk_decay + self.receptor.T @ self.uptake
        s = self.gene_rate_scale
        return np.block([
            [s*v[:, None]*local[:2*self.n, :2*self.n]/v[None, :],
             s*v[:, None]*(local[:2*self.n, 2*self.n:] @ self.receptor)/self.capacities[None, :]],
            [self.receptor.T*(self.secretion/self.volumes)[None, :]/tau,
             np.zeros((self.m, self.n)),
             -(np.diag(loss)+self.length_squared*self.laplacian)/self.capacities[None, :]/tau]])


def remap_extracellular(model, amounts, transfer, capacities, conductance, cell_sites, bulk_decay):
    """Explicit field remap; cells and their secretion/uptake capacities persist."""
    a = model._state(amounts)
    Q = transfer_amount(a[2*model.n:], transfer)
    new = model.with_geometry(capacities=capacities, conductance=conductance,
                              cell_sites=cell_sites, bulk_decay=bulk_decay)
    if Q.shape != (new.m,):
        raise ValueError('Transfer and new field geometry differ in size')
    return new, np.r_[a[:2*model.n], Q]


def divide_cell(model, amounts, cell, cell_fraction, space_fraction, conductance):
    """Conservative division control; caller supplies the new exchange graph.

    Retain the first daughter at the mother's index/site and append the second.
    Intracellular amounts, volume, secretion and uptake use cell_fraction;
    extracellular capacity and ligand use space_fraction. No noise, receptor
    synthesis or new extracellular amount is introduced by this control.
    """
    if (not isinstance(cell, (int, np.integer)) or not 0 <= cell < model.n
            or not np.isfinite(cell_fraction) or not 0 < cell_fraction < 1
            or not np.isfinite(space_fraction) or not 0 < space_fraction < 1):
        raise ValueError('Valid mother and fractions strictly between zero and one required')
    a = model._state(amounts)
    T = np.vstack([np.eye(model.n), np.zeros(model.n)])
    T[cell, cell], T[-1, cell] = cell_fraction, 1-cell_fraction
    W = np.vstack([np.eye(model.m), np.zeros(model.m)])
    site = model.sites[cell]
    W[site, site], W[-1, site] = space_fraction, 1-space_fraction
    new = model.with_geometry(volumes=transfer_amount(model.volumes, T),
        capacities=transfer_amount(model.capacities, W), conductance=conductance,
        cell_sites=np.r_[model.sites, model.m],
        secretion=transfer_amount(model.secretion, T), uptake=transfer_amount(model.uptake, T),
        bulk_decay=np.r_[model.bulk_decay, model.bulk_decay[site]])
    result = np.r_[transfer_amount(a[:model.n], T),
                   transfer_amount(a[model.n:2*model.n], T), transfer_amount(a[2*model.n:], W)]
    return new, result, dict(cell_transfer=T, extracellular_transfer=W)


def remove_cell(model, amounts, cell):
    """Remove intracellular amounts, source and uptake; retain extracellular state."""
    if not isinstance(cell, (int, np.integer)) or not 0 <= cell < model.n or model.n <= 1:
        raise ValueError('Valid removal leaving at least one living cell required')
    a = model._state(amounts)
    keep = np.arange(model.n) != cell
    new = model.with_geometry(volumes=model.volumes[keep], cell_sites=model.sites[keep],
                               secretion=model.secretion[keep], uptake=model.uptake[keep])
    return new, np.r_[a[:model.n][keep], a[model.n:2*model.n][keep], a[2*model.n:]]


def advance_amount_step(model, amounts, time, dt, geometry_at=None, rtol=1e-11, atol=1e-13):
    """CPU reference coupling: hold prescribed geometry at the interval midpoint.

    Smooth geometric forcing gives second-order coupling; events must land
    exactly between calls. The stiff reaction solve is adaptive Radau. This
    is not a mechanics integrator, nor an exact update through a division.
    """
    if not np.isfinite(time) or not np.isfinite(dt) or dt <= 0:
        raise ValueError('Finite start time and positive finite step required')
    snapshot = model if geometry_at is None else model.with_geometry(**geometry_at(time+dt/2))
    a = model._state(amounts)
    if np.any(a < 0):
        raise ValueError('Nonnegative amounts required at step start')
    solution = solve_ivp(lambda t, y: snapshot.rhs(y), (time, time+dt), a,
        method='Radau', jac=lambda t, y: snapshot.jacobian(y), rtol=rtol, atol=atol)
    result = solution.y[:, -1]
    if not solution.success or not np.isfinite(result).all() or np.any(result < 0):
        raise RuntimeError('Amount step failed without clipping: '+solution.message)
    return result
