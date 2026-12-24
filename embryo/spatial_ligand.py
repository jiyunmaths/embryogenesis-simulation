"""Spatial De Mot intracellular circuits coupled by finite ligand amounts.

Capacities are explicitly declared *effective cell-associated signal-pool*
capacities. Using a geometric cell's volume as a capacity does not make that
pool literal cytoplasmic FGF or resolve extracellular space. Optional extra
medium pools have no intracellular circuit and no ligand secretion. All pools
retain ligand dynamics; there is no mean-pool or quasi-steady substitution.
"""
from __future__ import annotations

from numbers import Real

import numpy as np

from .tristable import TristableCircuit


def _diagonal_matrix(values):
    # Avoid NumPy 2.4.0's leaking flatiter assignment in np.diag(vector).
    values = np.asarray(values)
    result = np.zeros((len(values), len(values)), dtype=values.dtype)
    indices = np.arange(len(values))
    result[indices, indices] = values
    return result


def _hill(x, k, power):
    return x**power/(k**power+x**power)


def _hill_derivative(x, k, power):
    return power*k**power*x**(power-1)/(k**power+x**power)**2


class SpatialLigandCircuit:
    """n published four-variable circuits plus explicit signal-pool amounts.

    State order is (G_i,N_i,FGFR2_i,ERK_i) for each cell, followed by one
    ligand amount for every effective pool. Pools 0..n_cells-1 belong to the
    respective cells; any remaining pools are explicit source-free medium.
    An augmented state adds cumulative total secretion and total loss.

    The Jacobian treats conductances as a prescribed frozen/contextual input.
    A feedback law whose conductances depend on chemical state needs its own
    additional chain-rule terms; this Jacobian does not conceal that coupling.
    """
    budget_names = ('production', 'degradation')
    capacity_interpretation = 'effective cell-associated and medium signal-pool capacities; not cytoplasmic FGF volumes'

    def __init__(self, parameters, ligand_parameters, capacities, n_cells,
                 medium_loss=None, autoactivation=True, initial_ligand_amounts=None):
        if isinstance(n_cells, (bool, np.bool_)) or not isinstance(n_cells, (int, np.integer)) or n_cells < 1:
            raise ValueError('n_cells must be an integer >=1')
        self.n_cells = int(n_cells)
        capacities = np.asarray(capacities, dtype=float)
        if capacities.ndim != 1 or len(capacities) < self.n_cells or not np.all(np.isfinite(capacities)) or np.any(capacities <= 0):
            raise ValueError('positive finite explicit capacities are required for every cell and medium pool')
        self.capacities = capacities.copy()
        self.n_pools = len(capacities)
        self.n_medium = self.n_pools-self.n_cells
        self.n_variables = 4*self.n_cells+self.n_pools
        self.cell = TristableCircuit(parameters, 1., autoactivation=autoactivation)
        self.parameters = self.cell.parameters.copy()
        self.autoactivation = self.cell.autoactivation
        ligand = dict(ligand_parameters)
        if set(ligand) != {'vsf', 'Kaf', 'z', 'kdf', 'basal'}:
            raise ValueError('exactly vsf, Kaf, z, kdf and basal are required')
        if any(isinstance(v, (bool, np.bool_)) or not isinstance(v, Real) or not np.isfinite(v)
               or v < 0 or (k != 'basal' and v == 0) for k, v in ligand.items()):
            raise ValueError('ligand parameters must be positive finite numbers; basal may be zero')
        if ligand['z'] != int(ligand['z']):
            raise ValueError('ligand Hill exponent must be a positive integer')
        self.ligand_parameters = {k: float(v) for k, v in ligand.items()}
        if medium_loss is None:
            medium_rates = np.full(self.n_medium, ligand['kdf'], dtype=float)
        else:
            rates = np.asarray(medium_loss, dtype=float)
            medium_rates = np.full(self.n_medium, float(rates)) if rates.ndim == 0 else rates.copy()
            if medium_rates.shape != (self.n_medium,) or not np.all(np.isfinite(medium_rates)) or np.any(medium_rates < 0):
                raise ValueError('medium_loss must give one nonnegative finite loss rate per medium pool')
        self.loss_rates = np.r_[np.full(self.n_cells, ligand['kdf']), medium_rates]
        initial = np.zeros(self.n_pools) if initial_ligand_amounts is None else np.asarray(initial_ligand_amounts, dtype=float)
        if initial.shape != (self.n_pools,) or not np.all(np.isfinite(initial)) or np.any(initial < 0):
            raise ValueError('initial ligand amounts must be finite and nonnegative')
        self.initial_ligand_amounts = initial.copy()
        source_maximum = ligand['basal']+ligand['vsf']*_hill(self.cell.upper_bounds[1], ligand['Kaf'], ligand['z'])
        # A concentration maximum principle: diffusion cannot raise the global
        # maximum, cell secretion/loss is bounded, and medium has no source.
        self.signal_upper_bound = max(float(np.max(initial/capacities)), source_maximum/ligand['kdf'])
        self.upper_bounds = np.r_[np.tile(self.cell.upper_bounds, self.n_cells), capacities*self.signal_upper_bound]
        self.physical_bounds = np.column_stack((np.zeros(self.n_variables), self.upper_bounds))
        self.budget_initial = np.zeros(2)
        self.state_order = [f'{name}_{i}' for i in range(self.n_cells) for name in ('G', 'N', 'FGFR2', 'ERK')]
        self.state_order.extend(f'ligand_amount_{i}' for i in range(self.n_pools))

    def _state(self, state, augmented=False):
        y = np.asarray(state)
        expected = self.n_variables+2 if augmented else self.n_variables
        if y.shape != (expected,) or not np.all(np.isfinite(y)):
            raise ValueError(f'a finite state of size {expected} is required')
        return y

    def _conductances(self, time, conductances):
        values = conductances(time) if callable(conductances) else conductances
        g = np.asarray(values, dtype=float)
        if g.shape != (self.n_pools, self.n_pools) or not np.all(np.isfinite(g)) or np.any(g < 0):
            raise ValueError('conductances must be finite and nonnegative with one row per pool')
        if not np.array_equal(g, g.T) or np.any(np.diag(g) != 0):
            raise ValueError('conductances must be exactly symmetric with zero diagonal')
        return g

    def ligand_production(self, state):
        y = self._state(state)
        p = self.ligand_parameters
        result = np.zeros(self.n_pools, dtype=np.result_type(y, float))
        result[:self.n_cells] = self.capacities[:self.n_cells]*(
            p['basal']+p['vsf']*_hill(y[:4*self.n_cells].reshape(self.n_cells, 4)[:, 1], p['Kaf'], p['z']))
        return result

    def ligand_degradation(self, state):
        y = self._state(state)
        return self.loss_rates*y[4*self.n_cells:]

    def rhs(self, time, state, conductances):
        y = self._state(state)
        g = self._conductances(time, conductances)
        states = y[:4*self.n_cells].reshape(self.n_cells, 4)
        amounts = y[4*self.n_cells:]
        signal = amounts/self.capacities
        intracellular = np.asarray([self.cell.rhs(states[i], signal[i]) for i in range(self.n_cells)])
        stiffness = _diagonal_matrix(g.sum(axis=1))-g
        ligand_rate = self.ligand_production(y)-self.ligand_degradation(y)-stiffness@signal
        return np.r_[intracellular.ravel(), ligand_rate]

    def jacobian(self, time, state, conductances):
        y = self._state(state)
        g = self._conductances(time, conductances)
        offset = 4*self.n_cells
        signal = y[offset:]/self.capacities
        J = np.zeros((self.n_variables, self.n_variables), dtype=np.result_type(y, float))
        p = self.ligand_parameters
        for i in range(self.n_cells):
            start = 4*i
            cell_state = y[start:start+4]
            J[start:start+4, start:start+4] = self.cell.jacobian(cell_state, signal[i])
            J[start:start+4, offset+i] = self.cell.signal_derivative(cell_state, signal[i])/self.capacities[i]
            J[offset+i, start+1] = self.capacities[i]*p['vsf']*_hill_derivative(cell_state[1], p['Kaf'], p['z'])
        stiffness = _diagonal_matrix(g.sum(axis=1))-g
        J[offset:, offset:] = -stiffness/self.capacities[None, :]-_diagonal_matrix(self.loss_rates)
        return J

    def augmented_rhs(self, time, state, conductances):
        y = self._state(state, augmented=True)
        physical = y[:self.n_variables]
        return np.r_[self.rhs(time, physical, conductances),
                     np.sum(self.ligand_production(physical)), np.sum(self.ligand_degradation(physical))]

    def augmented_jacobian(self, time, state, conductances):
        y = self._state(state, augmented=True)
        J = np.zeros((self.n_variables+2, self.n_variables+2), dtype=np.result_type(y, float))
        J[:self.n_variables, :self.n_variables] = self.jacobian(time, y[:self.n_variables], conductances)
        p = self.ligand_parameters
        J[self.n_variables, np.arange(self.n_cells)*4+1] = (
            self.capacities[:self.n_cells]*p['vsf']*_hill_derivative(y[:4*self.n_cells].reshape(self.n_cells, 4)[:, 1], p['Kaf'], p['z']))
        J[self.n_variables+1, 4*self.n_cells:self.n_variables] = self.loss_rates
        return J

    def budget_residual(self, state, budgets, initial_state):
        y, initial = self._state(state), self._state(initial_state)
        budgets = np.asarray(budgets)
        if budgets.shape != (2,) or not np.all(np.isfinite(budgets)):
            raise ValueError('finite cumulative production and degradation are required')
        production, degradation = budgets
        initial_amount = np.sum(initial[4*self.n_cells:])
        current_amount = np.sum(y[4*self.n_cells:])
        return abs(current_amount-initial_amount-production+degradation)/max(abs(initial_amount), abs(production), abs(degradation), 1e-12)

    def uniform_diagnostic(self, state, conductances, time=0., relative_tolerance=1e-8, stationary_tolerance=1e-8):
        """Eligibility for uniform-equilibrium analysis, never a presumed Turing block.

        A source-free medium with ligand loss generally prevents a positive
        uniform steady signal. Arbitrary nonuniform contexts require the full
        Jacobian above. No graph-mode factorization is asserted here.
        """
        y = self._state(state)
        if np.iscomplexobj(y):
            raise ValueError('uniform-state diagnostics require a real state')
        if relative_tolerance <= 0 or stationary_tolerance <= 0:
            raise ValueError('positive diagnostic tolerances are required')
        cells = y[:4*self.n_cells].reshape(self.n_cells, 4)
        signals = y[4*self.n_cells:]/self.capacities
        cell_error = float(np.max(np.abs(cells-cells[0])/self.cell.upper_bounds))
        signal_scale = max(self.signal_upper_bound, float(np.max(abs(signals))), 1e-12)
        signal_error = float(np.max(abs(signals-signals[0]))/signal_scale)
        residual = self.rhs(time, y, conductances)
        residual_error = float(np.max(abs(residual)/np.maximum(self.upper_bounds, 1e-12)))
        physical = bool(np.all(y >= -relative_tolerance*self.upper_bounds)
                        and np.all(y <= (1+relative_tolerance)*self.upper_bounds))
        uniform = cell_error <= relative_tolerance and signal_error <= relative_tolerance
        stationary = residual_error <= stationary_tolerance
        medium_obstruction = bool(self.n_medium and np.any(
            (self.loss_rates[self.n_cells:] > 0)
            & (signals[self.n_cells:] > relative_tolerance*signal_scale)))
        return dict(cell_uniform=cell_error <= relative_tolerance,
                    signal_uniform=signal_error <= relative_tolerance,
                    uniform=uniform, stationary=stationary, within_physical_bounds=physical,
                    uniform_equilibrium_eligible=bool(uniform and stationary and physical),
                    cell_relative_difference=cell_error, signal_relative_difference=signal_error,
                    scaled_rhs_residual=residual_error,
                    source_free_medium_positive_loss_obstruction=medium_obstruction,
                    graph_mode_factorization_assumed=False)
