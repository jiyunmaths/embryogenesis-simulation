"""Single-cell De Mot et al. (2016) circuit; no production-model coupling.

State order is GATA6, NANOG, FGFR2, active ERK. Parameters are the paper's
arbitrary-unit model coefficients, not measured kinetic rates. Author-code aliases
``vi`` and ``kdf`` map to ``vin`` and ``kdfr`` respectively.
"""
from numbers import Real

import numpy as np


PARAMETERS = (
    'vsg1', 'vsg2', 'vsn1', 'vsn2', 'vsfr1', 'vsfr2', 'va', 'vin',
    'kdg', 'kdn', 'kdfr', 'Kag1', 'Kag2', 'Kan', 'Kin2', 'Kig', 'Kin1',
    'Kafr', 'Kifr', 'Ka', 'Ki', 'Kd', 'r', 's', 'q', 'u', 'v', 'w',
)


def _hill(x, k, power):
    return x**power / (k**power + x**power)


def _hill_derivative(x, k, power):
    return power * k**power * x**(power - 1) / (k**power + x**power)**2


class TristableCircuit:
    """Published four-variable circuit at one constant extracellular input.

    No initial-state clipping or fate lock is applied. The RHS allows Newton
    iterates slightly outside the physical box; callers audit accepted states.
    The ablation removes both autoactivation production terms only.
    """

    def __init__(self, parameters, signal, autoactivation=True):
        p = dict(parameters)
        for alias, canonical in [('vi', 'vin'), ('kdf', 'kdfr')]:
            if alias in p:
                value = p.pop(alias)
                if canonical in p and p[canonical] != value:
                    raise ValueError(f'Conflicting parameter alias: {alias}')
                p[canonical] = value
        if set(p) != set(PARAMETERS):
            raise ValueError('Exactly the published circuit parameters are required')
        values = list(p.values()) + [signal]
        if any(not isinstance(x, Real) or
               not np.isfinite(x) or x <= 0 for x in values):
            raise ValueError('Real positive finite parameters and signal required')
        if any(p[key] != int(p[key]) for key in ('r', 's', 'q', 'u', 'v', 'w')):
            raise ValueError('Hill exponents must be positive integers')
        if not isinstance(autoactivation, (bool, np.bool_)):
            raise ValueError('autoactivation must be Boolean')
        self.parameters = {key: float(p[key]) for key in PARAMETERS}
        self.signal = float(signal)
        self.autoactivation = bool(autoactivation)
        self.upper_bounds = np.array([
            (p['vsg1'] + p['vsg2']) / p['kdg'],
            (p['vsn1'] + p['vsn2']) / p['kdn'],
            (p['vsfr1'] + p['vsfr2']) / p['kdfr'], 1.,
        ])
        self.physical_bounds = np.column_stack((np.zeros(4), self.upper_bounds))

    @staticmethod
    def _state(state):
        y = np.asarray(state)
        if y.shape != (4,) or not np.isfinite(y).all():
            raise ValueError('A finite four-component state is required')
        return y

    def rhs(self, state, signal=None):
        G, N, R, E = self._state(state)
        p = self.parameters
        signal = self.signal if signal is None else signal
        aa = int(self.autoactivation)
        ag = p['vsg1'] * _hill(E, p['Kag1'], p['r']) + aa * p['vsg2'] * _hill(G, p['Kag2'], p['s'])
        an = p['vsn1'] * (1 - _hill(E, p['Kin1'], p['u'])) + aa * p['vsn2'] * _hill(N, p['Kan'], p['v'])
        activation = p['va'] * R * signal / (signal + p['Kd'])
        return np.array([
            ag * (1 - _hill(N, p['Kig'], p['q'])) - p['kdg'] * G,
            an * (1 - _hill(G, p['Kin2'], p['w'])) - p['kdn'] * N,
            p['vsfr2'] * _hill(G, p['Kafr'], 1) + p['vsfr1'] * (1 - _hill(N, p['Kifr'], 1)) - p['kdfr'] * R,
            activation * (1 - E) / (p['Ka'] + 1 - E) - p['vin'] * E / (p['Ki'] + E),
        ])

    def jacobian(self, state, signal=None):
        G, N, R, E = self._state(state)
        p = self.parameters
        signal = self.signal if signal is None else signal
        aa = int(self.autoactivation)
        ag = p['vsg1'] * _hill(E, p['Kag1'], p['r']) + aa * p['vsg2'] * _hill(G, p['Kag2'], p['s'])
        an = p['vsn1'] * (1 - _hill(E, p['Kin1'], p['u'])) + aa * p['vsn2'] * _hill(N, p['Kan'], p['v'])
        ig, inn = 1 - _hill(G, p['Kin2'], p['w']), 1 - _hill(N, p['Kig'], p['q'])
        activation = p['va'] * signal / (signal + p['Kd'])
        return np.array([
            [aa * p['vsg2'] * _hill_derivative(G, p['Kag2'], p['s']) * inn - p['kdg'],
             -ag * _hill_derivative(N, p['Kig'], p['q']), 0,
             p['vsg1'] * _hill_derivative(E, p['Kag1'], p['r']) * inn],
            [-an * _hill_derivative(G, p['Kin2'], p['w']),
             aa * p['vsn2'] * _hill_derivative(N, p['Kan'], p['v']) * ig - p['kdn'], 0,
             -p['vsn1'] * _hill_derivative(E, p['Kin1'], p['u']) * ig],
            [p['vsfr2'] * _hill_derivative(G, p['Kafr'], 1),
             -p['vsfr1'] * _hill_derivative(N, p['Kifr'], 1), -p['kdfr'], 0],
            [0, 0, activation * (1 - E) / (p['Ka'] + 1 - E),
             -activation * R * p['Ka'] / (p['Ka'] + 1 - E)**2 - p['vin'] * p['Ki'] / (p['Ki'] + E)**2],
        ])

    def signal_derivative(self, state, signal=None):
        """Derivative with respect to extracellular input, at fixed cell state."""
        _, _, R, E = self._state(state)
        p = self.parameters
        signal = self.signal if signal is None else signal
        return np.array([0., 0., 0., p['va'] * R * p['Kd'] /
                         (signal + p['Kd'])**2 * (1 - E) / (p['Ka'] + 1 - E)])


class EndogenousPairCircuit:
    """Two published intracellular circuits coupled to one finite ligand pool.

    State is ``[G1,N1,R1,E1,G2,N2,R2,E2,Fmean]``. The original two ligand
    compartments' mean obeys secretion minus decay; the imposed reception
    asymmetry is ``S1=(1-gamma)*Fmean, S2=(1+gamma)*Fmean``. Both cells read
    their own ERK, as in the paper and downloaded two-cell ODE file (the HTML
    listing contains an N2/ERK1 indexing typo).
    """

    budget_names = ('production', 'degradation')

    def __init__(self, parameters, ligand_parameters, gamma, autoactivation=True,
                 initial_ligand=.066):
        p = dict(ligand_parameters)
        if set(p) != {'vsf', 'Kaf', 'z', 'kdf', 'basal'}:
            raise ValueError('Exactly vsf, Kaf, z, kdf and basal are required')
        if any(not isinstance(v, Real) or not np.isfinite(v) or v < 0
               or (k != 'basal' and v == 0) for k, v in p.items()):
            raise ValueError('Positive finite ligand parameters; basal may be zero')
        if p['z'] != int(p['z']):
            raise ValueError('Ligand Hill exponent must be a positive integer')
        if not isinstance(gamma, Real) or not np.isfinite(gamma) or abs(gamma) >= 1:
            raise ValueError('Finite real reception asymmetry abs(gamma) < 1 required')
        if not isinstance(initial_ligand, Real) or not np.isfinite(initial_ligand) or initial_ligand < 0:
            raise ValueError('A nonnegative finite initial ligand is required')
        self.cell = TristableCircuit(parameters, 1., autoactivation)
        self.parameters = self.cell.parameters
        self.autoactivation = self.cell.autoactivation
        self.ligand_parameters = {k: float(v) for k, v in p.items()}
        self.gamma, self.initial_ligand = float(gamma), float(initial_ligand)
        maximum = (p['basal'] + p['vsf'] * _hill(self.cell.upper_bounds[1], p['Kaf'], p['z'])) / p['kdf']
        self.upper_bounds = np.r_[self.cell.upper_bounds, self.cell.upper_bounds,
                                  max(self.initial_ligand, maximum)]
        self.physical_bounds = np.column_stack((np.zeros(9), self.upper_bounds))
        self.budget_initial = np.zeros(2)

    @staticmethod
    def _state(state, size=9):
        y = np.asarray(state)
        if y.shape != (size,) or not np.isfinite(y).all():
            raise ValueError(f'A finite {size}-component state is required')
        return y

    def _production(self, state):
        p = self.ligand_parameters
        return p['basal'] + .5 * p['vsf'] * sum(
            _hill(state[k], p['Kaf'], p['z']) for k in (1, 5))

    def _source_derivatives(self, state):
        p = self.ligand_parameters
        return .5 * p['vsf'] * _hill_derivative(np.asarray(state)[[1, 5]], p['Kaf'], p['z'])

    def rhs(self, state):
        y = self._state(state)
        return np.r_[self.cell.rhs(y[:4], (1 - self.gamma) * y[8]),
                     self.cell.rhs(y[4:8], (1 + self.gamma) * y[8]),
                     self._production(y) - self.ligand_parameters['kdf'] * y[8]]

    def jacobian(self, state):
        y = self._state(state)
        J = np.zeros((9, 9), dtype=np.result_type(y, float))
        for start, weight in ((0, 1 - self.gamma), (4, 1 + self.gamma)):
            cell, signal = y[start:start + 4], weight * y[8]
            J[start:start + 4, start:start + 4] = self.cell.jacobian(cell, signal)
            J[start:start + 4, 8] = weight * self.cell.signal_derivative(cell, signal)
        J[8, [1, 5]] = self._source_derivatives(y)
        J[8, 8] = -self.ligand_parameters['kdf']
        return J

    def augmented_rhs(self, state):
        y = self._state(state, 11)
        return np.r_[self.rhs(y[:9]), self._production(y),
                     self.ligand_parameters['kdf'] * y[8]]

    def augmented_jacobian(self, state):
        y = self._state(state, 11)
        J = np.zeros((11, 11), dtype=np.result_type(y, float))
        J[:9, :9] = self.jacobian(y[:9])
        J[9, [1, 5]] = self._source_derivatives(y)
        J[10, 8] = self.ligand_parameters['kdf']
        return J

    def budget_error(self, ligand, production, degradation):
        scale = np.maximum.reduce(np.broadcast_arrays(self.initial_ligand,
                                  np.abs(production), np.abs(degradation), 1e-12))
        return np.abs(ligand - self.initial_ligand - production + degradation) / scale

    def budget_residual(self, state, budgets, initial):
        P, D = np.asarray(budgets)
        F0 = np.asarray(initial)[8]
        return abs(np.asarray(state)[8] - F0 - P + D) / max(F0, abs(P), abs(D), 1e-12)

    def local_uniform_spectrum(self, state, tolerance=1e-8):
        """Symmetric/antisymmetric mode split; stationarity is audited by callers."""
        from scipy.optimize import linear_sum_assignment

        y = self._state(state)
        error = float(np.max(np.abs(y[:4] - y[4:8]) / self.cell.upper_bounds))
        result = {'eligible': self.gamma == 0 and error <= tolerance,
                  'uniform_relative_difference': error}
        if not result['eligible']:
            return result
        cell = .5 * (y[:4] + y[4:8])
        A, B = self.cell.jacobian(cell, y[8]), self.cell.signal_derivative(cell, y[8])
        C = np.zeros(4)
        p = self.ligand_parameters
        C[1] = p['vsf'] * _hill_derivative(cell[1], p['Kaf'], p['z'])
        symmetric = np.block([[A, B[:, None]], [C[None, :], np.array([[-p['kdf']]])]])
        sym, anti, full = (np.linalg.eigvals(J) for J in (symmetric, A, self.jacobian(y)))
        union = np.r_[sym, anti]
        rows, cols = linear_sum_assignment(abs(union[:, None] - full[None, :]))
        result.update(symmetric_eigenvalues=np.c_[sym.real, sym.imag].tolist(),
                      antisymmetric_eigenvalues=np.c_[anti.real, anti.imag].tolist(),
                      full_eigenvalues=np.c_[full.real, full.imag].tolist(),
                      block_full_max_error=float(np.max(abs(union[rows] - full[cols]))),
                      block_error=float(np.max(abs(union[rows] - full[cols]))))
        return result

    uniform_spectrum = local_uniform_spectrum
