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

    def rhs(self, state):
        G, N, R, E = self._state(state)
        p = self.parameters
        aa = int(self.autoactivation)
        ag = p['vsg1'] * _hill(E, p['Kag1'], p['r']) + aa * p['vsg2'] * _hill(G, p['Kag2'], p['s'])
        an = p['vsn1'] * (1 - _hill(E, p['Kin1'], p['u'])) + aa * p['vsn2'] * _hill(N, p['Kan'], p['v'])
        activation = p['va'] * R * self.signal / (self.signal + p['Kd'])
        return np.array([
            ag * (1 - _hill(N, p['Kig'], p['q'])) - p['kdg'] * G,
            an * (1 - _hill(G, p['Kin2'], p['w'])) - p['kdn'] * N,
            p['vsfr2'] * _hill(G, p['Kafr'], 1) + p['vsfr1'] * (1 - _hill(N, p['Kifr'], 1)) - p['kdfr'] * R,
            activation * (1 - E) / (p['Ka'] + 1 - E) - p['vin'] * E / (p['Ki'] + E),
        ])

    def jacobian(self, state):
        G, N, R, E = self._state(state)
        p = self.parameters
        aa = int(self.autoactivation)
        ag = p['vsg1'] * _hill(E, p['Kag1'], p['r']) + aa * p['vsg2'] * _hill(G, p['Kag2'], p['s'])
        an = p['vsn1'] * (1 - _hill(E, p['Kin1'], p['u'])) + aa * p['vsn2'] * _hill(N, p['Kan'], p['v'])
        ig, inn = 1 - _hill(G, p['Kin2'], p['w']), 1 - _hill(N, p['Kig'], p['q'])
        activation = p['va'] * self.signal / (self.signal + p['Kd'])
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
