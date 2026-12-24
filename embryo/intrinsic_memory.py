"""Isolated-cell regulatory memory with explicit receptor and ligand controls.

No fate-specific kinetics are introduced.  A supplied common receptor signal
does not clamp the separately evolving endogenous ligand compartment.
"""
from __future__ import annotations

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares, root

from embryo.tristable import TristableCircuit, _hill, _hill_derivative
from embryo.noise_formation import activity_bands, ligand_production

STATE_SIZE = 17


def context_variants(cfg):
    return [(context, variant) for context, variants in cfg['variants'].items()
            for variant in variants]


def validate(cfg):
    if cfg['profiles'] != ['G', 'N'] or list(cfg['solvers']) != ['BDF', 'Radau']:
        raise ValueError('The declared paired profiles and adaptive solvers are required')
    expected = dict(common=['native', 'mix10', 'RE_reset', 'pulse'],
                    autocrine=['native', 'mix10'], blocked=['native', 'mix10'],
                    no_auto=['native', 'mix10', 'RE_reset', 'pulse'])
    if cfg['variants'] != expected or list(cfg['contexts']) != list(expected):
        raise ValueError('The fixed twelve context-variant combinations are required')
    segments = np.asarray(cfg['segments'], float)
    if not (len(segments) == 4 and segments[0] == 0 and
            np.all(np.diff(segments) > 0) and segments[-1] == cfg['duration'] and
            segments[1] == cfg['pulse']['start'] and segments[2] == cfg['pulse']['end']):
        raise ValueError('All cases must use the three declared integration segments')
    ticks = [*segments, *cfg['readout_times'], cfg['readout_window']]
    step = cfg['sample_interval']
    if not (step > 0 and cfg['readout_window'] > 0 and
            cfg['readout_times'] == sorted(set(cfg['readout_times'])) and
            all(t >= cfg['readout_window'] for t in cfg['readout_times']) and
            cfg['readout_times'][-1] == cfg['duration'] and
            all(np.isclose(t / step, round(t / step), rtol=0, atol=1e-10)
                for t in ticks)):
        raise ValueError('Sample and observation clocks must align')
    if not (cfg['common_signal'] > 0 and 0 < cfg['pulse']['relative_amplitude'] < 1):
        raise ValueError('A positive common medium and declared finite pulse are required')


def extract_initial(cfg, source, uniform_source):
    """Retain each raw donor state; neither source clock is preferred."""
    targets = np.asarray(source['targets'], int).copy()
    if targets.shape != (2, cfg['populations']) or (targets < 0).any():
        raise ValueError('All preselected common G/N targets must remain eligible')
    raw = np.asarray(source['x'])
    if raw.shape[:2] != (2, cfg['populations']) or raw.shape[-1] != 4:
        raise ValueError('Both inherited source states are required')
    x = np.empty((2, cfg['populations'], 2, 4))
    F = np.empty(x.shape[:-1]); V = np.empty((cfg['populations'], 2))
    GN = np.empty(x.shape[:-1] + (2,))
    for pi in range(cfg['populations']):
        for profile in range(2):
            target = targets[profile, pi]
            x[:, pi, profile] = raw[:, pi, target]
            F[:, pi, profile] = source['F'][:, pi, target]
            V[pi, profile] = source['capacities'][target]
            GN[:, pi, profile] = source['donor_GN'][:, pi, target]
    progenitors = np.asarray(uniform_source['x'])
    if progenitors.shape[-1] != 4 or not np.array_equal(
            progenitors, np.broadcast_to(progenitors[0, 0], progenitors.shape)):
        raise ValueError('The pinned original progenitor must be uniform')
    uniform = progenitors[0, 0].copy()
    if not np.array_equal(uniform, np.asarray(cfg['uniform_state'])):
        raise ValueError('Changed original progenitor')
    B = TristableCircuit(cfg['parameters'], cfg['common_signal']).upper_bounds
    codes = activity_bands(GN[..., 0], GN[..., 1], B[:2])
    if not np.array_equal(codes, np.broadcast_to([1, 0], codes.shape)):
        raise ValueError('Selected targets no longer have common strict source bands')
    return dict(x=x, source_F=F, targets=targets, capacities=V,
                source_dt=np.asarray(source['source_dt']).copy(),
                ids=np.asarray(source['ids']).copy(), uniform_state=uniform,
                source_GN=GN, source_codes=codes,
                wash_amount=V[None, ...] * (cfg['common_signal'] - F))


def initial_state(cfg, initial, source_clock, pi, profile, variant):
    profile_index = cfg['profiles'].index(profile) if isinstance(profile, str) else profile
    x = initial['x'][source_clock, pi, profile_index].copy()
    if variant == 'mix10':
        x = .9 * x + .1 * initial['uniform_state']
    elif variant == 'RE_reset':
        x[2:] = initial['uniform_state'][2:]
    elif variant not in ['native', 'pulse']:
        raise ValueError('Unknown initial-state variant')
    return np.r_[x, cfg['common_signal'], np.zeros(12)]


def signal(cfg, context, variant, time, ligand):
    if context == 'autocrine':
        return ligand
    if context == 'blocked':
        return 0.
    value = cfg['common_signal']
    if variant == 'pulse' and cfg['pulse']['start'] <= time < cfg['pulse']['end']:
        value *= 1 + cfg['pulse']['relative_amplitude']
    return value


class Equations:
    """Separate fast rates and analytic Jacobian for the 17-variable cell."""
    def __init__(self, cfg, context, capacity):
        self.cfg, self.context, self.V = cfg, context, float(capacity)
        self.cell = TristableCircuit(cfg['parameters'], cfg['common_signal'],
                                     autoactivation=cfg['contexts'][context]['autoactivation'])
        self.p, self.l = self.cell.parameters, cfg['ligand_parameters']
        self.B = self.cell.upper_bounds
        self.scales = np.r_[self.B, cfg['common_signal']]
        self.Fbound = max(cfg['common_signal'],
                          float(ligand_production(self.l, self.B[1]) / self.l['kdf']))
        self.physical_bounds = np.r_[self.B, self.Fbound]

    def rates(self, x, S):
        G, N, R, E = x; p = self.p; aa = int(self.cell.autoactivation)
        production = np.array([
            (p['vsg1'] * _hill(E, p['Kag1'], p['r']) +
             aa * p['vsg2'] * _hill(G, p['Kag2'], p['s'])) *
            (1 - _hill(N, p['Kig'], p['q'])),
            (p['vsn1'] * (1 - _hill(E, p['Kin1'], p['u'])) +
             aa * p['vsn2'] * _hill(N, p['Kan'], p['v'])) *
            (1 - _hill(G, p['Kin2'], p['w'])),
            p['vsfr2'] * _hill(G, p['Kafr'], 1) +
            p['vsfr1'] * (1 - _hill(N, p['Kifr'], 1)),
            p['va'] * R * S / (S + p['Kd']) * (1 - E) / (p['Ka'] + 1 - E)])
        loss = np.array([p['kdg'] * G, p['kdn'] * N, p['kdfr'] * R,
                         p['vin'] * E / (p['Ki'] + E)])
        return production, loss

    def rhs(self, y, supplied_signal=None):
        S = y[4] if self.context == 'autocrine' else (
            0. if self.context == 'blocked' else self.cfg['common_signal'])
        if supplied_signal is not None and self.context != 'autocrine':
            S = supplied_signal
        production, loss = self.rates(y[:4], S)
        q = ligand_production(self.l, y[1]); dF = self.l['kdf'] * y[4]
        return np.r_[production - loss, q - dF, y[:2],
                     self.V * production, self.V * loss, self.V * q, self.V * dF]

    def jacobian(self, y, supplied_signal=None):
        S = y[4] if self.context == 'autocrine' else (
            0. if self.context == 'blocked' else self.cfg['common_signal'])
        if supplied_signal is not None and self.context != 'autocrine':
            S = supplied_signal
        J = np.zeros((STATE_SIZE, STATE_SIZE))
        A = self.cell.jacobian(y[:4], S)
        D = np.diag([self.p['kdg'], self.p['kdn'], self.p['kdfr'],
                     self.p['vin'] * self.p['Ki'] / (self.p['Ki'] + y[3])**2])
        derivative = self.cell.signal_derivative(y[:4], S)
        J[:4, :4] = A
        J[4, 1] = self.l['vsf'] * _hill_derivative(y[1], self.l['Kaf'], self.l['z'])
        J[4, 4] = -self.l['kdf']
        J[5, 0] = J[6, 1] = 1.
        J[7:11, :4] = self.V * (A + D)
        J[11:15, :4] = self.V * D
        if self.context == 'autocrine':
            J[:4, 4] = derivative
            J[7:11, 4] = self.V * derivative
        J[15, 1] = self.V * J[4, 1]
        J[16, 4] = self.V * self.l['kdf']
        return J

    def physical_rhs(self, y):
        S = y[4] if self.context == 'autocrine' else (
            0. if self.context == 'blocked' else self.cfg['common_signal'])
        return np.r_[self.cell.rhs(y[:4], S),
                     ligand_production(self.l, y[1]) - self.l['kdf'] * y[4]]

    def physical_jacobian(self, y):
        return self.jacobian(np.r_[y, np.zeros(12)])[:5, :5]

    def equilibrium(self, endpoint):
        """One endpoint-seeded root and one bounded independent solve, no grid."""
        scales = self.scales
        fun = lambda z: self.physical_rhs(z * scales) / scales
        jac = lambda z: self.physical_jacobian(z * scales) * scales[None, :] / scales[:, None]
        start = np.asarray(endpoint) / scales
        candidates, messages = [], []
        try:
            with np.errstate(over='raise', invalid='raise', divide='raise'):
                primary = root(fun, start, jac=jac, method='hybr',
                               options=dict(xtol=1e-11, maxfev=500))
            candidate = primary.x if np.isfinite(primary.x).all() else start
            if not np.isfinite(fun(candidate)).all() or not np.isfinite(jac(candidate)).all():
                candidate = start.copy()
            messages.append(dict(method='hybr', success=bool(primary.success),
                                 message=str(primary.message), nfev=int(primary.nfev)))
        except (ValueError, FloatingPointError) as error:
            candidate = start.copy()
            messages.append(dict(method='hybr', success=False, message=str(error), nfev=0))
        candidates.append(candidate)
        high = self.physical_bounds / scales
        bounded_start = np.minimum(np.maximum(start, 1e-14), high - 1e-14)
        try:
            secondary = least_squares(fun, bounded_start, jac=jac, bounds=(0., high),
                                      xtol=1e-13, ftol=1e-13, gtol=1e-13, max_nfev=500)
            candidates.append(secondary.x)
            messages.append(dict(method='bounded_least_squares', success=bool(secondary.success),
                                 message=str(secondary.message), nfev=int(secondary.nfev)))
        except (ValueError, FloatingPointError) as error:
            candidates.append(start.copy())
            messages.append(dict(method='bounded_least_squares', success=False,
                                 message=str(error), nfev=0))
        first, second = [v * scales for v in candidates]
        f = self.physical_rhs(first); J = self.physical_jacobian(first)
        eig = np.linalg.eigvals(J)
        residual = float(np.max(abs(f / scales)))
        secondary_residual = float(np.max(abs(self.physical_rhs(second) / scales)))
        match = float(np.max(abs((first - second) / scales)))
        physical = float(max(0., np.max(-first / self.physical_bounds),
                             np.max(first / self.physical_bounds - 1),
                             np.max(-second / self.physical_bounds),
                             np.max(second / self.physical_bounds - 1)))
        max_real = float(eig.real.max()); lim = self.cfg['limits']
        qualified = bool(residual <= lim['root_residual'] and
                         secondary_residual <= lim['root_residual'] and
                         match <= lim['root_match'] and
                         physical <= lim['physical_box'] and
                         max_real <= lim['root_stability'])
        distance = float(np.max(abs((first - endpoint) / scales)))
        return dict(root_state=first, root_secondary_state=second, root_rhs=f,
                    root_jacobian=J, root_eigenvalues=np.c_[eig.real, eig.imag],
                    root_residual=np.array(residual),
                    root_secondary_residual=np.array(secondary_residual),
                    root_match=np.array(match), root_physical_violation=np.array(physical),
                    root_max_real=np.array(max_real), root_qualified=np.array(qualified),
                    settled=np.array(qualified and distance <= lim['settled_distance']),
                    root_distance=np.array(distance)), messages


def solve_case(cfg, initial, source_clock, pi, profile, context, variant, solver):
    validate(cfg)
    profile_index = cfg['profiles'].index(profile)
    V = initial['capacities'][pi, profile_index]
    eq = Equations(cfg, context, V); settings = cfg['solvers'][solver]
    y0 = initial_state(cfg, initial, source_clock, pi, profile, variant)
    samples, accepted, boundaries, counts = [], [], [], []
    for phase, (start, end) in enumerate(zip(cfg['segments'][:-1], cfg['segments'][1:])):
        S = signal(cfg, context, variant, start, y0[4])
        sol = solve_ivp(lambda t, y: eq.rhs(y, S), (start, end), y0,
                        method=settings['method'], jac=lambda t, y: eq.jacobian(y, S),
                        rtol=settings['rtol'], atol=settings['atol'], dense_output=True)
        if not sol.success or sol.t[-1] != end:
            raise RuntimeError(f'{source_clock}/{pi}/{profile}/{context}/{variant}/{solver}: {sol.message}')
        times = np.arange(round(start / cfg['sample_interval']),
                          round(end / cfg['sample_interval']) + 1) * cfg['sample_interval']
        values = sol.sol(times).T; values[0] = y0; values[-1] = sol.y[:, -1]
        if phase:
            boundaries[-1][1] = sol.y[:, 0].copy()
        if phase < len(cfg['segments']) - 2:
            boundaries.append([sol.y[:, -1].copy(), None])
        samples.append((times[1:] if phase else times, values[1:] if phase else values))
        accepted.append((sol.t[1:] if phase else sol.t,
                         sol.y.T[1:] if phase else sol.y.T))
        counts.append(dict(success=bool(sol.success), reached_end=bool(sol.t[-1] == end),
                           nfev=int(sol.nfev), njev=int(sol.njev), nlu=int(sol.nlu)))
        y0 = sol.y[:, -1].copy()
    times = np.concatenate([a for a, _ in samples]); state = np.concatenate([a for _, a in samples])
    internal_times = np.concatenate([a for a, _ in accepted]); internal_state = np.concatenate([a for _, a in accepted])
    signals = np.array([signal(cfg, context, variant, t, y[4]) for t, y in zip(times, state)])
    rhs = np.array([eq.rhs(y, S) for y, S in zip(state, signals)])
    windows = []
    for t in cfg['readout_times']:
        hi, lo = [round(v / cfg['sample_interval']) for v in [t, t - cfg['readout_window']]]
        windows.append((state[hi, 5:7] - state[lo, 5:7]) / cfg['readout_window'])
    roots, root_messages = eq.equilibrium(state[-1, :5])
    return dict(times=times, state=state, internal_times=internal_times,
                internal_state=internal_state, window_GN=np.array(windows),
                signal=signals, rhs=rhs, initial=state[0].copy(),
                boundary_before=np.array([b[0] for b in boundaries]),
                boundary_after=np.array([b[1] for b in boundaries]), **roots), dict(
                    segments=counts, equilibrium=root_messages)


def clean(value):
    if isinstance(value, np.ndarray):
        return clean(value.tolist())
    if isinstance(value, np.generic):
        return clean(value.item())
    if isinstance(value, dict):
        return {key: clean(item) for key, item in value.items()}
    if isinstance(value, (tuple, list)):
        return [clean(item) for item in value]
    if isinstance(value, float) and not np.isfinite(value):
        return None
    return value


def readouts(cfg, initial, cache):
    pairs = context_variants(cfg); P = cfg['populations']; M = len(cfg['solvers'])
    base = (2, M, len(pairs), P, 2); T = len(cfg['readout_times'])
    B = TristableCircuit(cfg['parameters'], cfg['common_signal']).upper_bounds
    scales = np.r_[B, cfg['common_signal']]
    GN = np.empty(base + (T, 2)); states = np.empty(base + (T, 5))
    signals = np.empty(base + (T,)); roots = np.empty(base + (5,))
    root_qualified = np.zeros(base, bool); settled = root_qualified.copy()
    turnover = np.empty(base); max_real = np.empty(base); root_distance = np.empty(base)
    indices = [round(t / cfg['sample_interval']) for t in cfg['readout_times']]
    late = [T - 2, T - 1]
    for ci in range(2):
        for mi, solver in enumerate(cfg['solvers']):
            for cv, (context, variant) in enumerate(pairs):
                for pi in range(P):
                    for fi, profile in enumerate(cfg['profiles']):
                        key = (ci, pi, profile, context, variant, solver)
                        case = cache.readout_case(key) if hasattr(cache, 'readout_case') else cache[key]
                        GN[ci, mi, cv, pi, fi] = case['window_GN'] / B[:2]
                        states[ci, mi, cv, pi, fi] = case['state'][indices, :5] / scales
                        signals[ci, mi, cv, pi, fi] = case['signal'][indices]
                        roots[ci, mi, cv, pi, fi] = case['root_state']
                        root_qualified[ci, mi, cv, pi, fi] = bool(case['root_qualified'])
                        settled[ci, mi, cv, pi, fi] = bool(case['settled'])
                        max_real[ci, mi, cv, pi, fi] = float(case['root_max_real'])
                        root_distance[ci, mi, cv, pi, fi] = float(case['root_distance'])
                        marker = 0 if fi == 0 else 1
                        amount = initial['capacities'][pi, fi] * case['state'][0, marker]
                        turnover[ci, mi, cv, pi, fi] = case['state'][-1, 7 + marker] / amount
    codes = activity_bands(GN[..., 0], GN[..., 1], [1., 1.])
    expected = np.array([1, 0])[None, None, None, None, :, None]
    retained = (codes[..., late] == expected).all(-1)
    normalized_roots = roots / scales
    pairroot_separation = np.sqrt(np.mean((normalized_roots[..., 0, :2] -
                                          normalized_roots[..., 1, :2])**2, -1))
    recovery = np.zeros(base, bool); recovery_distance = np.zeros(base)
    root_native_distance = np.zeros(base)
    source_distance = np.max(abs(states[..., :4] - initial['x'][:, None, None, :, :, None, :] / B), -1)
    for cv, (context, variant) in enumerate(pairs):
        native = pairs.index((context, 'native'))
        late_variant = np.take(states[:, :, cv], late, axis=-2)[..., :4]
        late_native = np.take(states[:, :, native], late, axis=-2)[..., :4]
        recovery_distance[:, :, cv] = np.max(abs(late_variant - late_native), (-2, -1))
        root_native_distance[:, :, cv] = np.max(abs(normalized_roots[:, :, cv] -
                                                   normalized_roots[:, :, native]), -1)
        recovery[:, :, cv] = (settled[:, :, cv] & settled[:, :, native] &
                              (recovery_distance[:, :, cv] <= cfg['limits']['perturbed_recovery']) &
                              (root_native_distance[:, :, cv] <= cfg['limits']['root_match']))
    pair_root_distance = np.max(abs(normalized_roots[..., 0, :] -
                                    normalized_roots[..., 1, :]), -1)
    late_states = np.take(states, late, axis=-2)[..., :4]
    pair_profile_distance = np.max(abs(late_states[..., 0, :, :] -
                                       late_states[..., 1, :, :]), (-2, -1))
    pair_merged = (settled.all(-1) &
                   (pair_root_distance <= cfg['limits']['root_match']) &
                   (pair_profile_distance <= cfg['limits']['perturbed_recovery']))
    context_memory, native_attractor, mix_recovery, RE_reset_recovery = {}, {}, {}, {}
    for context, variants in cfg['variants'].items():
        native = pairs.index((context, 'native'))
        qualified = (retained[:, :, native].all(-1) & settled[:, :, native].all(-1) &
                     (pairroot_separation[:, :, native] >= cfg['limits']['pair_separation']))
        native_attractor[context] = qualified & (turnover[:, :, native] >=
            cfg['limits']['dominant_production_turnover']).all(-1)
        mix_recovery[context] = recovery[:, :, pairs.index((context, 'mix10'))].all(-1)
        if 'RE_reset' in variants:
            RE_reset_recovery[context] = recovery[:, :, pairs.index((context, 'RE_reset'))].all(-1)
        # R/E are part of the intracellular state. Resetting them is a stronger
        # localization test, not a requirement for full-circuit memory.
        required = ['native', 'mix10']
        for variant in required:
            cv = pairs.index((context, variant))
            qualified &= (recovery[:, :, cv].all(-1) &
                          (turnover[:, :, cv] >= cfg['limits']['dominant_production_turnover']).all(-1))
        context_memory[context] = qualified
    pulse_vectors, pulse_contrast, pulse_recovery = {}, {}, {}
    pi_window = cfg['readout_times'].index(cfg['pulse']['end'])
    for context in ['common', 'no_auto']:
        native, pulse = [pairs.index((context, variant)) for variant in ['native', 'pulse']]
        response = GN[:, :, pulse, :, :, pi_window] - GN[:, :, native, :, :, pi_window]
        pulse_vectors[context] = response
        pulse_contrast[context] = np.max(abs(response[..., 0, :] - response[..., 1, :]), -1)
        pulse_recovery[context] = recovery[:, :, pulse].all(-1)
    context_GN_encoded_memory = {context: context_memory[context] & recovered
                                 for context, recovered in RE_reset_recovery.items()}
    conditional = context_memory['common']
    GN_encoded = context_GN_encoded_memory['common']
    with_response = conditional & (pulse_contrast['common'] >= cfg['limits']['response_floor']) & pulse_recovery['common']
    GN_with_response = GN_encoded & (pulse_contrast['common'] >= cfg['limits']['response_floor']) & pulse_recovery['common']
    robust = dict(context_memory={k: v.all(0) for k, v in context_memory.items()},
                  native_attractor={k: v.all(0) for k, v in native_attractor.items()},
                  mix_recovery={k: v.all(0) for k, v in mix_recovery.items()},
                  RE_reset_recovery={k: v.all(0) for k, v in RE_reset_recovery.items()},
                  pair_merged=pair_merged.all(0),
                  conditional_memory=conditional.all(0),
                  conditional_memory_with_response=with_response.all(0),
                  context_GN_encoded_memory={k: v.all(0) for k, v in context_GN_encoded_memory.items()},
                  GN_encoded_memory=GN_encoded.all(0),
                  GN_encoded_memory_with_response=GN_with_response.all(0),
                  pulse_recovery={k: v.all(0) for k, v in pulse_recovery.items()},
                  pulse_resolved={k: (v >= cfg['limits']['response_floor']).all(0)
                                  for k, v in pulse_contrast.items()})
    sensitive = dict(context_memory={k: np.argwhere(v[0] != v[1]).tolist()
                                     for k, v in context_memory.items()},
                     context_GN_encoded_memory={k: np.argwhere(v[0] != v[1]).tolist()
                                                 for k, v in context_GN_encoded_memory.items()},
                     retained=np.argwhere(retained[0] != retained[1]).tolist(),
                     root_qualified=np.argwhere(root_qualified[0] != root_qualified[1]).tolist(),
                     settled=np.argwhere(settled[0] != settled[1]).tolist(),
                     recovered=np.argwhere(recovery[0] != recovery[1]).tolist(),
                     codes=np.argwhere(codes[0] != codes[1]).tolist(),
                     pair_merged=np.argwhere(pair_merged[0] != pair_merged[1]).tolist(),
                     conditional_memory_with_response=np.argwhere(with_response[0] != with_response[1]).tolist())
    return clean(dict(context_variants=[dict(context=c, variant=v) for c, v in pairs],
                      source_dt=initial['source_dt'], solvers=list(cfg['solvers']),
                      profiles=cfg['profiles'], readout_times=cfg['readout_times'], GN=GN,
                      normalized_state=states, signal=signals, codes=codes, root_state=roots,
                      normalized_root=normalized_roots, root_qualified=root_qualified,
                      settled=settled, retained=retained, production_turnover=turnover,
                      turnover=turnover >= cfg['limits']['dominant_production_turnover'],
                      root_max_real=max_real, root_distance=root_distance,
                      pairroot_separation=pairroot_separation, recovered=recovery,
                      pair_root_distance=pair_root_distance,
                      pair_profile_distance=pair_profile_distance, pair_merged=pair_merged,
                      recovery_distance=recovery_distance, root_native_distance=root_native_distance,
                      source_distance=source_distance, context_memory=context_memory,
                      native_attractor=native_attractor, mix_recovery=mix_recovery,
                      RE_reset_recovery=RE_reset_recovery,
                      conditional_memory=conditional,
                      conditional_memory_with_response=with_response,
                      context_GN_encoded_memory=context_GN_encoded_memory,
                      GN_encoded_memory=GN_encoded,
                      GN_encoded_memory_with_response=GN_with_response,
                      pulse_response=pulse_vectors, pulse_contrast=pulse_contrast,
                      pulse_recovery=pulse_recovery, robust=robust,
                      source_sensitive=sensitive,
                      passive_reference=np.exp(-cfg['duration'] * np.array([
                          cfg['parameters']['kdg'], cfg['parameters']['kdn'], cfg['parameters']['kdfr']]))))
