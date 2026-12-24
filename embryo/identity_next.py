"""Bounded continuations of qualified growing-identity checkpoints.

This module deliberately does not generate another formation cohort. Reception
can follow a recorded ligand history while endogenous ligand and every physical
amount counter continue to evolve. Replay is a receptor-input intervention,
not replacement, addition or washing of physical ligand. Births copy physical
concentrations and split all cumulative and origin amounts by capacity.
"""
from __future__ import annotations

from dataclasses import dataclass
import re

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicHermiteSpline
from scipy.sparse import bmat, coo_matrix

from embryo import growing_identity_challenge as held
from embryo import identity_common_garden as garden
from embryo.noise_formation import ligand_production
from embryo.tristable import _hill_derivative


_MARKER = re.compile(r'(?:marker_amount|production_origin)[0-9]+$')


def _amount_key(key):
    return key in held.AMOUNT_META_KEYS or _MARKER.fullmatch(key) is not None


def validate_checkpoint(state, meta):
    """Accept full, inherited bookkeeping; forbid silent unknown metadata loss."""
    state = np.asarray(state)
    if not set(held.META_KEYS).issubset(meta):
        raise ValueError('A full native checkpoint with inherited signed budgets is required')
    V = np.asarray(meta['capacities'])
    n = len(V)
    if state.shape != (16*n,) or not np.isfinite(state).all():
        raise ValueError('A finite complete16n state is required')
    if V.ndim != 1 or not np.isfinite(V).all() or np.any(V <= 0):
        raise ValueError('Positive finite capacities required')
    for key, raw in meta.items():
        value = np.asarray(raw)
        if key not in held.META_KEYS and key not in ('challenge_parent_index', 'replay_index') and not _amount_key(key):
            raise ValueError(f'Unknown metadata must not be silently lost: {key}')
        shape = (n, 3) if _amount_key(key) and key != 'F_origin' else (n,)
        if value.shape != shape:
            raise ValueError(f'Incorrect inherited metadata shape: {key}')
        if value.dtype.kind not in 'US' and not np.isfinite(value).all():
            raise ValueError(f'Nonfinite inherited metadata: {key}')
    if np.any(np.asarray(meta['projection_amount']) < 0):
        raise ValueError('Projection amounts cannot be negative')
    return n


def checkpoint_from_case(data, time):
    """Extract an exact accepted endpoint, choosing the post-event side.

    A sampled interior state is never promoted to a resumable checkpoint. At a
    shared endpoint the later phase carries the post-event origins/lineage.
    """
    candidates = []
    for key in data:
        match = re.fullmatch(r'phase([0-9]+)_internal_times', key)
        if match is None:
            continue
        phase = int(match.group(1)); p = f'phase{phase}_'
        times = np.asarray(data[key]); states = np.asarray(data[p+'internal_state'])
        if not len(times) or states.ndim != 2 or states.shape[0] != len(times):
            raise ValueError('Malformed accepted checkpoint trajectory')
        for index in (0, len(times)-1):
            if times[index] == time:
                candidates.append((phase, index, p, states[index]))
    if not candidates:
        raise ValueError('Only exact accepted phase endpoints may be resumed')
    phase, index, p, state = max(candidates, key=lambda row: row[0])
    meta = {}
    for key in data:
        if key.startswith(p):
            name = key[len(p):]
            if name in held.META_KEYS or name in ('challenge_parent_index', 'replay_index') or _amount_key(name):
                meta[name] = np.asarray(data[key]).copy()
    validate_checkpoint(state, meta)
    sampled_times = np.asarray(data[p+'times'])
    indices = np.flatnonzero(sampled_times == time)
    if len(indices) != 1 or not np.array_equal(data[p+'state'][indices[0]], state):
        raise ValueError('Saved sampled and accepted endpoint states disagree')
    return dict(time=float(time), state=np.asarray(state).copy(),
                accepted_state=np.asarray(state).copy(), meta=meta,
                source_phase=phase, source_endpoint_index=index)


@dataclass(frozen=True)
class LigandReplay:
    """Nonnegative C1 Hermite interpolation of accepted donor F and dF/dt.

    No extrapolation or silent clipping is permitted. Interpolation can be
    coarsened by retaining every second accepted donor knot for a registered
    replay-resolution comparison; the resulting signal remains an explicitly
    different approximation to the same donor history.
    """
    times: np.ndarray
    values: np.ndarray
    derivatives: np.ndarray

    def __post_init__(self):
        t, f, d = (np.asarray(value, float).copy() for value in
                   (self.times, self.values, self.derivatives))
        if t.ndim != 1 or len(t) < 2 or not np.isfinite(t).all() or not np.all(np.diff(t) > 0):
            raise ValueError('Strictly increasing finite donor times required')
        if f.ndim != 2 or d.shape != f.shape or f.shape[0] != len(t) or f.shape[1] < 1:
            raise ValueError('Aligned time-by-cell donor values and derivatives required')
        if not np.isfinite(f).all() or not np.isfinite(d).all() or np.any(f < 0):
            raise ValueError('Finite nonnegative donor ligand required')
        spline = CubicHermiteSpline(t, f, d, axis=0, extrapolate=False)
        # Check true cubic minima, including interior derivative roots; checking
        # only saved samples would miss a nonphysical interpolation undershoot.
        minimum = float(np.min(f))
        for interval, width in enumerate(np.diff(t)):
            for cell in range(f.shape[1]):
                coefficients = spline.c[:, interval, cell]
                roots = np.roots([3*coefficients[0], 2*coefficients[1], coefficients[2]])
                for root in roots:
                    if abs(root.imag) <= 1e-12 and 0 < root.real < width:
                        minimum = min(minimum, float(np.polyval(coefficients, root.real)))
        if minimum < 0:
            raise ValueError('Hermite interpolation creates negative physical reception; no clipping allowed')
        for name, value in (('times', t), ('values', f), ('derivatives', d)):
            value.flags.writeable = False
            object.__setattr__(self, name, value)
        object.__setattr__(self, '_spline', spline)

    def __call__(self, time, indices=None):
        time = float(time)
        if not np.isfinite(time) or time < self.times[0] or time > self.times[-1]:
            raise ValueError('Replay extrapolation is forbidden')
        value = np.asarray(self._spline(time)).copy()
        if indices is not None:
            indices = np.asarray(indices)
            if indices.dtype.kind not in 'iu' or np.any(indices < 0) or np.any(indices >= value.size):
                raise ValueError('Replay lineage indices must identify donor channels')
            value = value[indices]
        if not np.isfinite(value).all() or np.any(value < 0):
            raise FloatingPointError('Invalid replay input')
        return value

    def coarsened(self, stride=2):
        if not isinstance(stride, int) or stride < 1:
            raise ValueError('A positive integer replay-knot stride is required')
        indices = np.unique(np.r_[np.arange(0, len(self.times), stride), len(self.times)-1])
        return LigandReplay(self.times[indices], self.values[indices], self.derivatives[indices])


def replay_from_case(cfg, data, start, end, context=None):
    """Use accepted donor knots and recomputed full endogenous ligand rates.

    A single constant-dimension phase is required. No interpolation crosses a
    birth, pulse event, counter reset or network change.
    """
    context = str(np.asarray(data['context'])) if context is None else context
    candidates = []
    for key in data:
        match = re.fullmatch(r'phase([0-9]+)_internal_times', key)
        if match:
            p = f'phase{match.group(1)}_'; t = np.asarray(data[key])
            if t[0] == start and t[-1] == end:
                candidates.append(p)
    if len(candidates) != 1:
        raise ValueError('Replay requires exactly one complete constant-dimension donor phase')
    p = candidates[0]; times = np.asarray(data[p+'internal_times'])
    states = np.asarray(data[p+'internal_state'])
    source = checkpoint_from_case(data, start); meta = source['meta']
    eq = held.Equations(cfg, meta, context)
    n = eq.n
    derivatives = np.stack([eq.rhs(float(t), state)[4*n:5*n] for t, state in zip(times, states)])
    return LigandReplay(times, states[:, 4*n:5*n], derivatives)


def divide_concentrations(cfg, state, meta):
    """Arbitrary-generation conservative birth without lineage-string truncation."""
    n = validate_checkpoint(state, meta)
    fractions = np.asarray(cfg['division_fractions'], float)
    if not np.array_equal(fractions, [.45, .55]):
        raise ValueError('The fixed concentration-copy capacity fractions are required')
    ff = np.tile(fractions, n); s, d = held.slices(n), held.slices(2*n)
    result = np.empty(32*n, dtype=np.result_type(state, float))
    for key, width in (('x', 4), ('F', 1), ('quad', 2)):
        result[d[key]] = np.repeat(np.asarray(state)[s[key]].reshape(n, width), 2, axis=0).ravel()
    for key, width in (('production', 3), ('degradation', 3), ('F_production', 1), ('F_degradation', 1), ('transport', 1)):
        result[d[key]] = (np.repeat(np.asarray(state)[s[key]].reshape(n, width), 2, axis=0)*ff[:, None]).ravel()
    children = {}
    for key, value in meta.items():
        value = np.asarray(value)
        if _amount_key(key):
            children[key] = np.repeat(value, 2, axis=0)*ff.reshape((-1,)+(1,)*(value.ndim-1))
        elif key == 'capacities':
            children[key] = np.repeat(value, 2)*ff
        elif key == 'parent_index':
            children[key] = np.repeat(np.arange(n, dtype=np.int64), 2)
        elif key == 'generation':
            children[key] = np.repeat(value, 2)+1
        elif key == 'path':
            children[key] = np.asarray([str(path)+str(child) for path in value for child in range(2)])
        else:
            children[key] = np.repeat(value, 2, axis=0)
    validate_checkpoint(result, children)
    return result, children


def mark_origin(state, meta, time):
    """Add an amount/production origin without changing any existing counters."""
    if not float(time).is_integer() or time < 0:
        raise ValueError('Registered nonnegative integer marker times required')
    suffix = str(int(time))
    if 'marker_amount'+suffix in meta or 'production_origin'+suffix in meta:
        raise ValueError('An inherited amount origin cannot be overwritten')
    n = validate_checkpoint(state, meta)
    meta['marker_amount'+suffix] = meta['capacities'][:, None]*np.asarray(state)[:4*n].reshape(n, 4)[:, :3]
    meta['production_origin'+suffix] = np.asarray(state)[7*n:10*n].reshape(n, 3).copy()


class Equations(held.Equations):
    """Native physical ligand dynamics with an explicitly separate receptor input."""
    def __init__(self, cfg, meta, context, *, replay=None, gain=1., offset=0., target_mask=None):
        validate_checkpoint(np.zeros(16*len(meta['capacities'])), meta)
        super().__init__(cfg, meta, context)
        if not np.isfinite([gain, offset]).all() or gain < 0 or offset < 0:
            raise ValueError('Finite nonnegative reception gain and offset required')
        self.replay = replay
        self.alpha = np.ones(self.n)
        self.target = np.zeros(self.n, bool) if target_mask is None else np.asarray(target_mask, bool).copy()
        if self.target.shape != (self.n,):
            raise ValueError('Aligned explicit receptor target mask required')
        self.alpha[self.target] = gain
        self.beta = np.zeros(self.n)
        self.beta[self.target] = offset
        self.replay_index = np.asarray(meta.get('replay_index', np.arange(self.n)), dtype=np.int64)
        if replay is not None:
            replay(replay.times[0], self.replay_index)

    def signal(self, state, time=None):
        if self.replay is None:
            value = self.natural_signal(state)
        else:
            if time is None:
                raise ValueError('Replay reception requires an explicit physical time')
            value = self.replay(time, self.replay_index)
        return self.alpha*value+self.beta

    def rhs(self, time, state):
        return self.rhs_with_signal(time, state, self.signal(state, time))

    def rhs_with_signal(self, time, state, signal):
        out = garden.Equations.rhs(self, time, state, signal)
        flow = self.flow(state)
        out[4*self.n:5*self.n] += flow
        out[15*self.n:16*self.n] = self.V*flow
        return out

    def jacobian(self, time, state, signal_override=None):
        n, p, l = self.n, self.p, self.l
        S = self.signal(state, time) if signal_override is None else np.asarray(signal_override)
        base = garden.Equations.jacobian(self, time, state, S).tocoo()
        rows, cols, data = [base.row], [base.col], [base.data]
        def add(r, c, v):
            rows.append(np.asarray(r).ravel()); cols.append(np.asarray(c).ravel()); data.append(np.asarray(v).ravel())
        index = np.arange(n); x = np.asarray(state)[:4*n].reshape(n, 4)
        if self.replay is None and signal_override is None:
            E, R = x[:, 3], x[:, 2]
            add(4*index+3, 4*n+index,
                self.alpha*p['va']*R*p['Kd']/(S+p['Kd'])**2*(1-E)/(p['Ka']+1-E))
        if self.context == 'shared':
            qp = l['vsf']*_hill_derivative(x[:, 1], l['Kaf'], l['z'])
            rank = np.broadcast_to((self.V/self.V.sum()*qp)[None, :], (n, n))
            ii, jj = np.indices((n, n))
            add(4*n+ii, 4*jj+1, rank)
            add(4*n+index, 4*index+1, -qp)
            add(15*n+ii, 4*jj+1, self.V[:, None]*rank)
            add(15*n+index, 4*index+1, -self.V*qp)
        else:
            ii, jj = np.nonzero(self.L)
            add(4*n+ii, 4*n+jj, self.L[ii, jj])
            add(15*n+ii, 4*n+jj, self.V[ii]*self.L[ii, jj])
        result = coo_matrix((np.concatenate(data), (np.concatenate(rows), np.concatenate(cols))),
                            shape=(self.size, self.size)).tocsc()
        result.sum_duplicates(); result.eliminate_zeros()
        return result


class OneWayEquations:
    """Joint donor/recipient ODE with no interpolation or receiver-to-donor edge.

    The recipient occupies the first block. The donor remains native and may
    have fewer cells after a recipient birth. ``replay_index`` maps each
    current recipient descendant to an unchanged donor channel.
    """
    def __init__(self, receiver, donor):
        self.receiver, self.donor = receiver, donor
        self.size = receiver.size+donor.size
        indices = np.asarray(receiver.replay_index)
        if indices.shape != (receiver.n,) or np.any(indices < 0) or np.any(indices >= donor.n):
            raise ValueError('Each recipient descendant requires a valid donor channel')
        self.indices = indices.copy()

    def signal(self, donor_state):
        return self.receiver.alpha*self.donor.natural_signal(donor_state)[self.indices]+self.receiver.beta

    def rhs(self, time, state):
        r, d = state[:self.receiver.size], state[self.receiver.size:]
        return np.r_[self.receiver.rhs_with_signal(time, r, self.signal(d)), self.donor.rhs(time, d)]

    def jacobian(self, time, state):
        r, d = state[:self.receiver.size], state[self.receiver.size:]
        S = self.signal(d); eq = self.receiver; p = eq.p
        x = np.asarray(r)[:4*eq.n].reshape(eq.n, 4); E, R = x[:, 3], x[:, 2]
        derivative = eq.alpha*p['va']*R*p['Kd']/(S+p['Kd'])**2*(1-E)/(p['Ka']+1-E)
        cross = coo_matrix((derivative, (4*np.arange(eq.n)+3, 4*self.donor.n+self.indices)),
                           shape=(eq.size, self.donor.size)).tocsc()
        return bmat([[eq.jacobian(time, r, signal_override=S), cross],
                     [None, self.donor.jacobian(time, d)]], format='csc')


def solve_extension(cfg, source, *, segments, context, solver, readout_times,
                    target_parent=-1, donor=None, replay=None, replay_indices=None,
                    division_times=(), cue_interval=None, cue_factor=1., cue_offset=0.,
                    marker_times=(), sample_interval=1., readout_window=10., probe=False):
    """Continue a native checkpoint without hidden formation or state resets.

    Every event must be an explicit segment boundary. A readout at an event is
    the just-completed, pre-event endpoint, while the next phase retains the
    exact post-event state and metadata. Target lineage is the original assay's
    challenge_parent_index, not the current array position.
    """
    y = np.asarray(source['state']).copy(); meta = held.meta_copy(source['meta'])
    n = validate_checkpoint(y, meta)
    if not np.array_equal(y, source['accepted_state']):
        raise ValueError('Only exact accepted native checkpoints may be resumed')
    donor_y, donor_meta, donor_eq = None, None, None
    if donor is not None:
        if replay is not None:
            raise ValueError('Use one-way dynamic donor or interpolated replay, not both')
        donor_y = np.asarray(donor['state']).copy(); donor_meta = held.meta_copy(donor['meta'])
        validate_checkpoint(donor_y, donor_meta)
        if not np.array_equal(donor_y, donor['accepted_state']):
            raise ValueError('A dynamic donor must also be an exact accepted native checkpoint')
    segments = np.asarray(segments, float); readout_times = np.asarray(readout_times, float)
    if segments.ndim != 1 or len(segments) < 2 or not np.isfinite(segments).all() or not np.all(np.diff(segments) > 0):
        raise ValueError('Increasing finite segment boundaries required')
    if source.get('time', segments[0]) != segments[0]:
        raise ValueError('Continuation clock must equal the native checkpoint time')
    if donor is not None and donor.get('time', segments[0]) != segments[0]:
        raise ValueError('Donor and recipient checkpoint clocks must match')
    if context not in held.CONTEXTS or solver not in cfg['solvers']:
        raise ValueError('Declared physical context and independent solver required')
    if sample_interval <= 0 or readout_window <= 0 or not np.isfinite([sample_interval, readout_window]).all():
        raise ValueError('Positive finite observation spacing/window required')
    clocks = [*segments, *readout_times, readout_window]
    if not all(abs(t/sample_interval-round(t/sample_interval)) < 1e-9 for t in clocks):
        raise ValueError('All observation/event clocks must align to the sample interval')
    if np.any(np.diff(readout_times) <= 0) or np.any(readout_times > segments[-1]) or np.any(readout_times-readout_window < segments[0]):
        raise ValueError('Increasing in-range readout windows required')
    divisions, markers = set(division_times), set(marker_times)
    if not divisions.issubset(set(segments[:-1])) or not markers.issubset(set(segments[:-1])):
        raise ValueError('Every birth and marker must be an explicit segment-start event')
    if cue_interval is not None:
        if len(cue_interval) != 2 or not cue_interval[0] < cue_interval[1]:
            raise ValueError('An ordered reception interval required')
        if not set(cue_interval).issubset(set(segments)):
            raise ValueError('Cue boundaries must be explicit segment events')
    if not isinstance(target_parent, (int, np.integer)) or target_parent < -1:
        raise ValueError('A declared lineage target or -1 is required')
    if replay is not None or donor is not None:
        if replay is not None and (replay.times[0] > segments[0] or replay.times[-1] < segments[-1]):
            raise ValueError('Replay must cover the full declared continuation')
        if replay_indices is not None:
            if 'replay_index' in meta:
                raise ValueError('Inherited replay mapping cannot be overwritten')
            indices = np.asarray(replay_indices)
            if indices.shape != (n,) or indices.dtype.kind not in 'iu':
                raise ValueError('One integer donor channel per native cell required')
            meta['replay_index'] = indices.copy()
        elif 'replay_index' not in meta:
            meta['replay_index'] = np.arange(n, dtype=np.int64)
        if replay is not None:
            replay(segments[0], meta['replay_index'])
        else:
            donor_eq = Equations(cfg, donor_meta, context)
            if np.any(meta['replay_index'] < 0) or np.any(meta['replay_index'] >= donor_eq.n):
                raise ValueError('Invalid native donor channel mapping')
    elif replay_indices is not None:
        raise ValueError('Replay indices require a replay intervention')
    if target_parent >= 0 and not np.any(np.asarray(meta.get('challenge_parent_index', np.arange(n))) == target_parent):
        raise ValueError('The declared target lineage is absent')
    out = dict(checkpoint_time=np.array(segments[0]), checkpoint_state=y.copy(),
               checkpoint_accepted_state=y.copy(), context=np.array(context), solver=np.array(solver),
               receptor=np.array('donor' if donor is not None else 'replay' if replay is not None else 'native'),
               readout_times=readout_times.copy(), target_parent=np.array(target_parent))
    for key, value in meta.items():
        out['checkpoint_'+key] = np.asarray(value).copy()
    if donor is not None:
        out['d_checkpoint_state'] = donor_y.copy()
        out['d_checkpoint_accepted_state'] = donor_y.copy()
        out['d_checkpoint_time'] = np.array(segments[0])
        for key, value in donor_meta.items(): out['d_checkpoint_'+key] = value.copy()
    parts, diagnostics = [], []
    previous_eq = None
    for phase, (start, end) in enumerate(zip(segments[:-1], segments[1:])):
        before, before_meta = y.copy(), held.meta_copy(meta)
        before_donor = None if donor is None else donor_y.copy()
        birth = start in divisions
        if birth:
            y, meta = divide_concentrations(cfg, y, meta)
        if start in markers:
            mark_origin(y, meta, start)
        family = np.asarray(meta.get('challenge_parent_index', np.arange(len(meta['capacities']))))
        target = family == target_parent if target_parent >= 0 else np.zeros(len(family), bool)
        active = cue_interval is not None and cue_interval[0] <= start < cue_interval[1]
        eq = Equations(cfg, meta, context, replay=replay, gain=cue_factor if active else 1.,
                       offset=cue_offset if active else 0., target_mask=target)
        ode = eq if donor is None else OneWayEquations(eq, donor_eq)
        current_signal = eq.signal(y, start) if donor is None else ode.signal(donor_y)
        b = f'boundary{phase}_'
        out.update({b+'time': np.array(start), b+'state_before': before, b+'state_after': y.copy(),
                    b+'kind': np.array('division' if birth else 'identity'),
                    b+'natural_signal_after': eq.natural_signal(y), b+'signal_after': current_signal})
        if previous_eq is not None:
            out[b+'signal_before'] = (previous_eq.signal(before, start) if donor is None else
                                      previous_eq.alpha*donor_eq.natural_signal(donor_y)[previous_eq.replay_index]+previous_eq.beta)
            out[b+'natural_signal_before'] = previous_eq.natural_signal(before)
        for key, value in before_meta.items(): out[b+key+'_before'] = value.copy()
        for key, value in meta.items(): out[b+key+'_after'] = value.copy()
        if donor is not None:
            out['d_'+b+'time'] = np.array(start)
            out['d_'+b+'state_before'] = before_donor.copy()
            out['d_'+b+'state_after'] = donor_y.copy()
            out['d_'+b+'kind'] = np.array('identity')
            for key, value in donor_meta.items():
                out['d_'+b+key+'_before'] = value.copy(); out['d_'+b+key+'_after'] = value.copy()
        initial = y.copy(); numerical = cfg['solvers'][solver]
        full_initial = initial if donor is None else np.r_[initial, donor_y]
        sol = solve_ivp(ode.rhs, (start, end), full_initial, method=numerical['method'], jac=ode.jacobian,
                        rtol=numerical['rtol'], atol=numerical['atol'], dense_output=True)
        if not sol.success or sol.t[-1] != end:
            raise RuntimeError(f'Extension/{context}/{solver}/phase{phase}: {sol.message}')
        times = np.arange(round(start/sample_interval), round(end/sample_interval)+1)*sample_interval
        full_values = sol.sol(times).T; full_values[0] = full_initial; full_values[-1] = sol.y[:, -1]
        values, internal = full_values[:, :eq.size], sol.y[:eq.size].T
        donor_values = None if donor is None else full_values[:, eq.size:]
        if not np.isfinite(values).all() or not np.isfinite(sol.y).all():
            raise FloatingPointError('Nonfinite accepted or sampled extension state')
        for states in (values, internal):
            if np.min(states[:, :5*eq.n]) < -cfg['limits']['physical_box'] or np.max(states[:, :4*eq.n].reshape(-1, eq.n, 4)[:, :, 3]) > 1+cfg['limits']['physical_box']:
                raise FloatingPointError('Extension physical state left its declared box')
        p = f'phase{phase}_'; flows = np.stack([eq.flow(z) for z in values])
        out.update({p+'times': times, p+'state': values, p+'internal_times': sol.t,
                    p+'internal_state': internal, p+'initial': initial,
                    p+'rhs': np.stack([ode.rhs(t, z)[:eq.size] for t, z in zip(times, full_values)]),
                    p+'natural_signal': values[:, 4*eq.n:5*eq.n].copy(),
                    p+'signal': np.stack([eq.signal(z, t) for t, z in zip(times, values)]) if donor is None else np.stack([ode.signal(z) for z in donor_values]),
                    p+'flow': flows, p+'transport_rate': flows*eq.V[None, :],
                    p+'alpha': eq.alpha.copy(), p+'target': eq.target.copy(),
                    p+'beta': eq.beta.copy(),
                    p+'physical_upper': held.invariant_bounds(eq, initial),
                    p+'jacobian_probe_present': np.array(probe)})
        if probe:
            out[p+'physical_jacobian'] = (eq.jacobian(start, initial) if donor is None else
                                          eq.jacobian(start, initial, signal_override=ode.signal(donor_y)))[:5*eq.n, :5*eq.n].toarray()
        for key, value in meta.items(): out[p+key] = value.copy()
        for key, value in eq.geometry.items(): out[p+'geometry_'+key] = np.asarray(value).copy()
        if donor is not None:
            dp = 'd_'+p; nd = donor_eq.n
            for states in (donor_values, sol.y[eq.size:].T):
                if np.min(states[:, :5*nd]) < -cfg['limits']['physical_box'] or np.max(states[:, :4*nd].reshape(-1, nd, 4)[:, :, 3]) > 1+cfg['limits']['physical_box']:
                    raise FloatingPointError('Donor physical state left its declared box')
            out.update({dp+'times': times.copy(), dp+'state': donor_values.copy(),
                        dp+'internal_times': sol.t.copy(), dp+'internal_state': sol.y[eq.size:].T.copy(),
                        dp+'initial': donor_y.copy(), dp+'signal': donor_values[:, 4*nd:5*nd].copy(),
                        dp+'natural_signal': donor_values[:, 4*nd:5*nd].copy(),
                        dp+'rhs': np.stack([donor_eq.rhs(t, z) for t, z in zip(times, donor_values)]),
                        dp+'flow': np.stack([donor_eq.flow(z) for z in donor_values]),
                        dp+'transport_rate': np.stack([donor_eq.V*donor_eq.flow(z) for z in donor_values])})
            for key, value in donor_meta.items(): out[dp+key] = value.copy()
            for key, value in donor_eq.geometry.items(): out[dp+'geometry_'+key] = np.asarray(value).copy()
        parts.append((times, values, held.meta_copy(meta), eq, donor_values))
        diagnostics.append(dict(phase=phase, success=bool(sol.success), reached_end=bool(sol.t[-1] == end),
                                cells=eq.n, nfev=int(sol.nfev), njev=int(sol.njev), nlu=int(sol.nlu)))
        y, previous_eq = sol.y[:eq.size, -1].copy(), eq
        if donor is not None: donor_y = sol.y[eq.size:, -1].copy()
    for wi, time in enumerate(readout_times):
        phase = int(np.searchsorted(segments[1:], time, side='left'))
        times, values, meta, eq, donor_values = parts[phase]; n = eq.n
        lo = round((time-readout_window-times[0])/sample_interval); hi = round((time-times[0])/sample_interval)
        if lo < 0:
            raise ValueError('A readout window cannot cross an event')
        GN = ((values[hi, 5*n:7*n]-values[lo, 5*n:7*n])/readout_window).reshape(n, 2)
        out.update({f'w{wi}_time': np.array(time), f'w{wi}_phase_index': np.array(phase),
                    f'w{wi}_GN': GN, f'w{wi}_GNRE': values[hi, :4*n].reshape(n, 4).copy(),
                    f'w{wi}_F': values[hi, 4*n:5*n].copy(), f'w{wi}_state': values[hi].copy(),
                    f'w{wi}_signal': eq.signal(values[hi], time) if donor is None else eq.alpha*donor_eq.natural_signal(donor_values[hi])[eq.replay_index]+eq.beta,
                    f'w{wi}_natural_signal': eq.natural_signal(values[hi]),
                    f'w{wi}_target': eq.target.copy()})
        for key, value in meta.items(): out[f'w{wi}_{key}'] = value.copy()
        if donor is not None:
            nd = donor_eq.n
            dGN = ((donor_values[hi, 5*nd:7*nd]-donor_values[lo, 5*nd:7*nd])/readout_window).reshape(nd, 2)
            out.update({f'd_w{wi}_time': np.array(time), f'd_w{wi}_GN': dGN,
                        f'd_w{wi}_GNRE': donor_values[hi, :4*nd].reshape(nd, 4).copy(),
                        f'd_w{wi}_F': donor_values[hi, 4*nd:5*nd].copy(),
                        f'd_w{wi}_state': donor_values[hi].copy()})
            for key, value in donor_meta.items(): out[f'd_w{wi}_{key}'] = value.copy()
    return out, dict(segments=diagnostics)
