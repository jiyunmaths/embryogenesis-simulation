"""All-cell continuation with fully endogenous population ligand reception.

This extends the frozen common-garden 15n bookkeeping with n signed net
ligand-exchange amounts. The local geometry is a declared one-dimensional
periodic compartment ring. Rewiring changes adjacency, never physical state
or cell indices. The common control retains isolated, unperceived shadow F.
"""
from __future__ import annotations

import numpy as np
from scipy.integrate import solve_ivp
from scipy.sparse import coo_matrix

from embryo import identity_common_garden as garden
from embryo.growing_local_transport import ring_geometry
from embryo.noise_formation import ligand_production
from embryo.tristable import _hill_derivative


META_KEYS = ('capacities', 'ancestor', 'path', 'parent_index', 'generation',
             'GNR_origin', 'F_origin')


def validate(cfg):
    if cfg['contexts'] != ['common', 'shared', 'local', 'rewired'] or cfg['counts'] != ['undivided', 'divided']:
        raise ValueError('Four declared reception contexts and two count arms required')
    if list(cfg['solvers']) != ['BDF', 'Radau']:
        raise ValueError('Both declared adaptive solvers required')
    n = cfg['cells']
    if not isinstance(n, (int, np.integer)) or n < 3:
        raise ValueError('At least three declared source ancestors required')
    permutation = np.asarray(cfg['permutation'])
    if not (permutation.shape == (n,) and np.issubdtype(permutation.dtype, np.integer)
            and np.array_equal(np.sort(permutation), np.arange(n))):
        raise ValueError('One fixed permutation of all source ancestors required')
    expected = [0., cfg['division_times'][0], cfg['rewire_start'], cfg['rewire_end'],
                cfg['division_times'][1], cfg['duration']]
    if cfg['segments'] != expected or not np.all(np.isfinite(expected)) or not np.all(np.diff(expected) > 0):
        raise ValueError('Two births and two separate rewiring boundaries required')
    f, a = np.asarray(cfg['division_fractions']), np.asarray(cfg['amount_fractions'])
    if not (np.array_equal(f, [.45, .55]) and np.array_equal(a, [.5, .5])):
        raise ValueError('Declared equal-amount asymmetric-capacity division required')
    if not (np.isfinite(cfg['common_signal']) and cfg['common_signal'] > 0
            and np.isfinite(cfg['diffusivity']) and cfg['diffusivity'] >= 0
            and cfg['ligand_parameters']['kdf'] > 0):
        raise ValueError('Finite positive signal/decay and nonnegative diffusivity required')
    step, window, times = cfg['sample_interval'], cfg['readout_window'], cfg['readout_times']
    if not (np.isfinite([step, window, *times]).all() and step > 0 and window > 0
            and len(times) == 4 and times == sorted(set(times))
            and times[0] >= window and times[-1] == cfg['duration']
            and all(np.isclose(t/step, round(t/step), rtol=0, atol=1e-10)
                    for t in [*expected, *times, window])):
        raise ValueError('Four aligned finite observation clocks/windows required')
    for time in times:
        phase = int(np.searchsorted(expected[1:], time, side='left'))
        if time-window < expected[phase]-1e-12:
            raise ValueError('A G/N window may not cross an event boundary')


def slices(n):
    return dict(garden.slices(n), transport=slice(15*n, 16*n))


def initialize(x, F, capacities=None):
    """No wash or clipping; only new measurement counters begin at zero."""
    y, meta = garden.initialize(x, F, capacities)
    return np.r_[y, np.zeros(len(meta['capacities']))], meta


def divide(cfg, state, meta):
    n = len(meta['capacities'])
    state = np.asarray(state)
    if state.shape != (16*n,):
        raise ValueError('16n state and lineage dimensions disagree at birth')
    y, children = garden.divide(cfg, state[:15*n], meta)
    T = np.repeat(state[15*n:16*n], 2)*np.tile(cfg['division_fractions'], n)
    return np.r_[y, T], children


def geometry(cfg, meta, context, time):
    """Matrices use original cell indices; face arrays use saved order."""
    V = np.asarray(meta['capacities']); n = len(V)
    order = np.arange(n)
    active = context == 'rewired' and cfg['rewire_start'] <= time < cfg['rewire_end']
    if active:
        order = np.concatenate([np.flatnonzero(np.asarray(meta['ancestor']) == a)
                                for a in cfg['permutation']])
        if not np.array_equal(np.sort(order), np.arange(n)):
            raise ValueError('Rewiring requires every declared ancestral family')
    local = context in ('local', 'rewired')
    raw = ring_geometry(V[order], cfg['diffusivity'] if local else 0.)
    K, L = np.zeros((n, n)), np.zeros((n, n))
    K[np.ix_(order, order)] = raw['K']
    L[np.ix_(order, order)] = raw['laplacian']
    return dict(order=order, K=K, laplacian=L,
                kind=np.array('ring' if local else 'shared_pool' if context == 'shared' else 'isolated'),
                **{key: value for key, value in raw.items() if key not in ('K', 'laplacian')})


class Equations(garden.Equations):
    """Sparse analytic 16n system with dynamically evaluated ligand input."""
    def __init__(self, cfg, meta, context='common', time=0.):
        if context not in cfg['contexts']:
            raise ValueError('Undeclared ligand-reception context')
        super().__init__(cfg, meta)
        self.size = 16*self.n
        self.context = context
        self.geometry = geometry(cfg, meta, context, time)
        self.L = self.geometry['laplacian']

    def signal(self, state):
        return (np.full(self.n, self.cfg['common_signal']) if self.context == 'common'
                else np.asarray(state)[4*self.n:5*self.n].copy())

    def flow(self, state):
        n = self.n
        if self.context == 'common':
            return np.zeros(n)
        if self.context == 'shared':
            q = ligand_production(self.l, np.asarray(state)[:4*n].reshape(n, 4)[:, 1])
            return (self.V@q)/self.V.sum()-q
        return self.L@np.asarray(state)[4*n:5*n]

    def rhs(self, time, state):
        out = super().rhs(time, state, self.signal(state))
        flow = self.flow(state)
        out[4*self.n:5*self.n] += flow
        out[15*self.n:16*self.n] = self.V*flow
        return out

    def jacobian(self, time, state):
        n, p, l = self.n, self.p, self.l
        S = self.signal(state)
        base = super().jacobian(time, state, S).tocoo()
        rows, cols, data = [base.row], [base.col], [base.data]
        def add(r, c, v):
            rows.append(np.asarray(r).ravel()); cols.append(np.asarray(c).ravel()); data.append(np.asarray(v).ravel())
        index = np.arange(n)
        x = np.asarray(state)[:4*n].reshape(n, 4)
        if self.context != 'common':
            E, R = x[:, 3], x[:, 2]
            add(4*index+3, 4*n+index,
                p['va']*R*p['Kd']/(S+p['Kd'])**2*(1-E)/(p['Ka']+1-E))
        if self.context == 'shared':
            qp = l['vsf']*_hill_derivative(x[:, 1], l['Kaf'], l['z'])
            rank = np.broadcast_to((self.V/self.V.sum()*qp)[None, :], (n, n))
            ii, jj = np.indices((n, n))
            add(4*n+ii, 4*jj+1, rank)
            add(4*n+index, 4*index+1, -qp)
            add(15*n+ii, 4*jj+1, self.V[:, None]*rank)
            add(15*n+index, 4*index+1, -self.V*qp)
        elif self.context in ('local', 'rewired'):
            ii, jj = np.nonzero(self.L)
            add(4*n+ii, 4*n+jj, self.L[ii, jj])
            add(15*n+ii, 4*n+jj, self.V[ii]*self.L[ii, jj])
        J = coo_matrix((np.concatenate(data), (np.concatenate(rows), np.concatenate(cols))),
                       shape=(self.size, self.size)).tocsc()
        J.sum_duplicates(); J.eliminate_zeros()
        return J


def physical_scales(eq):
    return garden.physical_scales(eq)


def invariant_bounds(eq, initial_state):
    """Global ligand bound is essential: exchange can exceed a cell's own source."""
    x = np.asarray(initial_state)[:4*eq.n].reshape(eq.n, 4)
    upper = np.maximum(x, eq.B[None, :]); upper[:, 3] = 1.
    F_upper = max(float(np.max(initial_state[4*eq.n:5*eq.n])),
                  float(np.max(ligand_production(eq.l, upper[:, 1])/eq.l['kdf'])))
    return np.r_[upper.ravel(), np.full(eq.n, F_upper)]


def _meta_copy(meta):
    return {key: np.asarray(value).copy() for key, value in meta.items()}


def solve_case(cfg, initial, ci, pi, context, count, solver):
    """Five smooth solves with exact physical birth and adjacency event maps.

    At an event, the ending phase stores the left-side graph and the next phase
    stores the right-side graph. G/N windows ending at 100 use the left side.
    Natural reception is evaluated from each current ODE state, never frozen
    at a phase midpoint. The midpoint selects only the prescribed adjacency.
    """
    validate(cfg)
    if count not in cfg['counts'] or solver not in cfg['solvers'] or context not in cfg['contexts']:
        raise ValueError('Undeclared continuation arm or solver')
    x, F = np.asarray(initial['x'][ci, pi]), np.asarray(initial['F'][ci, pi])
    y, meta = initialize(x, F, initial.get('capacities'))
    if len(x) != cfg['cells']:
        raise ValueError('Every declared source ancestor must enter continuation')
    if context == 'shared' and np.ptp(y[4*len(x):5*len(x)]) > cfg.get('limits', {}).get('shared_spread', 1e-12):
        raise ValueError('Shared-pool source must lie on the uniform-F manifold; no averaging allowed')
    out = dict(source_GNRE=x.copy(), source_F=y[4*len(x):5*len(x)].copy(),
               source_capacities=meta['capacities'].copy(), readout_times=np.asarray(cfg['readout_times']))
    parts, diagnostics = [], []
    previous = None
    for phase, (start, end) in enumerate(zip(cfg['segments'][:-1], cfg['segments'][1:])):
        before_y, before_meta = y.copy(), _meta_copy(meta)
        birth = phase > 0 and count == 'divided' and start in cfg['division_times']
        if birth:
            y, meta = divide(cfg, y, meta)
        else:
            y, meta = y.copy(), _meta_copy(meta)
        eq = Equations(cfg, meta, context, (start+end)/2)
        if phase:
            b = f'boundary{phase-1}_'
            kind = ('division' if birth else 'rewire_start' if context == 'rewired' and start == cfg['rewire_start']
                    else 'rewire_end' if context == 'rewired' and start == cfg['rewire_end'] else 'identity')
            out.update({b+'time': np.array(start), b+'state_before': before_y, b+'state_after': y.copy(),
                        b+'kind': np.array(kind), b+'signal_before': previous.signal(before_y),
                        b+'signal_after': eq.signal(y), b+'flow_before': previous.flow(before_y),
                        b+'flow_after': eq.flow(y)})
            for key, value in before_meta.items(): out[b+key+'_before'] = value
            for key, value in meta.items(): out[b+key+'_after'] = np.asarray(value).copy()
        initial_y = y.copy(); v = cfg['solvers'][solver]
        sol = solve_ivp(eq.rhs, (start, end), initial_y, method=v['method'], jac=eq.jacobian,
                        rtol=v['rtol'], atol=v['atol'], dense_output=True)
        if not sol.success or sol.t[-1] != end:
            raise RuntimeError(f'{ci}/{pi}/{context}/{count}/{solver}/phase{phase}: {sol.message}')
        times = np.arange(round(start/cfg['sample_interval']), round(end/cfg['sample_interval'])+1)*cfg['sample_interval']
        values = sol.sol(times).T; values[0] = initial_y; values[-1] = sol.y[:, -1]
        prefix = f'phase{phase}_'
        flows = np.stack([eq.flow(z) for z in values])
        out.update({prefix+'times': times, prefix+'state': values,
                    prefix+'internal_times': sol.t, prefix+'internal_state': sol.y.T,
                    prefix+'rhs': np.stack([eq.rhs(t, z) for t, z in zip(times, values)]),
                    prefix+'signal': np.stack([eq.signal(z) for z in values]),
                    prefix+'flow': flows, prefix+'transport_rate': flows*eq.V[None, :],
                    prefix+'initial': initial_y, prefix+'physical_upper': invariant_bounds(eq, initial_y),
                    prefix+'jacobian_probe_present': np.array(ci == 0 and pi == 0)})
        if ci == 0 and pi == 0:
            out[prefix+'physical_jacobian'] = eq.jacobian(start, initial_y)[:5*eq.n, :5*eq.n].toarray()
        for key, value in meta.items(): out[prefix+key] = np.asarray(value).copy()
        for key, value in eq.geometry.items(): out[prefix+'geometry_'+key] = np.asarray(value).copy()
        parts.append((times, values, _meta_copy(meta), eq))
        diagnostics.append(dict(phase=phase, success=bool(sol.success), reached_end=bool(sol.t[-1] == end),
                                cells=eq.n, nfev=int(sol.nfev), njev=int(sol.njev), nlu=int(sol.nlu)))
        y, previous = sol.y[:, -1].copy(), eq
    for wi, time in enumerate(cfg['readout_times']):
        phase = int(np.searchsorted(cfg['segments'][1:], time, side='left'))
        times, values, meta, eq = parts[phase]; n = eq.n
        hi = round((time-times[0])/cfg['sample_interval'])
        lo = round((time-cfg['readout_window']-times[0])/cfg['sample_interval'])
        GN = ((values[hi, 5*n:7*n]-values[lo, 5*n:7*n])/cfg['readout_window']).reshape(n, 2)
        out.update({f'w{wi}_time': np.array(time), f'w{wi}_phase_index': np.array(phase),
                    f'w{wi}_GN': GN, f'w{wi}_GNRE': values[hi, :4*n].reshape(n, 4).copy(),
                    f'w{wi}_F': values[hi, 4*n:5*n].copy(), f'w{wi}_state': values[hi].copy(),
                    f'w{wi}_signal': eq.signal(values[hi])})
        for key, value in meta.items(): out[f'w{wi}_{key}'] = np.asarray(value).copy()
    return out, dict(segments=diagnostics)
