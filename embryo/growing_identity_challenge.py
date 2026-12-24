"""Full endogenous ligand dynamics during a local cue and a second cleavage.

The noisy prefix is supplied as a complete accepted time-100 checkpoint. This
module never washes chemistry or discards its signed stochastic/projection
amounts. Both births use concentration copying, unlike the older mature-memory
equal-gene-amount assay. Reception changes no physical ligand budget.
"""
from __future__ import annotations

import numpy as np
from scipy.integrate import solve_ivp
from scipy.sparse import coo_matrix

from embryo import identity_common_garden as garden
from embryo.growing_local_transport import conservative_flow, ring_geometry
from embryo.noise_formation import ligand_production
from embryo.tristable import _hill_derivative


META_KEYS = ('capacities', 'ancestor', 'path', 'parent_index', 'generation',
             'GNR_origin', 'F_origin', 'noise_amount', 'projection_amount')
AMOUNT_META_KEYS = ('GNR_origin', 'F_origin', 'noise_amount', 'projection_amount',
                    'marker_amount100', 'production_origin100',
                    'marker_amount125', 'production_origin125',
                    'marker_amount150', 'production_origin150')
CONTEXTS = ('shared', 'local')
COUNTS = ('undivided', 'growing')
CUES = ('sham', 'pulse')


def slices(n):
    return dict(garden.slices(n), transport=slice(15*n, 16*n))


def meta_copy(meta):
    return {key: np.asarray(value).copy() for key, value in meta.items()}


def initialize(x, F, capacities=None):
    """Initialize once at time zero; keep signed EM budget offsets separate."""
    y, meta = garden.initialize(x, F, capacities)
    n = len(meta['capacities'])
    meta.update(noise_amount=np.zeros((n, 3)), projection_amount=np.zeros((n, 3)))
    return np.r_[y, np.zeros(n)], meta


def validate(cfg):
    if tuple(cfg['contexts']) != CONTEXTS or tuple(cfg['counts']) != COUNTS or tuple(cfg['cues']) != CUES:
        raise ValueError('Exactly shared/local, undivided/growing and sham/pulse arms required')
    if (cfg['division_times'] != [50., 125.] or cfg['segments'] != [100., 125., 150., 200.]
            or cfg['pulse_start'] != 100. or cfg['pulse_end'] != 150.
            or cfg['duration'] != 200. or cfg['pulse_factor'] != .25):
        raise ValueError('The fixed two-birth, one-pulse clock and amplitude are required')
    if not np.array_equal(cfg['division_fractions'], [.45, .55]):
        raise ValueError('Concentration-copy asymmetric-capacity birth is required')
    if cfg['readout_times'] != [150., 175., 200.] or cfg['readout_window'] != 10. or cfg['sample_interval'] != 1.:
        raise ValueError('The three declared ten-unit suffix windows are required')
    if list(cfg['solvers']) != ['BDF', 'Radau']:
        raise ValueError('Both independent adaptive solvers are required')
    if not isinstance(cfg['cells'], (int, np.integer)) or cfg['cells'] < 3:
        raise ValueError('At least three original compartments required')
    if not np.isfinite(cfg['diffusivity']) or cfg['diffusivity'] < 0:
        raise ValueError('Nonnegative finite local diffusivity required')
    # Limits are registered inputs, not silent implementation defaults.
    for key in ('physical_box', 'shared_spread'):
        if not np.isfinite(cfg['limits'][key]) or cfg['limits'][key] < 0:
            raise ValueError('Explicit nonnegative registered numerical limits required')


def _validate_meta(y, meta):
    n = len(np.asarray(meta['capacities']))
    if np.asarray(y).shape != (16*n,) or not np.isfinite(y).all():
        raise ValueError('A finite full16n augmented state is required')
    if not set(META_KEYS).issubset(meta):
        raise ValueError('All lineage and inherited stochastic budget fields are required')
    if not (np.isfinite(meta['capacities']).all() and (np.asarray(meta['capacities']) > 0).all()):
        raise ValueError('Positive finite capacities required')
    for key, value in meta.items():
        value = np.asarray(value)
        shape = (n, 3) if key in AMOUNT_META_KEYS and key != 'F_origin' else (n,)
        if value.shape != shape:
            raise ValueError(f'Incorrect lineage/amount metadata shape: {key}')
        if value.dtype.kind not in 'US' and not np.isfinite(value).all():
            raise ValueError(f'Nonfinite checkpoint metadata: {key}')
    if (np.asarray(meta['projection_amount']) < 0).any():
        raise ValueError('GNR nonnegativity projection amounts cannot be negative')
    return n


def divide_concentrations(cfg, state, meta):
    """Copy concentrations and split every amount/origin in capacity fractions."""
    n = _validate_meta(state, meta)
    f = np.asarray(cfg['division_fractions'], float)
    if not np.array_equal(f, [.45, .55]):
        raise ValueError('Fixed conservative daughter fractions required')
    known = set(META_KEYS) | set(AMOUNT_META_KEYS) | {'challenge_parent_index'}
    if not set(meta).issubset(known):
        raise ValueError('Unknown metadata may not be silently lost at a birth')
    ff = np.tile(f, n); nn = 2*n
    s, d = slices(n), slices(nn)
    out = np.empty(16*nn, dtype=np.result_type(state, float))
    out[d['x']] = np.repeat(np.asarray(state)[s['x']].reshape(n, 4), 2, axis=0).ravel()
    out[d['F']] = np.repeat(np.asarray(state)[s['F']], 2)
    out[d['quad']] = np.repeat(np.asarray(state)[s['quad']].reshape(n, 2), 2, axis=0).ravel()
    for key in ('production', 'degradation'):
        out[d[key]] = (np.repeat(np.asarray(state)[s[key]].reshape(n, 3), 2, axis=0)*ff[:, None]).ravel()
    for key in ('F_production', 'F_degradation', 'transport'):
        out[d[key]] = np.repeat(np.asarray(state)[s[key]], 2)*ff
    children = {}
    for key, value in meta.items():
        if key in AMOUNT_META_KEYS:
            children[key] = np.repeat(value, 2, axis=0)*ff.reshape((-1,)+(1,)*(np.ndim(value)-1))
        elif key == 'capacities': children[key] = np.repeat(value, 2)*ff
        elif key == 'parent_index': children[key] = np.repeat(np.arange(n, dtype=np.int64), 2)
        elif key == 'generation': children[key] = np.repeat(value, 2)+1
        elif key == 'path':
            children[key] = np.asarray([str(path)+str(child) for path in value for child in range(2)], dtype='U2')
        else: children[key] = np.repeat(value, 2, axis=0)
    _validate_meta(out, children)
    return out, children


class Equations(garden.Equations):
    """16n dynamics with exact reception derivative and signed ligand exchange."""
    def __init__(self, cfg, meta, context, target_parent=-1, pulse_active=False):
        if context not in CONTEXTS:
            raise ValueError('Undeclared ligand context')
        super().__init__(cfg, meta)
        self.size, self.context = 16*self.n, context
        self.geometry = ring_geometry(self.V, cfg['diffusivity'] if context == 'local' else 0.)
        self.geometry['kind'] = np.array('ring' if context == 'local' else 'shared_pool')
        self.geometry['order'] = np.arange(self.n, dtype=np.int64)
        self.L = self.geometry['laplacian']
        if not isinstance(target_parent, (int, np.integer)) or target_parent < -1:
            raise ValueError('Integer current-cell target index or -1 is required')
        family = np.asarray(meta.get('challenge_parent_index', np.arange(self.n)))
        self.target = family == target_parent if target_parent >= 0 else np.zeros(self.n, bool)
        if target_parent >= 0 and not self.target.any():
            raise ValueError('The target cannot be absent from its inherited lineage')
        self.alpha = np.ones(self.n)
        if pulse_active: self.alpha[self.target] = cfg['pulse_factor']

    def natural_signal(self, state):
        return np.asarray(state)[4*self.n:5*self.n].copy()

    def signal(self, state):
        return self.alpha*self.natural_signal(state)

    def flow(self, state):
        if self.context == 'shared':
            q = ligand_production(self.l, np.asarray(state)[:4*self.n].reshape(self.n, 4)[:, 1])
            return self.V@q/self.V.sum()-q
        # Paired face differences conserve exchange and keep a uniform field
        # exactly uniform, avoiding matrix-row cancellation at unequal widths.
        return conservative_flow(np.asarray(state)[4*self.n:5*self.n], self.V,
                                 self.geometry['edge_conductances'])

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
        index = np.arange(n); x = np.asarray(state)[:4*n].reshape(n, 4)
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
        out = coo_matrix((np.concatenate(data), (np.concatenate(rows), np.concatenate(cols))),
                         shape=(self.size, self.size)).tocsc()
        out.sum_duplicates(); out.eliminate_zeros()
        return out


def balance_residuals(state, meta):
    """Exact signed EM offsets remain in all later deterministic budgets."""
    z = np.asarray(state); V = np.asarray(meta['capacities']); n = len(V)
    shape = z.shape[:-1]; x = z[..., :4*n].reshape(shape+(n, 4))
    P, D = z[..., 7*n:10*n].reshape(shape+(n, 3)), z[..., 10*n:13*n].reshape(shape+(n, 3))
    gene = V[:, None]*x[..., :3]-meta['GNR_origin']-P+D-meta['noise_amount']-meta['projection_amount']
    ligand = V*z[..., 4*n:5*n]-meta['F_origin']-z[..., 13*n:14*n]+z[..., 14*n:15*n]-z[..., 15*n:16*n]
    return gene, ligand


def invariant_bounds(eq, initial_state):
    x = np.asarray(initial_state)[:4*eq.n].reshape(eq.n, 4)
    upper = np.maximum(x, eq.B[None, :]); upper[:, 3] = 1.
    F_upper = max(float(np.max(initial_state[4*eq.n:5*eq.n])),
                  float(np.max(ligand_production(eq.l, upper[:, 1])/eq.l['kdf'])))
    return np.r_[upper.ravel(), np.full(eq.n, F_upper)]


def prefix_reference(cfg, context, count, solver):
    """Nonuniform manufactured noise-free prefix, independent of new outcomes.

    The checkerboard formula is registered before use; it is not a fitted
    formation preparation. Both adaptive methods integrate its full amounts.
    """
    validate(cfg)
    if context not in CONTEXTS or count not in COUNTS or solver not in cfg['solvers']:
        raise ValueError('Undeclared manufactured reference arm')
    n = cfg['cells']; wave = 1+.2*(-1.)**np.arange(n)
    x = np.asarray(cfg['initial_cell'])[None, :]*wave[:, None]
    F = cfg['initial_ligand']*(wave if context == 'local' else np.ones(n))
    y, meta = initialize(x, F)
    out = dict(initial_state=y.copy(), initial_GNRE=x.copy(), initial_F=F.copy(),
               context=np.array(context), population=np.array(count), solver=np.array(solver))
    for key, value in meta.items(): out['initial_'+key] = value.copy()
    previous = None; diagnostic = []; last = None
    for phase, (start, end) in enumerate(((0., 50.), (50., 100.))):
        if phase:
            before, before_meta = y.copy(), meta_copy(meta)
            if count == 'growing': y, meta = divide_concentrations(cfg, y, meta)
            b = 'boundary0_'
            out.update({b+'time': np.array(start), b+'state_before': before, b+'state_after': y.copy(),
                        b+'kind': np.array('division' if count == 'growing' else 'identity')})
            for key, value in before_meta.items(): out[b+key+'_before'] = value.copy()
            for key, value in meta.items(): out[b+key+'_after'] = value.copy()
        eq = Equations(cfg, meta, context); numerical = cfg['solvers'][solver]; initial_y = y.copy()
        sol = solve_ivp(eq.rhs, (start, end), y, method=numerical['method'], jac=eq.jacobian,
                        rtol=numerical['rtol'], atol=numerical['atol'], dense_output=True)
        if not sol.success or sol.t[-1] != end:
            raise RuntimeError(f'Manufactured prefix/{context}/{count}/{solver}/{phase}: {sol.message}')
        times = np.arange(round(start/cfg['sample_interval']), round(end/cfg['sample_interval'])+1)*cfg['sample_interval']
        values = sol.sol(times).T; values[0] = initial_y; values[-1] = sol.y[:, -1]
        if not np.isfinite(values).all() or not np.isfinite(sol.y).all():
            raise FloatingPointError('Nonfinite manufactured accepted/sample state')
        p = f'phase{phase}_'
        out.update({p+'times': times, p+'state': values, p+'internal_times': sol.t,
                    p+'internal_state': sol.y.T, p+'initial': initial_y,
                    p+'rhs': np.stack([eq.rhs(t, z) for t, z in zip(times, values)]),
                    p+'natural_signal': values[:, 4*eq.n:5*eq.n].copy(),
                    p+'signal': values[:, 4*eq.n:5*eq.n].copy(),
                    p+'flow': np.stack([eq.flow(z) for z in values]),
                    p+'physical_upper': invariant_bounds(eq, initial_y)})
        for key, value in meta.items(): out[p+key] = value.copy()
        for key, value in eq.geometry.items(): out[p+'geometry_'+key] = np.asarray(value).copy()
        diagnostic.append(dict(phase=phase, success=bool(sol.success), reached_end=bool(sol.t[-1] == end),
                               cells=eq.n, nfev=int(sol.nfev), njev=int(sol.njev), nlu=int(sol.nlu)))
        y, previous, last = sol.y[:, -1].copy(), eq, (times, values)
    out['checkpoint_state'] = y.copy(); out['checkpoint_accepted_state'] = sol.y[:, -1].copy()
    for key, value in meta.items(): out['checkpoint_'+key] = value.copy()
    times, values = last; n = previous.n
    for time in (90., 100.):
        hi, lo = round(time-times[0]), round(time-10.-times[0])
        out[f'GN{int(time)}'] = ((values[hi, 5*n:7*n]-values[lo, 5*n:7*n])/10.).reshape(n, 2)
    return out, dict(segments=diagnostic)


def checkpoint(data):
    """Accept a complete physical augmented state, never a diagnostic endpoint."""
    y = np.asarray(data['state']).copy(); accepted = np.asarray(data['accepted_state'])
    meta = meta_copy(data['meta']); n = _validate_meta(y, meta)
    if not np.array_equal(y, accepted):
        raise ValueError('Sampled and accepted time-100 augmented checkpoints differ')
    for key in ('GN90', 'GN100'):
        if np.asarray(data[key]).shape != (n, 2) or not np.isfinite(data[key]).all():
            raise ValueError('Both finite pre-cue GN windows are required')
    if 'challenge_parent_index' in meta:
        raise ValueError('A prefix must not silently preselect the challenge lineage')
    meta['challenge_parent_index'] = np.arange(n, dtype=np.int64)
    _mark_origin(y, meta, 100)
    return y, meta


def _mark_origin(state, meta, time):
    n = len(meta['capacities'])
    meta[f'marker_amount{time}'] = meta['capacities'][:, None]*state[:4*n].reshape(n, 4)[:, :3]
    meta[f'production_origin{time}'] = state[7*n:10*n].reshape(n, 3).copy()


def solve_case(cfg, source, task, *, probe=False):
    """Three independent adaptive phases, with exact births and cue withdrawal."""
    validate(cfg)
    context, count, cue, solver = (task[key] for key in ('context', 'population', 'cue', 'solver'))
    if context not in CONTEXTS or count not in COUNTS or cue not in CUES or solver not in cfg['solvers']:
        raise ValueError('Undeclared scientific or numerical arm')
    target = task['target_parent']; y, meta = checkpoint(source)
    expected = cfg['cells']*(2 if count == 'growing' else 1)
    if len(meta['capacities']) != expected:
        raise ValueError('The prefix count must match the first-birth arm')
    if target < -1 or target >= expected:
        raise ValueError('Target must be a current cell index at100 or -1')
    if not np.array_equal(meta['generation'], np.full(expected, 1 if count == 'growing' else 0)):
        raise ValueError('The first-birth generation must be represented exactly')
    if context == 'shared' and np.ptp(y[4*expected:5*expected]) > cfg['limits']['shared_spread']:
        raise ValueError('Shared ligand requires a uniform-F checkpoint, without averaging')
    out = dict(checkpoint_state=y.copy(), checkpoint_accepted_state=np.asarray(source['accepted_state']).copy(),
        checkpoint_GN90=np.asarray(source['GN90']).copy(), checkpoint_GN100=np.asarray(source['GN100']).copy(),
        context=np.array(context), population=np.array(count), cue=np.array(cue),
        target_parent=np.array(target), readout_times=np.asarray(cfg['readout_times']))
    for key, value in meta.items(): out['checkpoint_'+key] = value.copy()
    before_eq = Equations(cfg, meta, context, target, False)
    parts, diagnostics = [], []
    for phase, (start, end) in enumerate(zip(cfg['segments'][:-1], cfg['segments'][1:])):
        before, before_meta = y.copy(), meta_copy(meta)
        birth = start == 125. and count == 'growing'
        if birth: y, meta = divide_concentrations(cfg, y, meta)
        else: y, meta = y.copy(), meta_copy(meta)
        if start in (125., 150.): _mark_origin(y, meta, int(start))
        active = cue == 'pulse' and start < cfg['pulse_end']
        eq = Equations(cfg, meta, context, target, active)
        b = f'boundary{phase}_'
        kind = ('pulse_start' if phase == 0 and cue == 'pulse' else 'division' if birth
                else 'pulse_withdrawal' if start == 150. and cue == 'pulse' else 'identity')
        out.update({b+'time': np.array(start), b+'state_before': before, b+'state_after': y.copy(),
                    b+'kind': np.array(kind), b+'signal_before': before_eq.signal(before),
                    b+'signal_after': eq.signal(y), b+'natural_signal_before': before_eq.natural_signal(before),
                    b+'natural_signal_after': eq.natural_signal(y),
                    b+'flow_before': before_eq.flow(before), b+'flow_after': eq.flow(y)})
        for key, value in before_meta.items(): out[b+key+'_before'] = value.copy()
        for key, value in meta.items(): out[b+key+'_after'] = value.copy()
        initial_y = y.copy(); numerical = cfg['solvers'][solver]
        sol = solve_ivp(eq.rhs, (start, end), initial_y, method=numerical['method'], jac=eq.jacobian,
                        rtol=numerical['rtol'], atol=numerical['atol'], dense_output=True)
        if not sol.success or sol.t[-1] != end:
            raise RuntimeError(f'{task.get("key", "case")}/phase{phase}: {sol.message}')
        times = np.arange(round(start/cfg['sample_interval']), round(end/cfg['sample_interval'])+1)*cfg['sample_interval']
        values = sol.sol(times).T; values[0] = initial_y; values[-1] = sol.y[:, -1]
        if not np.isfinite(values).all() or not np.isfinite(sol.y).all():
            raise FloatingPointError('Nonfinite sampled or accepted full augmented state')
        tol = cfg['limits']['physical_box']
        for states in (values, sol.y.T):
            physical = states[:, :5*eq.n]
            if physical.min() < -tol or (states[:, :4*eq.n].reshape(-1, eq.n, 4)[:, :, 3] > 1+tol).any():
                raise FloatingPointError('Accepted physical state left its declared box')
        p = f'phase{phase}_'; flows = np.stack([eq.flow(z) for z in values])
        out.update({p+'times': times, p+'state': values, p+'internal_times': sol.t,
                    p+'internal_state': sol.y.T, p+'rhs': np.stack([eq.rhs(t, z) for t, z in zip(times, values)]),
                    p+'signal': np.stack([eq.signal(z) for z in values]),
                    p+'natural_signal': values[:, 4*eq.n:5*eq.n].copy(),
                    p+'alpha': eq.alpha.copy(), p+'target': eq.target.copy(), p+'flow': flows,
                    p+'transport_rate': flows*eq.V[None, :], p+'initial': initial_y,
                    p+'physical_upper': invariant_bounds(eq, initial_y), p+'jacobian_probe_present': np.array(probe)})
        if probe: out[p+'physical_jacobian'] = eq.jacobian(start, initial_y)[:5*eq.n, :5*eq.n].toarray()
        for key, value in meta.items(): out[p+key] = value.copy()
        for key, value in eq.geometry.items(): out[p+'geometry_'+key] = np.asarray(value).copy()
        parts.append((times, values, meta_copy(meta), eq))
        diagnostics.append(dict(phase=phase, success=bool(sol.success), reached_end=bool(sol.t[-1] == end),
                                cells=eq.n, nfev=int(sol.nfev), njev=int(sol.njev), nlu=int(sol.nlu)))
        y, before_eq = sol.y[:, -1].copy(), eq
    for wi, time in enumerate(cfg['readout_times']):
        phase = int(np.searchsorted(cfg['segments'][1:], time, side='left'))
        times, values, meta, eq = parts[phase]; n = eq.n
        hi = round((time-times[0])/cfg['sample_interval']); lo = round((time-cfg['readout_window']-times[0])/cfg['sample_interval'])
        if lo < 0: raise ValueError('A readout window cannot cross an event')
        GN = ((values[hi, 5*n:7*n]-values[lo, 5*n:7*n])/cfg['readout_window']).reshape(n, 2)
        out.update({f'w{wi}_time': np.array(time), f'w{wi}_phase_index': np.array(phase), f'w{wi}_GN': GN,
                    f'w{wi}_GNRE': values[hi, :4*n].reshape(n, 4).copy(), f'w{wi}_F': values[hi, 4*n:5*n].copy(),
                    f'w{wi}_state': values[hi].copy(), f'w{wi}_signal': eq.signal(values[hi]),
                    f'w{wi}_natural_signal': eq.natural_signal(values[hi]), f'w{wi}_target': eq.target.copy()})
        for key, value in meta.items(): out[f'w{wi}_{key}'] = value.copy()
    return out, dict(segments=diagnostics)
