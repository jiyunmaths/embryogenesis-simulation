"""Closed local-ligand recovery after an exactly saved neighbor challenge.

The common time-100 checkpoint includes every physical variable, quadrature,
amount counter and lineage field. Restoration changes adjacency only; the
second birth conservatively maps the full inherited augmented state. There
are no receptor overrides, new fluctuations, washes or counter resets.
"""
from __future__ import annotations

import numpy as np
from scipy.integrate import solve_ivp

from embryo import endogenous_identity as parent


CONTEXTS = ('restore_birth', 'restore_no_birth', 'maintain_birth',
            'maintain_no_birth', 'native_birth', 'native_no_birth')
EXTRA_META = ('recovery_parent_index', 'recovery_GNR_origin', 'recovery_P_origin')


def source_context(context):
    if context not in CONTEXTS:
        raise ValueError('Undeclared recovery context')
    return 'local' if context.startswith('native_') else 'rewired'


def birth_enabled(context):
    if context not in CONTEXTS:
        raise ValueError('Undeclared recovery context')
    return context in ('restore_birth', 'maintain_birth', 'native_birth')


def equations(cfg, meta, context, *, before=False):
    source = source_context(context)
    kind = source if before else ('rewired' if context.startswith('maintain_') else 'local')
    # Equations selects its static geometry once at construction. Choosing a
    # point inside the old challenge interval retains that exact permutation
    # after time100 without modifying kinetics or the old registered clock.
    graph_time = (cfg['rewire_start']+cfg['rewire_end'])/2
    old_cfg = dict(cfg, contexts=['common', 'shared', 'local', 'rewired'])
    return parent.Equations(old_cfg, meta, kind, graph_time)


def validate(cfg):
    if tuple(cfg['contexts']) != CONTEXTS or cfg['segments'] != [100., 125., 200.]:
        raise ValueError('Exactly six declared time100→125→200 suffixes required')
    if cfg['readout_times'] != [100., 150., 200.] or cfg['readout_window'] != 10. or cfg['sample_interval'] != 1.:
        raise ValueError('Original readout windows and clocks required')
    if cfg['division_times'] != [50., 125.] or cfg['rewire_start'] != 75. or cfg['rewire_end'] != 100.:
        raise ValueError('Original birth/challenge clocks required')
    if not (np.array_equal(cfg['division_fractions'], [.45, .55]) and
            np.array_equal(cfg['amount_fractions'], [.5, .5])):
        raise ValueError('Unchanged conservative birth fractions required')
    if list(cfg['solvers']) != ['BDF', 'Radau']:
        raise ValueError('Both independently registered adaptive solvers required')


def checkpoint(data):
    """Extract an accepted augmented checkpoint, never a diagnostic endpoint."""
    p = 'phase2_'; state = np.asarray(data[p+'state'])[-1].copy()
    accepted = np.asarray(data[p+'internal_state'])[-1]
    if not (data[p+'times'][-1] == 100. and data[p+'internal_times'][-1] == 100.
            and float(data['w1_time']) == 100. and np.array_equal(state, accepted)
            and np.array_equal(state, data['w1_state'])):
        raise ValueError('Exact sampled/accepted/readout augmented checkpoint at100 required')
    meta = {key: np.asarray(data[p+key]).copy() for key in parent.META_KEYS}
    n = len(meta['capacities'])
    if state.shape != (16*n,) or not np.isfinite(state).all():
        raise ValueError('Full finite16n checkpoint required')
    meta.update(recovery_parent_index=np.arange(n, dtype=np.int64),
                recovery_GNR_origin=meta['capacities'][:, None]*state[:4*n].reshape(n, 4)[:, :3],
                recovery_P_origin=state[7*n:10*n].reshape(n, 3).copy())
    return state, meta


def prechallenge_window(data):
    """The last ten units before rewiring, reconstructed from saved integrals."""
    times, states = np.asarray(data['phase1_times']), np.asarray(data['phase1_state'])
    n = len(data['phase1_capacities'])
    starts, ends = np.flatnonzero(times == 65.), np.flatnonzero(times == 75.)
    if len(starts) != 1 or len(ends) != 1:
        raise ValueError('Exact65/75pre-challenge integral samples required')
    return ((states[ends[0], 5*n:7*n]-states[starts[0], 5*n:7*n])/10.).reshape(n, 2)


def divide(cfg, state, meta):
    y, children = parent.divide(cfg, state, {key: meta[key] for key in parent.META_KEYS})
    n = len(meta['capacities']); aa = np.tile(cfg['amount_fractions'], n)
    children.update(recovery_parent_index=np.repeat(meta['recovery_parent_index'], 2),
        recovery_GNR_origin=np.repeat(meta['recovery_GNR_origin'], 2, axis=0)*aa[:, None],
        recovery_P_origin=np.repeat(meta['recovery_P_origin'], 2, axis=0)*aa[:, None])
    return y, children


def solve_case(cfg, data, context, solver, *, probe=False):
    validate(cfg)
    if solver not in cfg['solvers']:
        raise ValueError('Undeclared solver')
    y, meta = checkpoint(data)
    if len(y) != 32*cfg['cells']:
        raise ValueError('The prefix must include the original first birth')
    out = dict(checkpoint_state=y.copy(), checkpoint_accepted_state=data['phase2_internal_state'][-1].copy(),
        checkpoint_GN100=data['w1_GN'].copy(), prechallenge_GN75=prechallenge_window(data),
        checkpoint_source_context=np.array(source_context(context)),
        source_GNRE=data['source_GNRE'].copy(), source_F=data['source_F'].copy(),
        source_capacities=data['source_capacities'].copy(), readout_times=np.asarray(cfg['readout_times']),
        context=np.array(context))
    for key, value in meta.items(): out['checkpoint_'+key] = np.asarray(value).copy()
    out.update(w0_time=np.array(100.), w0_phase_index=np.array(2), w0_GN=data['w1_GN'].copy(),
               w0_GNRE=data['w1_GNRE'].copy(), w0_F=data['w1_F'].copy(), w0_state=y.copy(),
               w0_signal=data['w1_signal'].copy())
    for key, value in meta.items(): out['w0_'+key] = np.asarray(value).copy()
    previous = equations(cfg, meta, context, before=True); parts = []
    diagnostics = []
    for phase, (start, end) in enumerate(zip(cfg['segments'][:-1], cfg['segments'][1:]), 3):
        before, before_meta = y.copy(), parent._meta_copy(meta)
        birth = phase == 4 and birth_enabled(context)
        if birth: y, meta = divide(cfg, y, meta)
        else: y, meta = y.copy(), parent._meta_copy(meta)
        eq = equations(cfg, meta, context)
        b = f'boundary{phase-1}_'
        kind = ('division' if birth else 'restore_native_graph' if phase == 3 and context.startswith('restore_')
                else 'maintain_rewired_graph' if phase == 3 and context.startswith('maintain_') else 'identity')
        out.update({b+'time': np.array(start), b+'state_before': before, b+'state_after': y.copy(),
                    b+'kind': np.array(kind), b+'signal_before': previous.signal(before),
                    b+'signal_after': eq.signal(y), b+'flow_before': previous.flow(before), b+'flow_after': eq.flow(y)})
        for key, value in before_meta.items(): out[b+key+'_before'] = value
        for key, value in meta.items(): out[b+key+'_after'] = np.asarray(value).copy()
        initial_y = y.copy(); v = cfg['solvers'][solver]
        sol = solve_ivp(eq.rhs, (start, end), initial_y, method=v['method'], jac=eq.jacobian,
                        rtol=v['rtol'], atol=v['atol'], dense_output=True)
        if not sol.success or sol.t[-1] != end:
            raise RuntimeError(f'{context}/{solver}/phase{phase}: {sol.message}')
        times = np.arange(round(start/cfg['sample_interval']), round(end/cfg['sample_interval'])+1)*cfg['sample_interval']
        values = sol.sol(times).T; values[0] = initial_y; values[-1] = sol.y[:, -1]
        pre = f'phase{phase}_'; flows = np.stack([eq.flow(z) for z in values])
        out.update({pre+'times': times, pre+'state': values, pre+'internal_times': sol.t,
                    pre+'internal_state': sol.y.T, pre+'initial': initial_y,
                    pre+'rhs': np.stack([eq.rhs(t, z) for t, z in zip(times, values)]),
                    pre+'signal': np.stack([eq.signal(z) for z in values]), pre+'flow': flows,
                    pre+'transport_rate': flows*eq.V[None, :],
                    pre+'physical_upper': parent.invariant_bounds(eq, initial_y),
                    pre+'jacobian_probe_present': np.array(probe)})
        if probe: out[pre+'physical_jacobian'] = eq.jacobian(start, initial_y)[:5*eq.n, :5*eq.n].toarray()
        for key, value in meta.items(): out[pre+key] = np.asarray(value).copy()
        for key, value in eq.geometry.items(): out[pre+'geometry_'+key] = np.asarray(value).copy()
        parts.append((times, values, parent._meta_copy(meta), eq))
        diagnostics.append(dict(phase=phase, success=bool(sol.success), reached_end=bool(sol.t[-1] == end),
                                cells=eq.n, nfev=int(sol.nfev), njev=int(sol.njev), nlu=int(sol.nlu)))
        y, previous = sol.y[:, -1].copy(), eq
    times, values, meta, eq = parts[-1]; n = eq.n
    for wi, time in enumerate(cfg['readout_times'][1:], 1):
        hi = round((time-times[0])/cfg['sample_interval'])
        lo = round((time-cfg['readout_window']-times[0])/cfg['sample_interval'])
        GN = ((values[hi, 5*n:7*n]-values[lo, 5*n:7*n])/cfg['readout_window']).reshape(n, 2)
        pre = f'w{wi}_'
        out.update({pre+'time': np.array(time), pre+'phase_index': np.array(4), pre+'GN': GN,
                    pre+'GNRE': values[hi, :4*n].reshape(n, 4).copy(), pre+'F': values[hi, 4*n:5*n].copy(),
                    pre+'state': values[hi].copy(), pre+'signal': eq.signal(values[hi])})
        for key, value in meta.items(): out[pre+key] = np.asarray(value).copy()
    return out, dict(segments=diagnostics)
