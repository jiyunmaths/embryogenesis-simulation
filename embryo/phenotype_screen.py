"""Frozen acute-production and perceived-signal screens in full/QS coordinates.

These are explicit assay adapters, not germline-genotype simulations. Every
intervention starts with the same actual source amounts. Signal offsets alter
the input read by N/G; they add no ligand to the extracellular stock. The
quasi-steady (QS) reduction uses the unnormalized physical response H^-1 diag(q)
and explicitly replaces the source ligand with its equilibrium projection.
Nothing here advances geometry, models biological maturation, or clips state.
"""
from copy import deepcopy

import numpy as np
from scipy.integrate import solve_ivp

from .regulatory_response import network, THRESHOLDS


VARIANTS = ('Radau_original', 'BDF_original', 'Radau_tighter', 'BDF_tighter')
MODES = ('full', 'quasisteady')


def _case(case, config):
    case = deepcopy(case)
    if not isinstance(case.get('name'), str) or not case['name']:
        raise ValueError('A named, explicit acute intervention is required')
    for key in ('q_factor', 'g_factor', 'n_factor'):
        value = float(case.get(key, 1.))
        if not np.isfinite(value) or value < 0:
            raise ValueError('Production factors must be finite and nonnegative')
        case[key] = value
    phases = case.get('segments', [dict(duration=config['duration'])])
    if not phases:
        raise ValueError('At least one exact assay phase is required')
    out = []
    for phase in phases:
        duration = float(phase['duration'])
        scale = float(phase.get('signal_scale', 1.))
        offset = float(phase.get('signal_offset', 0.))
        if not np.isfinite([duration, scale, offset]).all() or duration <= 0 or min(scale, offset) < 0:
            raise ValueError('Positive phase durations and nonnegative perceived inputs required')
        out.append(dict(duration=duration, signal_scale=scale, signal_offset=offset))
    case['segments'] = out
    return case


def equations(snapshot, case, mode, phase):
    """Return analytic RHS/Jacobian plus immutable geometry for one phase.

    Full state order is [VN, VG, EF, P, B, U]. QS state order is [VN, VG];
    its reconstructed EF is an algebraic output and has no dynamic stock budget.
    """
    if mode not in MODES:
        raise ValueError('Select full or quasisteady ligand explicitly')
    m = network(snapshot)
    n, v, E = m.n, m.volumes, m.capacities
    if m.m != n or not np.array_equal(m.sites, np.arange(n)):
        raise ValueError('One extracellular compartment per cell required')
    q = m.secretion*float(case.get('q_factor', 1.))
    gf, nf = (float(case.get(k, 1.)) for k in ('g_factor', 'n_factor'))
    s, offset = float(phase.get('signal_scale', 1.)), float(phase.get('signal_offset', 0.))
    if not np.isfinite(np.r_[q, gf, nf, s, offset]).all() or min(q.min(), gf, nf, s, offset) < 0:
        raise ValueError('Nonnegative finite intervention coefficients required')
    alpha, K, tg, tf = (m.parameters[k] for k in ('alpha', 'K', 'tau_g', 'tau_f'))
    loss = m.bulk_decay*E + m.uptake
    H = np.diag(loss) + m.length_squared*m.laplacian
    W = np.linalg.solve(H, np.diag(q))
    if not np.isfinite(W).all():
        raise ValueError('Finite steady-response kernel required')
    size = 3*n+3 if mode == 'full' else 2*n
    ix = np.arange(n)

    def unpack(state):
        state = np.asarray(state, float)
        if state.shape != (size,) or not np.isfinite(state).all():
            raise ValueError('Finite state with the declared coordinate layout required')
        N, G = state[:n]/v, state[n:2*n]/v
        F = state[2*n:3*n]/E if mode == 'full' else W@N
        return N, G, F, s*(F+offset)

    def rhs(t, state):
        N, G, F, S = unpack(state)
        genes = np.r_[v*(nf*alpha/(1+(S*G/K**2)**2)-N),
                      v*(gf*S/(1+N*N)-G)/tg]
        if mode == 'quasisteady':
            return genes
        production = q*N/tf
        bulk = m.bulk_decay*E*F/tf
        uptake = m.uptake*F/tf
        return np.r_[genes, production-H@F/tf, production.sum(), bulk.sum(), uptake.sum()]

    def jac(t, state):
        N, G, F, S = unpack(state)
        z = S*G/K**2
        slope = -2*nf*alpha*z/(1+z*z)**2/K**2
        j = np.zeros((size, size))
        j[ix, ix] = -1.
        j[ix, n+ix] = slope*S
        j[n+ix, ix] = -2*gf*S*N/(1+N*N)**2/tg
        j[n+ix, n+ix] = -1/tg
        if mode == 'quasisteady':
            j[:n, :n] += (v*slope*G*s)[:, None]*W/v[None, :]
            j[n:2*n, :n] += (v*gf*s/(1+N*N)/tg)[:, None]*W/v[None, :]
        else:
            j[ix, 2*n+ix] = v*slope*G*s/E
            j[n+ix, 2*n+ix] = v*gf*s/(1+N*N)/tg/E
            j[2*n+ix, ix] = q/v/tf
            j[2*n:3*n, 2*n:3*n] = -H/E[None, :]/tf
            j[3*n, :n] = q/v/tf
            j[3*n+1, 2*n:3*n] = m.bulk_decay/tf
            j[3*n+2, 2*n:3*n] = m.uptake/E/tf
        return j

    return rhs, jac, dict(model=m, H=H, W=W, q=q, scale=np.r_[v, v, E],
                          mode=mode, size=size, unpack=unpack)


def _physical(states, geometry):
    m, mode, W = geometry['model'], geometry['mode'], geometry['W']
    n, v = m.n, m.volumes
    states = np.asarray(states, float)
    if mode == 'full':
        return states[:, :3*n].reshape(-1, 3, n)/geometry['scale'].reshape(3, n)
    genes = states[:, :2*n].reshape(-1, 2, n)/v
    return np.concatenate((genes, (genes[:, 0]@W.T)[:, None, :]), axis=1)


def classifications(concentrations, chemistry):
    """Use unchanged three project cutoffs, reporting distances without relaxation."""
    from .regulation import RegulatoryNetwork
    y = np.asarray(concentrations, float)
    m = RegulatoryNetwork(np.eye(y.shape[-1]), **{k: chemistry[k] for k in ('alpha', 'K', 'tau_g', 'tau_f')})
    xm = m.alpha/(1+(2*m.K)**-4)
    gstar = m.uniform()[m.n]
    labels, margins = {}, {}
    for lo, hi in THRESHOLDS:
        name = f'{lo:g}/{hi:g}'
        labels[name] = m.classify(y.reshape(-1, 3*m.n), (lo, hi))
        # Distance to any of the actual threshold surfaces, in N/xm and G/Gstar.
        margins[name] = np.minimum.reduce((abs(y[:, 0]/xm-hi), abs(y[:, 0]/xm-lo),
                                          abs(y[:, 1]/gstar-1)))
    return labels, margins


def solve(snapshot, case, variant, mode, config):
    """Integrate one registered acute perturbation with no outcome-dependent retry.

    All times are elapsed since the source. Exact phase boundaries appear in
    sampled outputs and twice in internal outputs, with unchanged boundary state.
    Tiny negative solver values are retained and bounded in concentration units;
    exact knockouts are not replaced by a logarithmic floor.
    """
    if variant not in VARIANTS or mode not in MODES:
        raise ValueError('Unknown numerical variant or ligand model')
    case = _case(case, config)
    method, tolerance = variant.split('_')
    rtol, atol = map(float, config['tolerances'][tolerance])
    interval, max_step = float(config['interval']), float(config['max_step'])
    if not np.isfinite([rtol, atol, interval, max_step]).all() or min(rtol, atol, interval, max_step) <= 0:
        raise ValueError('Positive finite integration and sampling settings required')
    total = sum(p['duration'] for p in case['segments'])
    boundaries = np.r_[0., np.cumsum([p['duration'] for p in case['segments']])]
    extra_times = np.asarray(config.get('extra_times', []), float)
    if extra_times.ndim != 1 or not np.isfinite(extra_times).all():
        raise ValueError('Extra observation times must be a finite vector')
    extra_times = extra_times[(extra_times >= 0) & (extra_times <= total)]
    times = np.unique(np.r_[np.arange(0., total, interval), boundaries, extra_times])
    times = times[times <= total]
    a = np.asarray(snapshot['amounts'], float)
    rhs, jac, geometry = equations(snapshot, case, mode, case['segments'][0])
    m, n = geometry['model'], geometry['model'].n
    if a.shape != (3, n) or not np.isfinite(a).all() or np.any(a < 0):
        raise ValueError('Finite nonnegative actual source amounts required')
    initial = np.r_[a.ravel(), 0., 0., 0.] if mode == 'full' else a[:2].ravel().copy()
    projection = _physical(initial[None, :], geometry)[0, 2] - a[2]/m.capacities
    if mode == 'full' and np.any(projection):
        raise AssertionError('Full model must preserve the actual extracellular state')
    state = initial.copy()
    sampled, internal, internal_times, internal_signals = [], [], [], []
    sampled_signals, phase_indices, boundary_witnesses = [], [], []
    nfev = njev = nlu = 0
    for k, phase in enumerate(case['segments']):
        start, end = boundaries[k:k+2]
        rhs, jac, geo = equations(snapshot, case, mode, phase)
        physical_scale = geo['scale'] if mode == 'full' else geo['scale'][:2*n]
        atol_vector = np.r_[atol*physical_scale, [atol]*3] if mode == 'full' else atol*physical_scale
        solution = solve_ivp(rhs, (start, end), state, method=method, jac=jac,
                             rtol=rtol, atol=atol_vector, max_step=max_step, dense_output=True)
        if not solution.success:
            raise RuntimeError(solution.message)
        if k:
            boundary_witnesses.append(dict(time=float(start), previous=state.copy(),
                                           next=solution.y[:, 0].copy()))
        mask = ((times >= start) if k == 0 else (times > start)) & (times <= end)
        part = solution.sol(times[mask]).T
        if len(part):
            sampled.append(part)
            yy = _physical(part, geo)
            sampled_signals.append(phase['signal_scale']*(yy[:, 2]+phase['signal_offset']))
            phase_indices.extend([k]*len(part))
        internal.append(solution.y.T)
        internal_times.append(solution.t)
        yy = _physical(solution.y.T, geo)
        internal_signals.append(phase['signal_scale']*(yy[:, 2]+phase['signal_offset']))
        state = solution.y[:, -1].copy()
        nfev += solution.nfev; njev += solution.njev; nlu += solution.nlu
    values, accepted = np.concatenate(sampled), np.concatenate(internal)
    physical = _physical(values, geometry)
    accepted_physical = _physical(accepted, geometry)
    minimum = min(float(physical.min()), float(accepted_physical.min()))
    negative_bound = float(config['limits'].get('negative_scaled', 1e-10))
    if not np.isfinite(values).all() or not np.isfinite(accepted).all() or minimum < -negative_bound:
        raise FloatingPointError('Nonfinite state or negative concentration beyond the declared bound; no clipping')
    budget_error = 0.
    if mode == 'full':
        for out in (values, accepted):
            P, B, U = out[:, 3*n:].T
            Q = out[:, 2*n:3*n].sum(1)
            denom = np.maximum(1., np.maximum(a[2].sum(), np.maximum(abs(P), abs(B)+abs(U))))
            budget_error = max(budget_error, float(np.max(abs(Q-a[2].sum()-P+B+U)/denom)))
        if budget_error >= config['limits']['budget']:
            raise FloatingPointError('Full-model ligand budget failed')
    if not all(np.array_equal(w['previous'], w['next']) for w in boundary_witnesses):
        raise FloatingPointError('A perceived-input transition reset the dynamic state')
    profiles, margins = classifications(physical, snapshot['config'])
    final_rhs = rhs(total, state)[:3*n if mode == 'full' else 2*n]
    rhs_scale = geometry['scale'][:len(final_rhs)]
    rate = final_rhs/rhs_scale
    final_c = physical[-1].ravel()[:len(rate)]
    relative_rhs = float(np.max(abs(rate)/np.maximum(1., abs(final_c))))
    steady_balance = geometry['H']@physical[-1, 2] - geometry['q']*physical[-1, 0]
    return dict(times=times, concentrations=physical,
                amounts=physical*geometry['scale'].reshape(3, n), signals=np.concatenate(sampled_signals),
                budgets=values[:, 3*n:] if mode == 'full' else np.empty((len(values), 0)),
                phase_indices=np.asarray(phase_indices, int), profiles=profiles, classification_margins=margins,
                internal_times=np.concatenate(internal_times), internal_amount_states=accepted,
                internal_concentrations=accepted_physical, internal_signals=np.concatenate(internal_signals),
                metadata=dict(case=case, variant=variant, mode=mode, source_time=float(snapshot['time']),
                              elapsed_time_origin=0., duration=float(total),
                              initialization='same_actual_source_amounts' if mode == 'full' else 'same_actual_source_NG_with_QS_ligand_projection',
                              source_ligand_projection_max_abs=float(abs(projection).max()),
                              source_ligand_projection=projection.tolist(),
                              signal_offset_semantics='perceived_input_only_no_ligand_stock_or_reservoir_addition',
                              biological_stage_or_germline_claim=False,
                              budget_kind='dynamic_P_B_U' if mode == 'full' else 'not_defined_for_algebraic_ligand',
                              budget_error=budget_error if mode == 'full' else None,
                              minimum_concentration=minimum, allowed_negative_concentration=negative_bound,
                              negative_values_retained=int(np.count_nonzero(physical < 0)+np.count_nonzero(accepted_physical < 0)),
                              clipping_count=0, final_relative_rhs=relative_rhs,
                              stationarity_passed=bool(relative_rhs < config['limits'].get('stationarity', 1e-8)),
                              final_algebraic_ligand_balance_max_abs=float(abs(steady_balance).max()),
                              boundaries=[dict(time=w['time'], dynamic_state_exact=True) for w in boundary_witnesses],
                              nfev=nfev, njev=njev, nlu=nlu,
                              final_counts={key: {str(i): int(np.count_nonzero(label[-1] == i)) for i in (-1, 0, 1)}
                                            for key, label in profiles.items()}))


def compare(first, second, *, floor=1e-8):
    """Zero-safe raw comparison; logarithms only where both values exceed floor."""
    a, b = np.asarray(first, float), np.asarray(second, float)
    if a.shape != b.shape or not np.isfinite(a).all() or not np.isfinite(b).all():
        raise ValueError('Finite matching arrays required for comparison')
    denominator = np.maximum(1., np.maximum(abs(a), abs(b)))
    eligible = (a > floor) & (b > floor)
    log_error = float(abs(np.log(a[eligible]/b[eligible])).max()) if np.any(eligible) else None
    return dict(normalized_absolute=float((abs(a-b)/denominator).max()),
                positive_part_log=log_error, positive_part_log_count=int(eligible.sum()),
                log_excluded_count=int((~eligible).sum()), log_eligibility_floor=float(floor),
                raw_values_clipped=False)
