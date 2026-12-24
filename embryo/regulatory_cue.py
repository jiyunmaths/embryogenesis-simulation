"""Finite, evolving extracellular cues on an unchanged frozen regulatory network.

An assay adapter to the accepted amount/concentration equations. A reservoir
exchanges ligand with every extracellular compartment while connected. It is
neither clamped nor replenished; withdrawal disconnects it without resetting cells.
"""
import numpy as np
from scipy.integrate import solve_ivp
from .regulatory_context import VARIANTS, concentration_equations
from .regulatory_response import network, augmented_equations


def folds(alpha, K):
    roots = np.roots([4., -3*alpha, 0., alpha])
    N = sorted(float(r.real) for r in roots if abs(r.imag) < 1e-10 and 0 < r.real < alpha)
    if len(N) != 2:
        raise ValueError('Two positive folds required')
    return sorted(K*((alpha/x-1)*(1+x*x)**2)**.25 for x in N)


def equations(snapshot, config, case, variant, connected):
    """State: three cell blocks, P/B/U integrals, reservoir, signed transfer.

    The concentration formulation evolves reservoir concentration independently;
    stored outputs always use reservoir amount. Positive transfer enters tissue.
    """
    m = network(snapshot); n = m.n; size = 3*n
    concentration = variant.startswith('concentration_')
    rhs0, jac0 = concentration_equations(snapshot)[:2] if concentration else augmented_equations(m)
    E = m.capacities; C = config['reservoir_capacity_ratio']*E.sum()
    k = config['exchange_rate']*E if connected and case in ('high', 'low') else np.zeros(n)
    output_scale = np.r_[m.scale if concentration else np.ones(size), np.ones(3), C if concentration else 1., 1.]
    def rhs(t, state):
        F = state[2*n:size] if concentration else state[2*n:size]/E
        R = state[size+3] if concentration else state[size+3]/C
        flux = k*(R-F)
        out = np.r_[rhs0(t, state[:size+3]), 0., flux.sum()]
        out[2*n:size] += flux/E if concentration else flux
        out[size+3] = -flux.sum()/C if concentration else -flux.sum()
        return out
    def jac(t, state):
        j = np.zeros((size+5, size+5)); j[:size+3, :size+3] = jac0(t, state[:size+3])
        ix = np.arange(2*n, size); field_scale = np.ones(n) if concentration else E
        rscale = 1. if concentration else C
        row_scale = E if concentration else np.ones(n)
        j[ix, ix] -= k/field_scale/row_scale
        j[ix, size+3] = k/rscale/row_scale
        j[size+3, ix] = k/field_scale/(C if concentration else 1.)
        j[size+3, size+3] = -k.sum()/rscale/(C if concentration else 1.)
        j[size+4, ix] = -k/field_scale
        j[size+4, size+3] = k.sum()/rscale
        return j
    return rhs, jac, output_scale, C


def initial_state(snapshot, config, case, variant):
    if case not in ('native', 'sham', 'high', 'low') or variant not in VARIANTS:
        raise ValueError('Unregistered case or formulation')
    m = network(snapshot); C = config['reservoir_capacity_ratio']*m.capacities.sum()
    load = config['reservoir_concentrations'].get(case, config['reservoir_concentrations']['sham'])
    # Native and sham have the same disconnected finite stock. No cell state copy
    # or imposed ligand reset is hidden in the intervention.
    a = np.asarray(snapshot['amounts'], float).ravel().copy()
    if case == 'sham':
        a[:] = a.copy()
    concentration = variant.startswith('concentration_')
    return np.r_[a/m.scale if concentration else a, np.zeros(3), load if concentration else C*load, 0.]


def solve(snapshot, config, case, variant):
    m = network(snapshot); n = m.n; size = 3*n
    method, tolerance = variant.removeprefix('concentration_').split('_')
    rtol, atol = config['tolerances'][tolerance]
    initial = initial_state(snapshot, config, case, variant)
    times = np.linspace(0., config['cue_duration']+config['recovery_duration'],
                        round((config['cue_duration']+config['recovery_duration'])/config['interval'])+1)
    sampled = []; internal = []; internal_times = []; nfev = nlu = 0; state = initial
    # Exact protocol boundary; no step straddles withdrawal and no cell reset.
    for start, end, connected in [(0., config['cue_duration'], True),
                                  (config['cue_duration'], times[-1], False)]:
        rhs, jac, output_scale, C = equations(snapshot, config, case, variant, connected)
        physical_scale = np.r_[m.scale, np.ones(3), C, 1.]
        atol_vector = atol*physical_scale/output_scale
        sol = solve_ivp(rhs, (start, end), state, method=method, jac=jac, rtol=rtol,
                        atol=atol_vector, max_step=config['max_step'], dense_output=True)
        if not sol.success:
            raise RuntimeError(sol.message)
        mask = (times >= start) & (times <= end) if start == 0 else (times > start) & (times <= end)
        sampled.append(sol.sol(times[mask]).T*output_scale)
        internal.append(sol.y.T*output_scale); internal_times.append(sol.t)
        state = sol.y[:, -1].copy(); nfev += sol.nfev; nlu += sol.nlu
    sampled = np.concatenate(sampled); accepted = np.concatenate(internal)
    q0 = np.asarray(snapshot['amounts'])[2].sum(); R0 = initial[size+3]*(C if variant.startswith('concentration_') else 1.)
    error = 0.; min_amount = float('inf')
    for states in (sampled, accepted):
        if not np.isfinite(states).all() or np.any(states[:, :size] <= 0) or np.any(states[:, size+3] <= 0):
            raise FloatingPointError('Nonpositive or nonfinite state; no clipping')
        Q = states[:, 2*n:size].sum(1); P, B, U, R, T = states[:, size:].T
        denominator = np.maximum(1., np.maximum(q0+R0, np.maximum(abs(P), abs(B)+abs(U))))
        tissue_denominator = np.maximum(1., np.maximum(q0, np.maximum(abs(P), np.maximum(abs(T), abs(B)+abs(U)))))
        error = max(error, float(np.max(abs(Q+R-q0-R0-P+B+U)/denominator)),
                    float(np.max(abs(Q-q0-P+B+U-T)/tissue_denominator)),
                    float(np.max(abs(R-R0+T)/np.maximum(1., R0))))
        min_amount = min(min_amount, float(states[:, :size].min()), float(R.min()))
    if error >= config['limits']['budget']:
        raise FloatingPointError('Ligand/reservoir/transfer budget failed')
    return dict(times=times, concentrations=(sampled[:, :size]/m.scale).reshape(-1,3,n),
        budgets=sampled[:, size:], internal_times=np.concatenate(internal_times), internal_amount_states=accepted,
        metadata=dict(case=case, variant=variant, reservoir_capacity=C, initial_reservoir_amount=R0,
                      initial_tissue_ligand=q0, budget_error=error, minimum_amount=min_amount,
                      nfev=nfev, nlu=nlu, accepted_steps=sum(len(t)-1 for t in internal_times)))
