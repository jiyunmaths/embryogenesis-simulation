"""Reciprocal intracellular-state challenges on finite frozen ligand networks.

This assay framework reuses the accepted amount equations. Geometry is fixed;
ligand, secretion, uptake and intracellular expression continue to evolve.
An explicit snapshot export is not a resumable mechanics checkpoint.
"""
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp, trapezoid

from .regulatory_response import network, augmented_equations, THRESHOLDS


VARIANTS = ('Radau_original', 'BDF_original', 'Radau_tighter', 'BDF_tighter', 'concentration_Radau_tighter')


def export_checkpoint(path):
    from .regulatory_checkpoint import unpack_regulation
    from .regulatory_export_provenance import validate_export_provenance
    with np.load(path, allow_pickle=False) as z:
        backend = str(z['numerical_backend'])
        # Check the complete, previously validated producer record without
        # importing its historical GPU adapter or compiling/loading its binary.
        # This is a CPU snapshot export, never a mechanics restart.
        validate_export_provenance(backend, json.loads(str(z['backend_provenance']))
                                   if 'backend_provenance' in z else None)
        r = unpack_regulation(z, 'cpu'); meta = json.loads(str(z['metadata']))
        if r.time != meta['time'] or r.ids != z['ids'].tolist() or meta['divisions']:
            raise ValueError('Quiet, clock-consistent endpoint required')
        addresses = json.loads(str(z['addresses']))
        a = r.amounts[2][0].numpy().copy(); e = r.corrections[2][0].numpy().copy()
        effective = np.asarray(a.astype(np.longdouble)-e.astype(np.longdouble), dtype=np.float64)
        change = float(abs(effective/a-1).max())
        if np.any(effective <= 0) or change > 1e-13:
            raise ValueError('Invalid compensated amount export')
        return dict(source=str(Path(path).resolve()), backend=backend, time=r.time, ids=r.ids,
            addresses=[addresses[str(i)] for i in r.ids], config=r.c,
            volumes=r.v.numpy().tolist(), conductance=r.g.numpy().tolist(),
            secretion=r.q.numpy().tolist(), uptake=r.u.numpy().tolist(),
            amounts=effective.tolist(), raw_amounts=a.tolist(), correction=e.tolist(),
            export_relative_change=change, source_budget=r.budgets[2][0].numpy().tolist(),
            source_budget_correction=r.budget_corrections[2][0].numpy().tolist(),
            source_initial_ligand=float(r.initial_ligand[0]))


def all_pairs(reference):
    """Use every cell exactly once: sorted opposite endpoint classes, no response selection."""
    m = network(reference); y = np.asarray(reference['amounts']).ravel()/m.scale
    classes = [m.kinetics.classify(y, t) for t in THRESHOLDS]
    if not all(np.array_equal(classes[0], c) for c in classes[1:]) or np.any(classes[0] == 0):
        raise ValueError('All reference cells must be resolved at every threshold')
    groups = [sorted(a for a, c in zip(reference['addresses'], classes[0]) if c == sign) for sign in (1, -1)]
    if len(groups[0]) != len(groups[1]) or len(set(reference['addresses'])) != m.n:
        raise ValueError('Unique addresses and balanced endpoint classes required')
    return [dict(key=f'pair_{i:02d}', N=a, G=b) for i, (a, b) in enumerate(zip(*groups))]


def reciprocal(snapshot, pair, mode):
    original = np.asarray(snapshot['amounts'], float); a = original.copy()
    if mode not in ('native', 'sham', 'exchange'):
        raise ValueError('Unknown context intervention')
    if mode == 'exchange':
        if pair is None or pair['N'] == pair['G']:
            raise ValueError('Two distinct reciprocal recipients required')
        i, j = (snapshot['addresses'].index(pair[k]) for k in ('N', 'G'))
        v = np.asarray(snapshot['volumes'])
        a[:2, i] = original[:2, j]/v[j]*v[i]
        a[:2, j] = original[:2, i]/v[i]*v[j]
    elif mode == 'sham':
        a[:2] = original[:2].copy()
    if np.any(a <= 0) or not np.isfinite(a).all():
        raise ValueError('Invalid intervention state')
    np.testing.assert_array_equal(a[2], original[2])
    return a, dict(mode=mode, pair=pair, ligand_dose=0., initial_ligand=float(a[2].sum()),
        intracellular_amount_change=(a[:2].sum(1)-original[:2].sum(1)).tolist())


def concentration_equations(snapshot):
    """Independent frozen concentration equations, with an analytic Jacobian."""
    c = snapshot['config']; v = np.asarray(snapshot['volumes']); e = c['eta']*v; n = len(v)
    q = np.asarray(snapshot['secretion']); u = np.asarray(snapshot['uptake'])
    g = np.asarray(snapshot['conductance']); lap = np.diag(g.sum(1))-g
    alpha, K, tg, tf = (c[k] for k in ('alpha', 'K', 'tau_g', 'tau_f'))
    loss = c['theta']*e+u; exchange = c['length_squared']*lap
    def rhs(t, state):
        N, G, F = state[:3*n].reshape(3, n); z = F*G/K**2
        return np.r_[alpha/(1+z*z)-N, (F/(1+N*N)-G)/tg,
            (q*N-loss*F-exchange@F)/e/tf,
            np.sum(q*N)/tf, np.sum(c['theta']*e*F)/tf, np.sum(u*F)/tf]
    def jac(t, state):
        N, G, F = state[:3*n].reshape(3, n); z = F*G/K**2
        slope = -2*alpha*z/(1+z*z)**2/K**2
        j = np.zeros((3*n+3, 3*n+3)); ix = np.arange(n)
        j[ix, ix] = -1.; j[ix, n+ix] = slope*F; j[ix, 2*n+ix] = slope*G
        j[n+ix, ix] = -2*F*N/(1+N*N)**2/tg
        j[n+ix, n+ix] = -1/tg; j[n+ix, 2*n+ix] = 1/(1+N*N)/tg
        j[2*n+ix, ix] = q/e/tf
        j[2*n:3*n, 2*n:3*n] = -(np.diag(loss)+exchange)/e[:, None]/tf
        j[3*n, :n] = q/tf; j[3*n+1, 2*n:3*n] = c['theta']*e/tf
        j[3*n+2, 2*n:3*n] = u/tf
        return j
    return rhs, jac, np.r_[v, v, e]


def solve(snapshot, pair, mode, config, variant):
    if variant not in VARIANTS:
        raise ValueError('Unknown registered solver variant')
    m = network(snapshot); a, intervention = reciprocal(snapshot, pair, mode)
    concentration = variant.startswith('concentration_')
    method, tolerance = variant.removeprefix('concentration_').split('_')
    rtol, atol = config['tolerances'][tolerance]
    initial = a.ravel()/m.scale if concentration else a.ravel()
    rhs, jac = concentration_equations(snapshot)[:2] if concentration else augmented_equations(m)
    scale = np.ones_like(m.scale) if concentration else m.scale
    sol = solve_ivp(rhs, (0., config['duration']), np.r_[initial, 0., 0., 0.],
        method=method, jac=jac, rtol=rtol, atol=np.r_[atol*scale, [atol]*3],
        max_step=config['max_step'], dense_output=True)
    if not sol.success:
        raise RuntimeError(sol.message)
    times = np.linspace(0., config['duration'], round(config['duration']/config['interval'])+1)
    values = sol.sol(times).T; worst = 0.; minimum = float('inf'); checked = 0
    for state in (sol.y.T, values):
        if not np.isfinite(state).all() or np.any(state[:, :3*m.n] <= 0):
            raise FloatingPointError('Nonpositive/nonfinite state; no clipping allowed')
        amounts = state[:, :3*m.n]*m.scale if concentration else state[:, :3*m.n]
        prod, bulk, uptake = state[:, 3*m.n:].T
        residual = abs(amounts[:, 2*m.n:].sum(1)-intervention['initial_ligand']-prod+bulk+uptake)
        denominator = np.maximum(1., np.maximum(intervention['initial_ligand'], np.maximum(abs(prod), abs(bulk)+abs(uptake))))
        worst = max(worst, float((residual/denominator).max()))
        minimum = min(minimum, float(amounts.min())); checked += len(state)
    if worst >= config['limits']['budget']:
        raise FloatingPointError('Incremental ligand budget failed')
    y = values[:, :3*m.n] if concentration else values[:, :3*m.n]/m.scale
    internal=sol.y.T.copy()
    if concentration:internal[:, :3*m.n] *= m.scale
    return dict(times=times, concentrations=y.reshape(-1, 3, m.n), budgets=values[:, 3*m.n:],
        internal_times=sol.t, internal_amount_states=internal,
        metadata=dict(variant=variant, intervention=intervention, budget_error=worst,
            minimum_amount=minimum, checked_states=checked, accepted_steps=len(sol.t)-1,
            nfev=sol.nfev, nlu=sol.nlu, source_time=snapshot['time'],
            profiles={f'{lo:g}/{hi:g}':m.kinetics.classify(y[-1], (lo, hi)).tolist() for lo, hi in THRESHOLDS}))


def donor_nearness(crossed, native, target, donor, times, final_window=1.):
    """Positive means closer to the donor's matched native N/G trajectory."""
    state = np.log(crossed[:, :2, target]); home = np.log(native[:, :2, target]); away = np.log(native[:, :2, donor])
    score = np.linalg.norm(state-home, axis=1)-np.linalg.norm(state-away, axis=1)
    tail = times >= times[-1]-final_window-1e-12
    if abs(times[tail][0]-(times[-1]-final_window)) > 1e-12:
        raise ValueError('Include the final-window boundary')
    return dict(endpoint=float(score[-1]), late_mean=float(trapezoid(score[tail], times[tail])/final_window))


def resolution(fine, refined, error, floor=.01, factor=5.):
    bound = max(floor, factor*max(error, abs(fine-refined)))
    return dict(fine=float(fine), refined=float(refined), numerical_error=float(error), bound=float(bound),
        resolved=bool(fine*refined > 0 and min(abs(fine), abs(refined)) > bound),
        direction='donor' if fine > 0 and refined > 0 else 'recipient' if fine < 0 and refined < 0 else 'mixed')
