"""Frozen recipient-context interventions on inherited regulatory amounts.

No mechanics, fate locking, reservoir clamping, or new secretion law is added.
The exported CPU assay has a new accounting window; its source remains intact.
"""
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp, trapezoid

from .extracellular_amount import AmountRegulatoryNetwork
from .regulation import RegulatoryNetwork


THRESHOLDS = ((.15, .85), (.2, .8), (.25, .75))


def export_checkpoint(path, batch, mothers):
    from .regulatory_checkpoint import BACKEND, unpack_regulation
    from .inheritance_assays import ancestry
    with np.load(path, allow_pickle=False) as z:
        if str(z['numerical_backend']) != BACKEND:
            raise ValueError('Complete regulatory checkpoint required')
        r = unpack_regulation(z, 'cpu')
        metadata = json.loads(str(z['metadata']))
        if r.time != metadata['time'] or r.ids != z['ids'].tolist():
            raise ValueError('Inconsistent source clock or cell identifiers')
        labels = ancestry(z['ids'], z['parents'], mothers, json.loads(str(z['event_audits'])))
        a = r.amounts[2][batch].numpy().copy()
        e = r.corrections[2][batch].numpy().copy()
        # Compensated arithmetic represents a-e. Round that represented value
        # once on entry to the independent float64 adaptive ODE solver.
        effective = np.asarray(a.astype(np.longdouble)-e.astype(np.longdouble), dtype=np.float64)
        if np.any(effective <= 0):
            raise ValueError('Nonpositive exported amount')
        return dict(source=str(Path(path).resolve()), time=r.time, ids=r.ids,
                    ancestry=[list(x) for x in labels], config=r.c,
                    volumes=r.v.numpy().tolist(), conductance=r.g.numpy().tolist(),
                    secretion=r.q.numpy().tolist(), uptake=r.u.numpy().tolist(),
                    amounts=effective.tolist(), raw_amounts=a.tolist(), correction=e.tolist(),
                    export_relative_change=float(np.max(abs(effective/a-1))),
                    source_budget=r.budgets[2][batch].numpy().tolist(),
                    source_budget_correction=r.budget_corrections[2][batch].numpy().tolist(),
                    source_initial_ligand=float(r.initial_ligand[batch]))


def network(snapshot):
    c = snapshot['config']; v = np.asarray(snapshot['volumes'])
    return AmountRegulatoryNetwork(v, c['eta']*v, snapshot['conductance'], np.arange(len(v)),
        snapshot['secretion'], snapshot['uptake'], c['theta'], c['length_squared'],
        **{k: c[k] for k in ('alpha', 'K', 'tau_g', 'tau_f')})


def select_families(snapshot):
    """Median N per profile class in one fixed reference, before any challenge."""
    m = network(snapshot); y = np.asarray(snapshot['amounts']).ravel()/m.scale
    labels = m.kinetics.classify(y); families = np.asarray(snapshot['ancestry'])[:, 0]
    N = y[:m.n]; v = m.volumes; candidates = {}
    for mother in sorted(set(families.tolist())):
        ix = families == mother; values = labels[ix]
        if len(set(values.tolist())) != 1 or values[0] == 0:
            continue
        candidates[int(mother)] = (int(values[0]), float(np.sum(v[ix]*N[ix])/v[ix].sum()))
    selected = {}
    for sign, name in ((1, 'N_high'), (-1, 'G_high')):
        rows = [(mother, value) for mother, (label, value) in candidates.items() if label == sign]
        if not rows:
            raise ValueError('Both resolved reference classes are required')
        median = float(np.median([v for _, v in rows]))
        closest = min(abs(value-median) for _, value in rows)
        tie_tolerance = 32*np.spacing(max(1., abs(median)))
        mother, value = min((row for row in rows if abs(row[1]-median) <= closest+tie_tolerance),
                            key=lambda x: x[0])
        selected[name] = dict(mother=mother, reference_N=value, class_median_N=median, side=0)
    return selected


def indices(snapshot, selected, recipient):
    side = 0 if len(snapshot['ids']) == 32 else -1
    other = 'G_high' if recipient == 'N_high' else 'N_high'
    labels = [tuple(x) for x in snapshot['ancestry']]
    return (labels.index((selected[recipient]['mother'], side)),
            labels.index((selected[other]['mother'], side)))


def intervention(snapshot, target, donor, state, pulse, fraction):
    if state not in ('native', 'sham', 'crossed') or pulse not in (-1, 0, 1):
        raise ValueError('Unknown registered state or pulse')
    if not 0 < fraction < 1:
        raise ValueError('Pulse fraction must preserve a positive negative-pulse state')
    original = np.asarray(snapshot['amounts'], dtype=float)
    v = np.asarray(snapshot['volumes']); a = original.copy()
    if original.shape != (3, len(v)) or not 0 <= target < len(v) or not 0 <= donor < len(v):
        raise ValueError('Invalid state or recipient indices')
    if state == 'crossed':
        a[:2, target] = (original[:2, donor]/v[donor])*v[target]
    elif state == 'sham':
        # A literal native-state copy must be exact, without divide/multiply noise.
        a[:2, target] = original[:2, target].copy()
    dose = float(pulse*fraction*original[2, target])
    a[2, target] += dose
    if not np.isfinite(a).all() or np.any(a <= 0):
        raise ValueError('Intervention produced invalid amounts')
    return a, dict(target=target, donor=donor, state=state, pulse=pulse,
                   ligand_dose=dose, ligand_before=float(original[2].sum()),
                   intracellular_amount_change=(a[:2].sum(1)-original[:2].sum(1)).tolist())


def augmented_equations(model):
    n = model.n; size = 3*n; tau = model.parameters['tau_f']
    def rhs(t, state):
        amounts = state[:size]
        terms = model.signal_terms(amounts[:n]/model.volumes, amounts[2*n:])
        return np.r_[model.rhs(amounts), terms['secretion'].sum(),
                     terms['bulk_loss'].sum(), terms['uptake_loss'].sum()]
    def jac(t, state):
        j = np.zeros((size+3, size+3)); j[:size, :size] = model.jacobian(state[:size])
        j[size, :n] = model.secretion/model.volumes/tau
        j[size+1, 2*n:size] = model.bulk_decay/tau
        j[size+2, 2*n:size] = model.uptake/model.capacities/tau
        return j
    return rhs, jac


def solve(snapshot, target, donor, state, pulse, config, method, tolerance):
    model = network(snapshot)
    amounts, change = intervention(snapshot, target, donor, state, pulse, config['pulse_fraction'])
    rhs, jac = augmented_equations(model)
    rtol, atol = config['tolerances'][tolerance]
    sol = solve_ivp(rhs, (0., config['duration']), np.r_[amounts.ravel(), 0., 0., 0.],
        method=method, jac=jac, rtol=rtol, atol=np.r_[atol*model.scale, [atol]*3],
        max_step=config['max_step'], dense_output=True)
    if not sol.success:
        raise RuntimeError(sol.message)
    times = np.linspace(0., config['duration'], round(config['duration']/config['interval'])+1)
    values = sol.sol(times).T; size = len(model.scale); budget_error = 0.
    for x in (values, sol.y.T):
        if not np.isfinite(x).all() or np.any(x[:, :size] <= 0):
            raise FloatingPointError('Nonpositive integration state; no clipping allowed')
        ligand = x[:, 2*model.n:size].sum(1); P, B, U = x[:, size:].T
        residual = ligand-change['ligand_before']-change['ligand_dose']-P+B+U
        scale = np.maximum(1., np.maximum(change['ligand_before'], np.maximum(abs(P), abs(B)+abs(U))))
        budget_error = max(budget_error, float(np.max(abs(residual)/scale)))
    if budget_error >= config['limits']['budget']:
        raise FloatingPointError('Ligand accounting failed')
    concentrations = values[:, :size]/model.scale
    profiles = {f'{lo:g}/{hi:g}': model.kinetics.classify(concentrations[-1], (lo, hi)).tolist()
                for lo, hi in THRESHOLDS}
    return dict(times=times, concentrations=concentrations.reshape(-1, 3, model.n),
                budgets=values[:, size:], metadata=dict(change=change, budget_error=budget_error,
                method=method, tolerance=tolerance, nfev=sol.nfev, nlu=sol.nlu,
                profiles=profiles, endpoint_NG=concentrations[-1].reshape(3, -1)[:2, target].tolist()))


def response(pulsed, baseline, target, times, early_window):
    delta = np.log(pulsed[:, :2, target]/baseline[:, :2, target])
    early = times <= early_window+1e-12
    if not np.isclose(times[early][-1], early_window):
        raise ValueError('Sampling must include the registered early-window endpoint')
    score = float(trapezoid(delta[early, 0]-delta[early, 1], times[early])/early_window)
    return dict(score=score, peak_log_NG=float(abs(delta).max()),
                endpoint_log_NG=delta[-1].tolist(), early_mean_log_ratio=score)


def resolved_effect(fine, refined, numerical_error, config):
    bound = max(config['effect_floor'], config['numerical_factor']*max(numerical_error, abs(fine-refined)))
    return dict(fine=float(fine), refined=float(refined), numerical_error=float(numerical_error),
                clock_discrepancy=float(abs(fine-refined)), resolution_bound=float(bound),
                resolved=bool(fine*refined > 0 and min(abs(fine), abs(refined)) > bound))


def suppress_divisions(sim):
    """One explicit intervention; no kinetics, capacities or fields are reset."""
    if len(sim.ids) != 16 or sim.host.divisions:
        raise ValueError('No-division control must start from sixteen nondividing mothers')
    before = sim.host.due.copy()
    sim.host.due[:] = np.inf
    return before
