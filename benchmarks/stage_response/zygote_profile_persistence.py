"""Frozen, undivided t=24 reference and common source mapping for the pulse assay."""
import argparse
import numpy as np
from scipy.integrate import solve_ivp

from embryo.regulation import RegulatoryNetwork
from embryo.reporting import write_json
from . import entry_cue_part_b as B
from .zygote_cue_mixing_fields import OUTPUT as MIXING
from .zygote_persistence_seed import CASES, PROTOCOL, ROOT


START, WITHDRAW, END = 24., 27., 36.
CONDITIONS = ('sham', 'N_challenged', 'G_challenged', 'both_challenged')
ARMS = [(side, condition) for side in ('plus', 'minus') for condition in CONDITIONS]


def categories(values, chemistry):
    n = values.shape[-1]
    model = RegulatoryNetwork(np.eye(n), **{k: chemistry[k] for k in B.CHEM_KEYS})
    return model.classify(values.reshape(*values.shape[:-2], 3*n), B.A.PRIMARY)


def source(case):
    path = MIXING / case / 'result.json'
    data = B.read(path)['anchors']['t24']
    folder = B.OUT / case / 'observations'
    geometry = B.read(sorted(folder.glob('step-*.json'))[-1])
    addresses = geometry['addresses']
    if geometry['time'] != START or sorted(addresses) != [format(i, '05b') for i in range(32)]:
        raise ValueError('Missing t=24 maternal addresses')
    order = [data['addresses'].index(a) for a in addresses]
    chemistry = B.read(B.REG)['chemistry']
    initial, targets, origins = [], [], []
    for side, condition in ARMS:
        key = f'm8_pole_{side}_0.05'
        index = data['arm_index'][key]
        values = np.array(data['concentrations'][index])[:, order]
        labels = np.array(data['labels'][index])[order]
        if (not np.array_equal(categories(values, chemistry), labels)
                or np.count_nonzero(labels == 1) != 16 or np.count_nonzero(labels == -1) != 16):
            raise ValueError('Source labels disagree with the frozen classifier')
        # Zero means sense endogenous F. Positive levels are applied only during exposure.
        level = np.zeros(32)
        if condition in ('N_challenged', 'both_challenged'):
            level[labels == 1] = 8.
        if condition in ('G_challenged', 'both_challenged'):
            level[labels == -1] = .25
        initial.append(values)
        origins.append(labels)
        targets.append(level)
    if not np.array_equal(origins[0], -origins[len(CONDITIONS)]):
        raise ValueError('Reversed cues must exchange every source profile')
    return geometry, chemistry, np.array(initial), np.array(origins), np.array(targets)


def frozen_path(geometry, c, initial, target, method):
    volumes, q, u, graph = [np.array(geometry[k]) for k in ('volumes', 'q', 'u', 'conductance')]
    capacity = c['eta'] * volumes
    lap = np.diag(graph.sum(axis=1)) - graph
    n = len(volumes)
    # Integrate concentrations and a separate ledger of net external production/loss.
    state = np.r_[initial.ravel(), 0.]
    trajectory = []
    budgets = []
    for begin, end, pulse in ((START, WITHDRAW, True), (WITHDRAW, END, False)):
        def rhs(t, state):
            N, G, F = state[:-1].reshape(3, n)
            S = np.where(target > 0, target, F) if pulse else F
            dN = c['alpha'] / (1 + (S*G/c['K']**2)**2) - N
            dG = (S/(1 + N*N) - G) / c['tau_g']
            sources = (q*N - (c['theta']*capacity + u)*F) / c['tau_f']
            dF = (sources - c['length_squared'] / c['tau_f'] * (lap @ F)) / capacity
            return np.r_[dN, dG, dF, sources.sum()]

        times = np.linspace(begin, end, round((end-begin) / .075) + 1)
        sol = solve_ivp(rhs, (begin, end), state, method=method, rtol=1e-9, atol=1e-11,
                        max_step=.075, t_eval=times)
        if not sol.success or np.any(sol.y[:-1] <= 0) or not np.isfinite(sol.y).all():
            raise FloatingPointError(f'{method}: {sol.message}')
        states = sol.y[:-1].T.reshape(-1, 3, n)
        residual = abs((states[:, 2] - initial[2]) @ capacity - sol.y[-1])
        if residual.max() > 1e-8:
            raise FloatingPointError('Frozen ligand accounting discrepancy')
        budgets.append(residual.max())
        trajectory.extend(states if pulse else states[1:])
        state = sol.y[:, -1]
    return np.array(trajectory), float(max(budgets))


def frozen(case):
    geometry, c, initial, origins, inputs = source(case)
    path = ROOT / case
    path.mkdir(parents=True, exist_ok=True)
    outcomes = {}
    histories = []
    for k, (side, condition) in enumerate(ARMS):
        a, budget_a = frozen_path(geometry, c, initial[k], inputs[k], 'BDF')
        b, budget_b = frozen_path(geometry, c, initial[k], inputs[k], 'Radau')
        error = np.abs(np.log(a/b)).max()
        labels = categories(b, c)
        if error >= 1e-5 or not np.array_equal(categories(a, c), labels):
            raise ValueError(f'Frozen reference mismatch: {case}, {side}, {condition}, {error}')
        classes = {}
        for origin, name in ((1, 'N'), (-1, 'G')):
            members = origins[k] == origin
            switched = members & (labels[40] == -origin)
            classes[name] = dict(mothers=int(members.sum()),
                targeted=int(np.count_nonzero(members & (inputs[k] > 0))),
                switched_at_withdrawal=int(switched.sum()),
                original_at_withdrawal=int(np.sum(members & (labels[40] == origin))),
                intermediate_at_withdrawal=int(np.sum(members & (labels[40] == 0))),
                ever_opposite_during_pulse=int(np.sum(members & np.any(labels[:41] == -origin, axis=0))),
                returned_by_t36=int(np.sum(switched & (labels[-1] == origin))),
                opposite_at_t36_among_switched=int(np.sum(switched & (labels[-1] == -origin))),
                intermediate_at_t36_among_switched=int(np.sum(switched & (labels[-1] == 0))))
        outcomes[f'{side}_{condition}'] = dict(classes=classes, max_solver_log=error,
                                                max_ligand_budget_error=max(budget_a, budget_b))
        histories.append(b)
    from embryo.checkpoint_io import write_npz
    write_npz(path / 'frozen-series.npz', dict(times=np.linspace(START, END, 161),
              addresses=np.array(geometry['addresses']), arms=np.array(ARMS), concentrations=np.array(histories),
              origins=origins, perceived_pulse_level=inputs))
    write_json(path / 'frozen.json', dict(case=case, outcomes=outcomes, source_sha256=B.sha(MIXING/case/'result.json'),
               protocol_sha256=B.sha(PROTOCOL), finished=B.now()))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=CASES)
    frozen(parser.parse_args().case)
