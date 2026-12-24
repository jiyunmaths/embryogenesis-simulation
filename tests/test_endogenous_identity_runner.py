"""Manufactured file-level conservation, event and reference-replay gates."""
from copy import deepcopy
import json
from pathlib import Path

import numpy as np
import pytest

from benchmarks.stage_response.endogenous_identity import (clean, common_reference,
    physical_checks, plan, source_names)
from benchmarks.stage_response.endogenous_identity_precheck import inspect_source
from benchmarks.stage_response.endogenous_identity_readouts import naive_initial, readouts
from embryo import identity_common_garden as old_garden
from embryo.endogenous_identity import solve_case
from embryo.noise_formation import activity_bands
from embryo.tristable import TristableCircuit


REPO = Path(__file__).resolve().parents[1]
CFG = json.loads((REPO / 'docs/endogenous_identity_protocol.json').read_text())


def manufactured():
    cfg = deepcopy(CFG)
    cfg.update(cells=4, populations=1, duration=.4, division_times=[.1, .3],
        rewire_start=.15, rewire_end=.2, permutation=[2, 0, 3, 1],
        segments=[0., .1, .15, .2, .3, .4], sample_interval=.01,
        readout_times=[.04, .2, .35, .4], readout_window=.02)
    return cfg


def source(cfg):
    initial = naive_initial(cfg)
    x = np.array([[.73, 1.11, 2.1, .21], [1.4, .41, 3.2, .35],
                  [.15, 1.7, 1.1, .09], [1.7, .18, 4.2, .48]])
    initial['x'][0, 0] = x
    initial['x'][1, 0] = x * [1.01, .99, 1., 1.]
    initial['F'].fill(.071)
    initial['initial_total'].fill(4*.071)
    initial['source_dt'] = np.array([.000625, .00125])
    initial['source_windows'] = np.repeat(initial['x'][:, None, :, :, :2], 3, axis=1)
    B = TristableCircuit(cfg['parameters'], cfg['common_signal']).upper_bounds
    initial['source_codes'] = activity_bands(initial['source_windows'][..., 0], initial['source_windows'][..., 1], B[:2])
    initial['stable_codes'] = np.full((2, 1, 4), -1, dtype=np.int64)
    for code in [0, 1]:
        initial['stable_codes'][(initial['source_codes'] == code).all(1)] = code
    return initial


def test_registered_complete_plan_and_frozen_runtime_dependencies():
    tasks = plan(CFG)
    assert len(tasks) == 784 and len({t['key'] for t in tasks}) == 784
    assert sum(t['naive'] for t in tasks) == 16
    assert {t['pi'] for t in tasks if not t['naive']} == set(range(24))
    assert sum(t['pi'] == 0 and not t['naive'] for t in tasks) == 32
    names = source_names(CFG)
    assert len(names) == len(set(names)) == 19
    assert 'benchmarks/stage_response/fresh_identity_audit.py' in names
    with pytest.raises(ValueError, match='Nonfinite'):
        clean(dict(maximum=float('nan')))


def test_source_only_graph_and_budget_checks_do_not_integrate():
    cfg = manufactured()
    initial = source(cfg)
    report = inspect_source(cfg, initial)
    assert report['passed'], [c for c in report['checks'] if not c['passed']]
    assert report['new_trajectory_integrations'] == report['new_root_searches'] == 0
    assert len(report['geometry_diagnostics']) == 3
    assert report['source_diagnostics']['frozen_secretion_local_equilibrium']
    wrong = deepcopy(initial)
    wrong['production'][0, 0] += .001
    bad = inspect_source(cfg, wrong)
    assert not bad['passed']
    assert any(c['name'] == 'source/inherited_ligand_budget' and not c['passed'] for c in bad['checks'])


def save_old_common(cfg, initial, naive, parent):
    garden = dict(cfg, contexts=['common', 'low', 'high'], input_restore=cfg['rewire_end'],
        garden_signals={name: cfg['common_signal'] for name in ['common', 'low', 'high']},
        segments=[0., *cfg['division_times'][:1], cfg['rewire_end'], cfg['division_times'][1], cfg['duration']])
    (parent / 'cases').mkdir(parents=True)
    (parent / 'registration.json').write_text(json.dumps(dict(garden=garden)))
    for is_naive, ci, pi, src in [(False, ci, 0, initial) for ci in range(2)] + [(True, 0, 0, naive)]:
        for count in cfg['counts']:
            for solver in cfg['solvers']:
                case, _ = old_garden.solve_case(garden, src, ci, pi, 'common', count, solver)
                key = f'naive-common-{count}-{solver}' if is_naive else f'c{ci}-00-common-{count}-{solver}'
                np.savez_compressed(parent / 'cases' / (key + '.npz'), **case)


def test_complete_small_cube_gates_and_common_parent_replay(tmp_path):
    cfg = manufactured()
    initial, naive = source(cfg), naive_initial(cfg)
    root, parent = tmp_path / 'new', tmp_path / 'parent'
    (root / 'cases').mkdir(parents=True)
    cfg['source']['root'] = str(parent)
    save_old_common(cfg, initial, naive, parent)
    for task in plan(cfg):
        src = naive if task['naive'] else initial
        case, _ = solve_case(cfg, src, *[task[k] for k in ['source_clock', 'pi', 'context', 'count', 'solver']])
        np.savez_compressed(root / 'cases' / (task['key'] + '.npz'), **case)
    checks = physical_checks(cfg, initial, naive, root)
    assert all(c['passed'] for c in checks), [c for c in checks if not c['passed']]
    observations = readouts(cfg, initial, root)
    assert observations['solver_decision_disagreements'] == 0
    assert not observations['strong_flags'].any()
    assert len(observations['canonical_naive']) == 16
    path = root / 'cases/c0-00-local-divided-Radau.npz'
    with np.load(path) as data:
        case = dict(data)
    n = len(case['phase4_capacities'])
    # Equal/opposite errors preserve global ligand amount, so only an audited
    # local signed-exchange budget reveals the defect.
    case['phase4_state'][-1, 15*n] += .01
    case['phase4_state'][-1, 15*n+1] -= .01
    np.savez_compressed(path, **case)
    bad = physical_checks(cfg, initial, naive, root)
    assert any(c['name'] == 'ligand_budget' and not c['passed'] for c in bad)
    assert any(c['name'] == 'window' and not c['passed'] for c in bad) is False
    assert all(c['passed'] for c in bad if c['name'] in ['transport_sum', 'full_history_ligand'])
    with np.load(root / 'cases/c0-00-common-undivided-Radau.npz') as data:
        common = dict(data)
    common['phase1_state'][0, 0] += .001
    distance = common_reference(cfg, common, 'c0-00-common-undivided-Radau')
    assert distance['path'] > cfg['limits']['reference_replay']
