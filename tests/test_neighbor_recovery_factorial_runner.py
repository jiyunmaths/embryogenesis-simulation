import copy
import json

import numpy as np

from embryo import neighbor_recovery_factorial as model
from benchmarks.stage_response import neighbor_recovery_factorial as runner
from test_neighbor_recovery_factorial import config, fixture


def observation_fixture(cfg):
    native = fixture(cfg); challenge = copy.deepcopy(native)
    challenge['w1_GN'][2] = [.5*2.202, .5*1.856]
    challenge['w1_GN'][3] = [.82*2.202, .05*1.856]
    cp, meta0 = model.checkpoint(native); cases = {}
    for ctx in model.CONTEXTS:
        state, meta = model.divide(cfg, cp, meta0) if model.birth_enabled(ctx) else (cp.copy(), copy.deepcopy(meta0))
        n = len(meta['capacities']); final = state.copy()
        GN = np.array([[.05, .95], [.95, .05], [.5, .5], [.5, .5]])*np.array([2.202, 1.856])
        x = final[:4*n].reshape(n, 4); x[:, :2] = GN[meta['ancestor']]
        if ctx.startswith('maintain_'): x[meta['ancestor'] == 1, :2] = [.5*2.202, .5*1.856]
        final[7*n:10*n] = 1000.
        entry = final.copy(); entry[7*n:10*n] = state[7*n:10*n]
        case = dict(phase4_state=np.stack([entry, final]), phase4_capacities=meta['capacities'])
        for wi in range(3):
            m = meta0 if wi == 0 else meta
            case[f'w{wi}_ancestor'] = m['ancestor']; case[f'w{wi}_path'] = m['path']
            case[f'w{wi}_GN'] = ((native if ctx.startswith('native_') else challenge)['w1_GN'].copy()
                                 if wi == 0 else x[:, :2].copy())
            case[f'w{wi}_GNRE'] = ((native if ctx.startswith('native_') else challenge)['w1_GNRE'].copy()
                                   if wi == 0 else x.copy())
        case.update(w2_state=final, w2_capacities=meta['capacities'],
                    w2_recovery_GNR_origin=meta['recovery_GNR_origin'],
                    w2_recovery_P_origin=meta['recovery_P_origin'])
        cases[ctx] = case
    return native, challenge, cases


def install_loader(monkeypatch, native, challenge, cases):
    def load(path):
        stem = path.stem
        if '-local-divided-' in stem: return copy.deepcopy(native)
        if '-rewired-divided-' in stem: return copy.deepcopy(challenge)
        for ctx in model.CONTEXTS:
            if '-'+ctx+'-' in stem: return copy.deepcopy(cases[ctx])
        raise AssertionError('Unexpected observation input '+str(path))
    monkeypatch.setattr(runner, 'load', load)


def test_all_preparations_and_matched_count_shams_define_recovery(monkeypatch, tmp_path):
    cfg = config(); native, challenge, cases = observation_fixture(cfg)
    install_loader(monkeypatch, native, challenge, cases)
    initial = dict(stable_codes=np.broadcast_to([0, 1, -1, -1], (2, 2, 4)).copy())
    out = runner.observations(cfg, initial, tmp_path)
    assert len(out['records']) == 48 and len(out['prefix_records']) == 8
    restored = out['records']['c0-00-restore_birth-Radau']
    maintained = out['records']['c0-00-maintain_birth-Radau']
    assert restored['eligible'][1] and not restored['eligible_all_loss'][1]
    assert restored['G_preparation_flag'] and restored['eligible_regenerated_return'][1]
    assert not maintained['G_preparation_flag'] and not maintained['own_band_late'][1]
    assert out['solver_decision_disagreements'] == 0
    assert not out['N_effect_status']['estimable']
    assert out['N_effect_status']['paired_mean'] is out['N_effect_status']['paired_SE'] is None
    assert all(r['effect_units'] == 2 for r in out['paired_effects'])
    assert sum(restored['all_cell_band_counts'][-1]) == 16
    assert sum(out['records']['c0-00-restore_no_birth-Radau']['all_cell_band_counts'][-1]) == 8


def test_late_sham_failure_and_inherited_production_do_not_count_as_recovery(monkeypatch, tmp_path):
    cfg = config(); native, challenge, cases = observation_fixture(cfg)
    initial = dict(stable_codes=np.broadcast_to([0, 1, -1, -1], (2, 2, 4)).copy())
    # Same retained profile and proximity, but almost no NEW production since100.
    reduced = cases['restore_no_birth']; n = len(reduced['w2_capacities'])
    P = reduced['w2_state'][7*n:10*n].reshape(n, 3)
    take = reduced['w2_ancestor'] == 1
    P[take, 0] = reduced['w2_recovery_P_origin'][take, 0]+.001
    install_loader(monkeypatch, native, challenge, cases)
    obs = runner.observations(cfg, initial, tmp_path)
    rec = obs['records']['c0-00-restore_no_birth-Radau']
    assert rec['return_to_native'][1] and not rec['regeneration100'][1]
    assert not rec['G_preparation_flag']
    # Failure of the future sham cannot retrospectively remove prefix risk.
    for wi in (1, 2):
        sham = cases['native_birth']; take = sham[f'w{wi}_ancestor'] == 1
        sham[f'w{wi}_GN'][take] = [.5*2.202, .5*1.856]
    install_loader(monkeypatch, native, challenge, cases)
    obs = runner.observations(cfg, initial, tmp_path)
    rec = obs['records']['c0-00-restore_birth-Radau']
    assert rec['eligible'][1] and rec['own_band_late'][1]
    assert rec['late_sham_failure'][1] and not rec['return_to_native'][1]


def test_all_six_suffixes_both_solvers_and_independent_reported_observations(monkeypatch, tmp_path):
    from benchmarks.stage_response import identity_feedback_recovery_audit as audit
    cfg = config(); native = fixture(cfg); challenged = copy.deepcopy(native)
    challenged['w1_GN'][2] = [.5*2.202, .5*1.856]
    challenged['w1_GN'][3] = [.82*2.202, .05*1.856]
    n = len(challenged['phase2_capacities'])
    q90 = challenged['phase2_state'][-1, 5*n:7*n]-10*challenged['w1_GN'].ravel()
    challenged['phase2_state'][0, 5*n:7*n] = q90
    challenged['phase2_internal_state'][0, 5*n:7*n] = q90
    initial = dict(stable_codes=np.broadcast_to([0, 1, -1, -1], (2, 2, 4)).copy())
    cfg['references'] = copy.deepcopy(cfg['references'])
    cfg['references']['endogenous']['root'] = str(tmp_path/'manufactured-parent')
    stage = tmp_path/'recovery'; (stage/'cases').mkdir(parents=True)
    book, collected, prefixes = audit.CheckBook(), {}, {}
    generated, diagnostics = {}, {}
    for solver in cfg['solvers']:
      for ctx in model.CONTEXTS:
        parent = native if ctx.startswith('native_') else challenged
        # Twelve real manufactured solves. Clock/preparation copies below are
        # deliberate identical fixtures, never claimed as independent science.
        base, diagnostic = model.solve_case(cfg, parent, ctx, solver, probe=True)
        generated[solver, ctx] = base; diagnostics[solver, ctx] = diagnostic
        for ci in range(2):
          for pi in range(2):
            task = dict(source_clock=ci, pi=pi, context=ctx, solver=solver,
                        key=f'c{ci}-{pi:02d}-{ctx}-{solver}')
            data = copy.deepcopy(base)
            for phase in (3, 4): data[f'phase{phase}_jacobian_probe_present'] = np.array(ci == 0 and pi == 0)
            np.savez_compressed(stage/'cases'/(task['key']+'.npz'), **data)
            collected[task['key']] = audit.audit_recovery_case(cfg, initial, parent, native,
                                                               task, data, book, cfg['limits'])
            prefixes[f'c{ci}-{pi:02d}-{solver}'] = audit.prefix_observations(cfg, initial['stable_codes'][ci, pi], challenged, native)
    assert book.receipt()['passed'], book.receipt()['failed_checks']
    original_load = runner.load
    def synthetic_parent_load(path):
        if '-local-divided-' in path.stem: return copy.deepcopy(native)
        if '-rewired-divided-' in path.stem: return copy.deepcopy(challenged)
        return original_load(path)
    monkeypatch.setattr(runner, 'load', synthetic_parent_load)
    expected = audit.recovery_observations(cfg, initial, collected, prefixes)
    actual = runner.observations(cfg, initial, stage)
    book = audit.CheckBook()
    audit.compare(book, 'reported/recovery', audit.clean(actual), audit.clean(expected), 1e-10)
    assert book.receipt()['passed'], book.receipt()['failed_checks'][:5]
    # Exercise the entire saved-stage wrapper with actual parent files, case
    # receipts and production numerical gates, reusing the twelve solves above.
    parent_root = tmp_path/'manufactured-parent'; (parent_root/'cases').mkdir(parents=True)
    np.savez_compressed(parent_root/'initial.npz', **initial)
    np.savez_compressed(stage/'initial.npz', **initial)
    for ci in range(2):
      for pi in range(2):
       for solver in cfg['solvers']:
        for parent_context, ctx, prefix in (('local', 'native_birth', native), ('rewired', 'restore_birth', challenged)):
            reference = copy.deepcopy(prefix); suffix = generated[solver, ctx]
            reference.update({k: v for k, v in suffix.items() if k.startswith(('phase3_', 'phase4_'))})
            for wi in (2, 3):
                reference.update({f'w{wi}_'+k.split('_', 1)[1]: v for k, v in suffix.items() if k.startswith(f'w{wi-1}_')})
            np.savez_compressed(parent_root/'cases'/f'c{ci}-{pi:02d}-{parent_context}-divided-{solver}.npz', **reference)
    monkeypatch.setattr(runner, 'load', original_load)
    numerical = runner.physical_checks(cfg, stage)
    assert numerical['passed'], numerical['maxima']
    case_records = []
    for task in runner.plan(cfg):
        path = stage/'cases'/(task['key']+'.npz'); source_path = runner.parent_path(cfg, task)
        case_records.append(dict(task, success=True, parent_path=str(source_path), parent_sha256=runner.sha(source_path),
                                 sha256=runner.sha(path), **diagnostics[task['solver'], task['context']]))
    result = dict(actual, complete=True, numerical_pass=True, numerical=numerical,
                  cases=case_records, case_count=len(case_records), segment_count=2*len(case_records),
                  new_independent_preparations=0)
    runner.write(stage/'result.json', result)
    protocol = json.loads(__import__('pathlib').Path('docs/identity_feedback_recovery_protocol.json').read_text())
    protocol['recovery'] = dict(cfg, prefix_eligible_G_preparations=[0, 1], prefix_eligible_N_preparations=[],
                                prefix_eligible_G_families=2)
    protocol['references'] = cfg['references']
    book = audit.CheckBook(); audited = audit.audit_recovery_stage(protocol, tmp_path, book)
    assert book.receipt()['passed'], book.receipt()['failed_checks'][:5]
    assert audited['complete'] and audited['producer_pass']
    changed = runner.clean(result); changed['robust_rows'][0]['both_source_solver_count'] += 1
    runner.write(stage/'result.json', changed)
    book = audit.CheckBook(); audit.audit_recovery_stage(protocol, tmp_path, book)
    assert any(c['name'] == 'recovery/reported/robust_rows/0/both_source_solver_count'
               for c in book.receipt()['failed_checks'])
