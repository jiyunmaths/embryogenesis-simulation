"""Small manufactured prefix-to-suffix/readout contract, never study outcomes."""
import copy
import json
from pathlib import Path
import shutil

import numpy as np
import pytest

from embryo import growing_identity_challenge as kernel
from embryo import growing_identity_prefix as prefix
from benchmarks.stage_response import growing_identity_challenge_readouts as readouts
from benchmarks.stage_response import growing_identity_challenge_audit as audit
from benchmarks.stage_response import growing_identity_challenge as runner


@pytest.fixture(scope='module')
def manufactured_stage():
    cfg = json.loads(Path('docs/growing_identity_challenge_protocol.json').read_text())
    # A deliberately small numerical contract fixture. This is neither a
    # scientific source-clock refinement nor one of the registered streams.
    cfg.update(cells=3, populations=1, fine_step=.005, workers=1,
               maximum_case_paths=32, maximum_segments=96)
    cfg['batches'] = [dict(ids=[0], noise_seed=11, bridge_seed=12,
                           branch_seed=13, branch_bridge_seed=14)]
    prefixes = prefix.simulate(cfg, cfg['batches'][0], noise=False)
    cases, collected, diagnostics = {}, {}, {}
    book = audit.CheckBook()
    for (context, count), data in prefixes.items():
        audit.audit_prefix(cfg, data, context, count, book, stochastic=False)
        gates = runner.prefix_checks(cfg, data)
        assert all(row['passed'] for row in gates), [row for row in gates if not row['passed']]
        target = int(readouts.prefix_observation(cfg, data)['targets'][0])
        for ri in range(2):
            source = prefix.checkpoint(data, ri, 0)
            for solver in cfg['solvers']:
                for cue in cfg['cues']:
                    key = runner.case_key(context, count, ri, 0, cue, solver)
                    task = dict(source_clock=ri, pi=0, context=context, population=count,
                                cue=cue, solver=solver, target_parent=target, key=key)
                    out, diagnostic = kernel.solve_case(cfg, source, task, probe=ri == 0)
                    index = (context, count, ri, 0, cue, solver)
                    cases[index] = out
                    diagnostics[index] = diagnostic
                    collected[index] = audit.audit_suffix_case(cfg, source, task, out, book, probe=ri == 0)
    return cfg, prefixes, cases, collected, book, diagnostics


def test_all_eight_arms_both_source_clocks_and_solvers_have_independent_physical_audits(manufactured_stage):
    cfg, prefixes, cases, collected, book, _ = manufactured_stage
    assert len(prefixes) == 4 and len(cases) == len(collected) == 32
    assert book.receipt()['passed'], book.receipt()['failed_checks']
    gates = runner.suffix_checks(cfg, cases)
    assert all(row['passed'] for row in gates), [row for row in gates if not row['passed']]
    for context, count, ri, pi, cue, solver in cases:
        n = 12 if count == 'growing' else 3
        out = cases[(context, count, ri, pi, cue, solver)]
        assert len(out['phase2_capacities']) == n
        assert out['w0_GN'].shape == out['w1_GN'].shape == out['w2_GN'].shape == (n, 2)
        for name in ('marker_amount100', 'marker_amount125', 'marker_amount150',
                     'production_origin100', 'production_origin125', 'production_origin150'):
            assert out['w1_'+name].shape == out['w2_'+name].shape == (n, 3)


def test_prefix_only_targets_and_complete_unconditional_readout_denominators(manufactured_stage):
    cfg, prefixes, cases, collected, _, _ = manufactured_stage
    observed = readouts.summarize(cfg, prefixes, cases)
    independent = audit.observations(cfg, prefixes, collected)
    book = audit.CheckBook()
    audit.compare(book, 'manufactured_observations', audit.clean(observed), audit.clean(independent), atol=1e-11)
    assert book.receipt()['passed'], book.receipt()['failed_checks']
    assert len(observed['rows']) == len(observed['grouped_rows']) == 16
    assert len(observed['prespecified_effects']) == 10
    assert observed['paired_effect_decision_disagreements'] == 0
    for row in observed['grouped_rows']:
        assert row['preparations'] == 1
        assert sum(row['categories'].values()) == 1
    for row in observed['rows']:
        data = prefixes[(row['context'], row['population'])]
        target = int(readouts.prefix_observation(cfg, data)['targets'][0])
        assert row['target_parent'] == target
        if target < 0:
            assert not row['eligible'] and not row['effective_instruction']
            assert not row['recovered'] and not row['persistent_instruction']
    # JSON schema must carry no hidden arrays, NaNs or infinities.
    json.dumps(audit.clean(observed), allow_nan=False)


def test_readouts_use_actual_opposite_state_and_sham_not_unsigned_distance(manufactured_stage):
    cfg, prefixes, cases, _, _, _ = manufactured_stage
    context, count, ri, pi, solver = 'local', 'undivided', 0, 0, 'BDF'
    pfx = copy.deepcopy(prefixes[(context, count)])
    sham = copy.deepcopy(cases[(context, count, ri, pi, 'sham', solver)])
    pulse = copy.deepcopy(cases[(context, count, ri, pi, 'pulse', solver)])
    B = np.array([2.202, 1.856]); target = 0
    sham['target_parent'] = pulse['target_parent'] = np.array(target)
    for case in (sham, pulse):
        for wi in range(3):
            case[f'w{wi}_target'] = np.arange(3) == target
            case[f'w{wi}_challenge_parent_index'] = np.arange(3)
            case[f'w{wi}_GN'][target] = [.95*B[0], .02*B[1]]
    # Large displacement into C, rather than N, cannot establish instruction.
    pulse['w0_GN'][target] = [.4*B[0], .4*B[1]]
    result = readouts.case_pair_observation(cfg, pfx, pi, ri, sham, pulse)
    assert not result['opposing_response'] and not result['effective_instruction']
    pulse['w0_GN'][target] = [.02*B[0], .95*B[1]]
    result = readouts.case_pair_observation(cfg, pfx, pi, ri, sham, pulse)
    assert result['opposing_response'] and result['effective_instruction']
    # Moving the sham to N also precludes causal instruction evidence. The
    # all-preparation row remains present with an explicit failed outcome.
    sham['w0_GN'][target] = [.03*B[0], .93*B[1]]
    result = readouts.case_pair_observation(cfg, pfx, pi, ri, sham, pulse)
    assert not result['sham_G150'] and not result['effective_instruction']


def test_small_post_switch_stock_does_not_trivialize_regeneration(manufactured_stage):
    cfg, prefixes, cases, _, _, _ = manufactured_stage
    context, count, ri, pi, solver = 'shared', 'undivided', 0, 0, 'BDF'
    pfx = prefixes[(context, count)]
    sham = copy.deepcopy(cases[(context, count, ri, pi, 'sham', solver)])
    pulse = copy.deepcopy(cases[(context, count, ri, pi, 'pulse', solver)])
    B = np.array([2.202, 1.856]); target = 0
    sham['target_parent'] = pulse['target_parent'] = np.array(target)
    for case in (sham, pulse):
        for wi in range(3):
            case[f'w{wi}_target'] = np.arange(3) == target
            case[f'w{wi}_GN'][target] = [.95*B[0], .02*B[1]]
    pulse['w0_GN'][target] = [.02*B[0], .95*B[1]]
    for wi in (1, 2):
        p = f'w{wi}_';n = len(pulse[p+'capacities'])
        for key, value in [('marker_amount100', .9), ('marker_amount125', .0001),
                           ('marker_amount150', .0001), ('production_origin125', 0.),
                           ('production_origin150', 0.)]:
            pulse[p+key][target, 0] = value
        pulse[p+'state'][7*n:10*n].reshape(n, 3)[target, 0] = .1
    row = readouts.case_pair_observation(cfg, pfx, pi, ri, sham, pulse)
    assert row['effective_instruction'] and row['profile_return']
    assert row['regeneration']['G'][0]['ratio125'][0] > 10
    assert row['regeneration']['G'][0]['new150'][0]/row['regeneration']['G'][0]['stock150'][0] > 10
    assert not row['regenerated_G'] and not row['recovered']
    for wi in (1, 2):
        n = len(pulse[f'w{wi}_capacities'])
        pulse[f'w{wi}_state'][7*n:10*n].reshape(n, 3)[target, 0] = 10.
    row = readouts.case_pair_observation(cfg, pfx, pi, ri, sham, pulse)
    assert row['regenerated_G'] and row['recovered']


@pytest.fixture(scope='module')
def manufactured_saved_stage(manufactured_stage, tmp_path_factory):
    cfg, prefixes, cases, _, _, diagnostics = manufactured_stage
    root = tmp_path_factory.mktemp('manufactured-growing-stage')
    (root/'cases').mkdir()
    np.savez_compressed(root/'initial0.npz', ids=np.arange(cfg['populations']),
        GNRE=np.broadcast_to(cfg['initial_cell'], (1, 3, 4)),
        F=np.full((1, 3), cfg['initial_ligand']), capacities=np.ones(3))
    files = {};targets = {};gates = []
    for (context, count), data in prefixes.items():
        name = f'prefix-{context}-{count}-batch-0.npz'
        np.savez_compressed(root/name, **data);files[name] = runner.sha(root/name)
        np.savez_compressed(root/f'prefix-{context}-{count}.npz', **data)
        gates.extend(runner.prefix_checks(cfg, data))
        targets[(context, count)] = readouts.prefix_observation(cfg, data)['targets']
    batches = [dict(batch=0, ids=[0], complete=True, time=100., seconds=0., files=files)]
    np.savez_compressed(root/'targets100.npz', **{f'{c}-{n}':v for (c,n),v in targets.items()})
    # These eight ODE references and four deterministic EM prefixes are
    # numerical checkerboards, never new scientific preparation outcomes.
    references = [runner.reference_worker(cfg, root, c, n, s)
        for c in cfg['contexts'] for n in cfg['counts'] for s in cfg['solvers']]
    runner.deterministic_worker(cfg, root)
    runner.write(root/'reference_index.json', references)
    gates.extend(runner.reference_checks(cfg, root))
    assert all(row['passed'] for row in gates), [row for row in gates if not row['passed']]
    runner.write(root/'prefix_qualification.json', dict(complete=True, numerical_pass=True,
        checks=gates, targets_selected_using='Declared manufactured prefix windows only.'))
    tasks = audit.case_tasks(cfg, targets)
    runner.write(root/'tasks.json', tasks)
    receipts = []
    for task in tasks:
        c,n,ri,pi,cue,s = [task[k] for k in ('context','population','source_clock','pi','cue','solver')]
        index = (c,n,ri,pi,cue,s);name = 'cases/'+task['key']+'.npz'
        np.savez_compressed(root/name, **cases[index])
        receipts.append(dict(task, file=name, sha256=runner.sha(root/name), seconds=0., **diagnostics[index]))
    runner.write(root/'case_index.json', receipts)
    gates.extend(runner.suffix_checks(cfg, cases, prefixes))
    observed = readouts.summarize(cfg, prefixes, cases)
    result = dict(version=cfg['version'], complete=True, numerical_pass=all(r['passed'] for r in gates),
        checks=gates, prefix_batches=batches, reference_count=8, suffix_cases=32, segments=96,
        preparations=1, new_independent_preparations=0, new_developmental_histories=0,
        elapsed_seconds=0., **observed)
    assert result['numerical_pass'], [row for row in gates if not row['passed']]
    runner.write(root/'result.json', result)
    return cfg, root


def test_complete_saved_output_wrapper_and_two_private_real_false_count_challenges(manufactured_saved_stage, tmp_path):
    cfg, root = manufactured_saved_stage
    def inventory():return {str(p.relative_to(root)):runner.sha(p) for p in root.rglob('*') if p.is_file()}
    original = inventory();book = audit.CheckBook()
    rebuilt = audit.audit_outputs(cfg, root, book, stochastic_prefix=False)
    assert book.receipt()['passed'], book.receipt()['failed_checks']
    assert rebuilt['case_count'] == 32 and rebuilt['reference_count'] == 8
    for tag, expected in [('formation', 'reported/prefix_observations/shared-undivided/rows/0/capacity_opposing_count'),
                          ('response', 'reported/grouped_rows/0/recovered_count')]:
        private = tmp_path/tag;private.mkdir()
        for p in root.iterdir():
            if p.name == 'result.json':shutil.copy2(p, private/p.name)
            else:(private/p.name).symlink_to(p, target_is_directory=p.is_dir())
        result = json.loads((private/'result.json').read_text())
        if tag == 'formation':result['prefix_observations']['shared-undivided']['rows'][0]['capacity_opposing_count'] += 1
        else:result['grouped_rows'][0]['recovered_count'] += 1
        runner.write(private/'result.json', result)
        failed = audit.CheckBook();audit.audit_outputs(cfg, private, failed, stochastic_prefix=False)
        assert not failed.receipt()['passed']
        assert expected in {row['name'] for row in failed.receipt()['failed_checks']}
    assert inventory() == original

