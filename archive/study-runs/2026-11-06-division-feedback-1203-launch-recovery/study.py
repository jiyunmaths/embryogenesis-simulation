"""Registered 2x2 common-entry comparison; accepted ON paths are immutable."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from copy import deepcopy
import fcntl
import gc
import os
from pathlib import Path
import subprocess
import sys
import time
import traceback
from run import (R, ROOT, BASE, ON_ROOT, ON_BASE, HERE, REPO, ENTRY, DUE,
                 ORIGIN, END, HISTORY, SOURCE, EXPERIMENT, ADDRESSES, BRANCHES,
                 inventory, signature, initial_state, write, withdraw_feedback,
                 original_feedback_signature)


def source_inputs():
    parent = R.read(ON_ROOT/'assessment.json')
    old = R.read(ON_ROOT/'protocol.json')
    assert parent['complete'] and parent['aggregate_accepted']
    assert parent['independent_histories'] == [HISTORY]
    assert parent['protocol_sha256'] == R.sha(ON_ROOT/'protocol.json')
    assert R.read(ON_ROOT/'source-validation.json')['passed']
    assert R.sha(ON_ROOT/'source-validation.json') == parent['source_validation_sha256']
    # Inherited software provenance is retained without repeatedly hashing
    # unrelated large production fields. Pin the accepted reviews and exactly
    # the controls/entry data consumed by this comparison.
    pins = {f: h for f, h in old['pinned_sha256'].items() if Path(f).is_relative_to(REPO)}
    files = [ON_ROOT/'protocol.json', ON_ROOT/'assessment.json', ON_ROOT/'source-validation.json', SOURCE/'protocol.json']
    for branch, root in [('division', ON_ROOT/'division'), ('no_division', ON_BASE)]:
        review = R.read(root/'review.json')
        assert review['aggregate_accepted']
        assert review['cell_specific_claims_qualified'] == EXPERIMENT['source_cellwise_qualification'][branch]
        assert R.sha(root/'review.json') == parent['branches'][branch]['sha256']
        files.append(root/'review.json')
        f = root/'references/protocol.json'
        assert R.sha(f) == review['pinned_sha256'][str(f)]
        files.append(f)
        for clock in ('fine', 'refined'):
            folder = root/f'h{HISTORY}_{branch}_{clock}'
            result = R.read(folder/'result.json'); assert result['passed']
            files.append(folder/'result.json')
            for name in ('history.json', 'initial-signature.json'):
                f = folder/name
                assert R.sha(f) == result['files'][name] == review['pinned_sha256'][str(f)]
                files.append(f)
            refs = [j for j in R.read(root/'references/protocol.json')['jobs'] if j['source'] == folder.name]
            assert len(refs) == 4
            for ref in refs:
                rf = root/'references'/ref['key']; rr = R.read(rf/'result.json')
                assert rr['complete'] and rr['passed']
                assert R.sha(rf/'result.json') == review['pinned_sha256'][str(rf/'result.json')]
                assert R.sha(rf/'samples.json') == rr['files']['samples.json'] == review['pinned_sha256'][str(rf/'samples.json')]
                files.extend([rf/'result.json', rf/'samples.json'])
    validation = R.read(ON_ROOT/'source-validation.json')
    for clock in ('fine', 'refined'):
        h = R.read(ENTRY/clock/'history.json'); row = h[-1]
        assert row['time'] == ORIGIN and sorted(row['addresses']) == ADDRESSES and not row['dividing_ids']
        assert all(set(labels) == {0} for labels in row['profiles'].values())
        for name in ('final.npz', 'history.json'):
            f = ENTRY/clock/name
            assert R.sha(f) == old['pinned_sha256'][str(f)]
            files.append(f)
        files.append(ENTRY/clock/'result.json')
    # Pin the accepted first-history comparison and verify the same registered
    # primary metric, floor and uncertainty multiplier before replication.
    prior_file=Path(EXPERIMENT['replication_of']);prior=R.read(prior_file)
    assert prior['complete'] and prior['aggregate_accepted'] and prior['independent_histories']==[1202]
    assert prior['production_outputs_modified'] is False and prior['numerical_gates_changed'] is False
    R.verify(prior)
    first_path=Path(EXPERIMENT['replication_protocol']);first=R.read(first_path)
    assert R.sha(first_path)==prior['protocol_sha256']
    assert first['primary']['floor']==EXPERIMENT['primary_floor']
    assert first['primary']['uncertainty_multiplier']==EXPERIMENT['uncertainty_multiplier']
    files.extend([prior_file,first_path])
    stopped=Path(EXPERIMENT['recovery_of']);startup=R.read(stopped/'status.json')
    assert startup['state']=='actual_source_validation'
    assert startup['completed_new_paths']==startup['completed_new_references']==0
    assert all(not list((stopped/b).glob('h1203_*')) for b in BRANCHES)
    files.extend([stopped/'protocol.json',stopped/'status.json',stopped/'launch.json'])
    pins.update({str(f.resolve()): R.sha(f) for f in files})
    R.verify(dict(pinned_sha256=pins))
    return pins


def prepare():
    if ROOT.exists(): raise FileExistsError('Preserve previous attempt: '+str(ROOT))
    pins = source_inputs(); jobs, refs = inventory()
    old = R.read(ON_ROOT/'protocol.json'); config = deepcopy(old['config'])
    config.update(root=str(ROOT), workers=2, branches={b: dict(cg=0., ca=0., chi=0.) for b in BRANCHES})
    assert config['due'] == DUE and config['duration'] == END-ORIGIN
    first=R.read(Path(EXPERIMENT['replication_protocol']))
    for key in ('chemistry','limits','clocks','gpu_uuid','due','interval','duration','cleavage_deadline','selection'):
        assert config[key]==first['config'][key], 'Replication changes registered configuration: '+key
    assert jobs == old['jobs'] and refs == old['references']
    deps = set(HERE.glob('*.py')) | {HERE/'experiment.json', HERE/'tests.log',
        REPO/'embryo/division_feedback_assays.py', REPO/'tests/test_division_feedback.py', REPO/'tests/test_division_feedback_replication.py', REPO/'tests/test_division_feedback_replication_recovery.py',
        REPO/'docs/division_feedback_history1203.md', REPO/'docs/division_feedback_history1203_launch_recovery.md'}
    pins.update({str(f.resolve()): R.sha(f) for f in deps})
    p = dict(config=config, jobs=jobs, references=refs, pinned_sha256=pins,
        replication_of=EXPERIMENT['replication_of'], recovery_of=EXPERIMENT['recovery_of'],
        reporting_recovery='Patch writer in the actual imported audit helper; no scientific changes', comparison_histories=[1202,HISTORY], new_independent_intervention_background=True,
        created_utc=R.now(), independent_histories=[HISTORY], new_histories=0,
        source=str(ENTRY), on_root=str(ON_ROOT), on_baseline=str(ON_BASE), baseline=str(BASE),
        new_gpu_paths=4, reused_gpu_paths=4, new_cpu_references=16, reused_cpu_references=16,
        source_cell_specific_claims_qualified=False, source_cellwise_qualification=EXPERIMENT['source_cellwise_qualification'],
        scope='Common-entry withdrawal of N-dependent tension and adhesion during a 32-to-64 wave',
        intervention=dict(time=ORIGIN, changes=dict(cg=[.25, 0.], ca=[.35, 0.]), chi=0.,
            chemistry_reset=False, geometry_reset=False, inherited_prior_feedback=True),
        primary=dict(time=END, metric='family Moran excluding original sister families',
            contrast='(ON division - ON no division) - (OFF division - OFF no division)',
            floor=EXPERIMENT['primary_floor'], uncertainty_multiplier=EXPERIMENT['uncertainty_multiplier']),
        memory_backend='whole-generation-regulatory-memory-v2', force_equations_changed=False,
        actual_source_validation_required=True, fail_closed=True, next_history_queued=False)
    R.verify(p); ROOT.mkdir(); (ROOT/'sources').mkdir(); (ROOT/'validation').mkdir()
    for f in deps:
        if f.parent == HERE or f.suffix == '.md': (ROOT/'sources'/f.name).write_bytes(f.read_bytes())
    write(ROOT/'protocol.json', p)
    for branch in BRANCHES:
        root = ROOT/branch; root.mkdir(); (root/'pairs').mkdir(); (root/'references').mkdir()
        write(root/'protocol.json', dict(p, jobs=[j for j in jobs if j['branch'] == branch]))
        write(root/'references/protocol.json', dict(chemistry=config['chemistry'], limits=config['limits'],
            jobs=[j for j in refs if j['branch'] == branch]))
    write(ROOT/'status.json', dict(state='prepared', completed_new_paths=0, total_new_paths=4,
        completed_new_references=0, total_new_references=16, reused_paths=4, reused_references=16,
        independent_histories=[HISTORY], new_histories=0, updated_utc=R.now()))
    print(dict(prepared=str(ROOT), pins=len(pins), new_paths=4, reused_paths=4), flush=True)


def validate_sources():
    import numpy as np
    import torch
    from embryo.proliferation_memory_gpu import MemoryProliferationGpu as Safe
    from embryo.proliferation_memory_validation import fingerprint, validate_checkpoint
    torch.set_num_threads(1); p = R.read(ROOT/'protocol.json'); R.verify(p)
    assert os.environ['CUDA_VISIBLE_DEVICES'] == p['config']['gpu_uuid']
    begin = time.monotonic(); signatures = {}; probes = []; interventions = []; pins = {}
    for clock in ('fine', 'refined'):
        for branch in BRANCHES:
            sim = Safe.from_fresh(ENTRY/clock/'final.npz', branch, ADDRESSES, origin=ORIGIN, due=DUE)
            key = f'h{HISTORY}_{branch}_{clock}'
            before = deepcopy(fingerprint(sim)); old_signature = signature(sim)
            assert initial_state(old_signature) == initial_state(R.read(ON_BASE/f'h{HISTORY}_no_division_{clock}/initial-signature.json'))
            old_coeff = [v.cpu().numpy().copy() for v in sim.coefficients()[:2]]
            record = withdraw_feedback(sim, ORIGIN)
            assert original_feedback_signature(fingerprint(sim)) == before
            assert original_feedback_signature(signature(sim)) == old_signature
            tension, adhesion, chi, _ = sim.coefficients()
            np.testing.assert_array_equal(tension.cpu().numpy(), sim.config.surface_tension)
            expected = np.full((32, 32), sim.config.adhesion); np.fill_diagonal(expected, 0.)
            np.testing.assert_array_equal(adhesion.cpu().numpy(), expected); assert chi == 0.
            record.update(job=key, full_state_unchanged_except_cg_ca=True,
                max_relative_tension_jump=float(np.max(abs(old_coeff[0]/sim.config.surface_tension-1))),
                max_relative_adhesion_jump=float(np.max(abs(old_coeff[1]-expected))/sim.config.adhesion))
            interventions.append(record); signatures[key] = signature(sim)
            checkpoint = ROOT/'validation'/(key+'.npz')
            sim.checkpoint(checkpoint); write(checkpoint.with_suffix('.live.json'), fingerprint(sim))
            del sim; gc.collect(); torch.cuda.empty_cache()
            probes.append(validate_checkpoint(checkpoint, p['config']['limits']))
            for f in (checkpoint, checkpoint.with_suffix('.live.json'), checkpoint.with_suffix('.json')):
                pins[str(f)] = R.sha(f)
            progress = dict(state='actual_source_validation', completed_cases=[r['job'] for r in interventions],
                seconds=time.monotonic()-begin, updated_utc=R.now())
            write(ROOT/'validation/progress.json', progress); print(progress, flush=True)
    write(ROOT/'source-validation.json', dict(passed=True, signatures=signatures, probes=probes,
        interventions=interventions, pinned_sha256=pins, checked_utc=R.now(), seconds=time.monotonic()-begin,
        source_cell_specific_claims_qualified=False, source_cellwise_qualification=EXPERIMENT['source_cellwise_qualification']))


def run():
    with (ROOT/'coordinator.lock').open('w') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        p = R.read(ROOT/'protocol.json'); R.verify(p)
        assert R.read(ROOT/'status.json')['state'] == 'prepared'
        start = time.monotonic(); done = []; refs = []
        def status(state, **extra):
            write(ROOT/'status.json', dict(state=state, completed_new_paths=len(done), total_new_paths=4,
                completed_new_references=len(refs), total_new_references=16, reused_paths=4, reused_references=16,
                independent_histories=[HISTORY], new_histories=0, seconds=time.monotonic()-start,
                updated_utc=R.now(), **extra))
        def child(action, branch=None, key=None):
            if action == 'validate-source': command = [sys.executable, '-u', str(HERE/'study.py'), action]
            elif action == 'assess': command = [sys.executable, '-u', str(HERE/'assessment.py')]
            else:
                command = [sys.executable, '-u', str(HERE/'run.py'), action, '--branch', branch]
                if key: command += ['--key', key]
            env = dict(os.environ)
            if action not in ('gpu', 'validate-source'): env['CUDA_VISIBLE_DEVICES'] = ''
            subprocess.run(command, cwd=REPO, env=env, check=True)
        try:
            status('actual_source_validation', progress_file=str(ROOT/'validation/progress.json'))
            child('validate-source'); assert R.read(ROOT/'source-validation.json')['passed']
            for job in p['jobs']:
                status('gpu_running', branch=job['branch'], job=job['key'],
                    progress_file=str(ROOT/job['branch']/job['key']/'progress.json'))
                child('gpu', job['branch'], job['key']); done.append(job['key'])
            status('cpu_reference')
            with ThreadPoolExecutor(2) as pool:
                futures = {pool.submit(child, 'reference', j['branch'], j['key']): j for j in p['references']}
                for future in as_completed(futures):
                    future.result(); refs.append(futures[future]['key']); status('cpu_reference')
            for branch in BRANCHES:
                status('saved_data_review', branch=branch); child('review', branch)
                assert R.read(ROOT/branch/'review.json')['aggregate_accepted']
            status('factorial_assessment'); child('assess')
            assert R.read(ROOT/'assessment.json')['aggregate_accepted']
            R.verify(p); status('complete_reviewed', passed=True, next_history_queued=False)
        except Exception:
            status('failed', passed=False, error=traceback.format_exc()); raise


if __name__ == '__main__':
    parser = argparse.ArgumentParser(); parser.add_argument('action', choices=['prepare', 'validate-source', 'run'])
    args = parser.parse_args()
    if args.action == 'prepare': prepare()
    elif args.action == 'validate-source': validate_sources()
    else: run()
