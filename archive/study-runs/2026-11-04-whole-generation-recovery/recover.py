"""Fail-closed qualification followed by the original two division trajectories.

The interrupted run and completed controls are read-only sources. Engineering
recovery from count56 is not counted as an independent scientific trajectory.
Scientific paths restart at the original t=16.2 entries so their complete
per-step extrema, observations and native histories are recorded directly.
"""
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

from run import R, ROOT, OLD_ROOT, BASE, HERE, REPO, ENTRY, DUE, ORIGIN, write


def prepare():
    assert not ROOT.exists(), 'Preserve existing attempts'
    old = R.read(OLD_ROOT/'protocol.json'); R.verify(old)
    assert R.read(OLD_ROOT/'status.json')['state'] == 'failed'
    control = R.read(BASE/'review.json')
    assert control['aggregate_accepted'] and control['cell_specific_claims_qualified']
    R.verify(control)
    review = REPO/'archive/study-reviews/2026-11-04-whole-generation/review.json'
    inspected = R.read(review)
    assert inspected['review_integrity_passed'] and not inspected['overall_accepted']
    candidate = Path(inspected['checkpoint_candidate']['file'])
    assert R.sha(candidate) == inspected['pinned_sha256'][str(candidate)]
    files = list(HERE.glob('*.py'))+[HERE/'experiment.json', HERE/'tests.log', review,
        REPO/'embryo/proliferation_memory_gpu.py', REPO/'embryo/proliferation_memory_validation.py',
        REPO/'tests/test_proliferation_memory.py', REPO/'docs/whole_generation_memory_recovery.md',
        OLD_ROOT/'protocol.json', OLD_ROOT/'status.json', BASE/'review.json',
        BASE/'original-reproduction.json', OLD_ROOT/'source-validation.json',
        candidate, candidate.with_suffix('.live.json'),
        candidate.parent/'history.json', candidate.parent/'events.json', candidate.parent/'mechanical-events.json']
    pins = dict(old['pinned_sha256']); pins.update(control['pinned_sha256'])
    pins.update({str(p):R.sha(p) for p in files})
    p = deepcopy(old)
    p.update(created_utc=R.now(), baseline=str(BASE), recovery_of=str(OLD_ROOT),
        scope='Original whole-generation assay; immutable controls reused; two new full division paths',
        reused_gpu_paths=2, new_gpu_paths=2, reused_cpu_references=8, new_cpu_references=8,
        memory_backend='whole-generation-regulatory-memory-v2', pinned_sha256=pins)
    p['config']['root'] = str(ROOT)
    ROOT.mkdir(); (ROOT/'validation').mkdir(); (ROOT/'division').mkdir()
    (ROOT/'division/pairs').mkdir(); (ROOT/'division/references').mkdir()
    # Source-validation evidence is retained verbatim, with new-adapter equality
    # separately mandatory in qualification.json before either scientific path.
    (ROOT/'source-validation.json').write_bytes((OLD_ROOT/'source-validation.json').read_bytes())
    write(ROOT/'protocol.json', p)
    jobs = [j for j in p['jobs'] if j['branch'] == 'division']
    refs = [j for j in p['references'] if j['branch'] == 'division']
    write(ROOT/'division/protocol.json', dict(p, jobs=jobs))
    write(ROOT/'division/references/protocol.json', dict(chemistry=p['config']['chemistry'], limits=p['config']['limits'], jobs=refs))
    write(ROOT/'status.json', dict(state='prepared', completed_paths=2, total_paths=4,
        completed_references=8, total_references=16, reused_controls=True, independent_histories=[1203],
        new_histories=0, updated_utc=R.now(), protocol_sha256=R.sha(ROOT/'protocol.json')))
    print(dict(prepared=str(ROOT), pinned_files=len(pins)), flush=True)


def qualify():
    import numpy as np
    import torch
    from embryo.proliferation_gpu import ProliferationGpu as Legacy
    from embryo.proliferation_memory_gpu import MemoryProliferationGpu as Safe
    from embryo.proliferation_memory_validation import validate_checkpoint, fingerprint
    from embryo.fresh_regulatory_assays import observe, event_gate
    torch.set_num_threads(1)
    p = R.read(ROOT/'protocol.json'); R.verify(p); limits = p['config']['limits']
    assert os.environ['CUDA_VISIBLE_DEVICES'] == p['config']['gpu_uuid']
    start = time.monotonic(); reports = {}; candidates = {}
    sources = [('entry_fine', ENTRY/'fine/final.npz'), ('entry_refined', ENTRY/'refined/final.npz'),
               ('count56', OLD_ROOT/'division/h1203_division_fine/count56.npz')]
    for label, source in sources:
        def load(cls):
            if label == 'count56':
                return cls.restore(source) if cls is Legacy else cls.import_legacy(source)
            return cls.from_fresh(source, 'division', sorted(DUE), origin=ORIGIN, due=DUE)
        baseline = load(Legacy); signatures = []
        for k in range(9):
            if k: baseline.step()
            signatures.append(fingerprint(baseline))
        del baseline; gc.collect(); torch.cuda.empty_cache()
        sim = load(Safe); checkpoint = ROOT/'validation'/(label+'.npz')
        for k in range(9):
            if k: sim.step()
            assert fingerprint(sim) == signatures[k], (label, k, 'legacy/new arithmetic mismatch')
            if k == 0:
                sim.checkpoint(checkpoint); write(checkpoint.with_suffix('.live.json'), fingerprint(sim))
        del sim; gc.collect(); torch.cuda.empty_cache()
        # Complete live-state equality and every one of eight exact steps above
        # include the carry, native geometry, event maps, budgets and RNGs.
        candidates[label] = checkpoint
        reports[label] = dict(legacy_new_exact_steps=8, complete_fingerprint_exact=True,
            source=str(source), source_sha256=R.sha(source), checkpoint=str(checkpoint), checkpoint_sha256=R.sha(checkpoint))
        write(ROOT/'validation/prefix-progress.json', dict(state='prefix_passed', completed=list(reports), updated_utc=R.now()))
        print(label, 'legacy/new full-state 8-step equality passed', flush=True)
    # Probe one active checkpoint before testing the actual remaining births.
    first_probe = validate_checkpoint(candidates['count56'], limits)
    sim = Safe.restore(candidates['count56']); torch.cuda.reset_peak_memory_stats()
    initial_events = len(sim.event_audits); maximum = 0.; minimum = float('inf'); last = 0.
    observed_old = {row['time']:row for row in R.read(OLD_ROOT/'division/h1203_division_fine/history.json')}
    old_events = R.read(OLD_ROOT/'division/h1203_division_fine/mechanical-events.json')
    matched_observations = 0; births = []
    wave_start = time.monotonic()
    while sim.time < p['config']['cleavage_deadline']-1e-12:
        sim.step(); quality = sim.audit()
        maximum = max(maximum, quality['max_volume_error']); minimum = min(minimum, quality['min_radius'])
        assert quality['dilution_amount_error'] <= 2e-14
        if len(sim.event_audits)-initial_events > len(births):
            for event in sim.event_audits[initial_events+len(births):]:
                event_gate(event); births.append(dict(time=event['time'], cells=len(event['ids_after'])))
            if len(sim.event_audits) <= len(old_events):
                assert sim.event_audits == old_events[:len(sim.event_audits)]
        if sim.step_number % round(.15/sim.config.dt) == 0:
            row = observe(sim, p['config']['chemistry'])
            if row['time'] in observed_old:
                assert row == observed_old[row['time']], ('saved partial observation mismatch', row['time'])
                matched_observations += 1
        elapsed = time.monotonic()-wave_start
        if elapsed-last >= 30 or len(sim.ids) == 64:
            write(ROOT/'validation/wave-progress.json', dict(state='actual_birth_qualification', time=sim.time,
                end=p['config']['cleavage_deadline'], cells=len(sim.ids), completed_new_births=len(births),
                active_furrows=len(sim.host.divisions), seconds=elapsed, updated_utc=R.now(),
                gpu_allocated=torch.cuda.memory_allocated(), gpu_reserved=torch.cuda.memory_reserved(),
                gpu_peak_allocated=torch.cuda.max_memory_allocated(), gpu_peak_reserved=torch.cuda.max_memory_reserved()))
            print('actual wave', sim.time, 'cells', len(sim.ids), flush=True); last = elapsed
        if len(sim.ids) == 64 and not sim.host.divisions:
            break
    assert len(sim.ids) == 64 and len(births) == 8 and len(sim.event_audits) == 63 and not sim.host.divisions
    assert sim.time <= p['config']['cleavage_deadline'] and matched_observations >= 4
    assert sim.regulatory.max_budget_error < limits['continuous_budget']
    assert sim.regulatory.max_event_error < limits['event_budget']
    peak = torch.cuda.max_memory_allocated(); reserved = torch.cuda.max_memory_reserved()
    total = torch.cuda.get_device_properties(0).total_memory
    assert reserved < total-512*1024**2, 'Require at least 512 MiB allocator headroom'
    end_time = sim.time
    checkpoint = ROOT/'validation/actual64.npz'
    sim.checkpoint(checkpoint); write(checkpoint.with_suffix('.live.json'), fingerprint(sim))
    del sim; gc.collect(); torch.cuda.empty_cache()
    final_probe = validate_checkpoint(checkpoint, limits)
    result = dict(passed=True, independent_histories=[1203], new_histories=0, scientific_evidence=False,
        prefix_comparisons=reports, active_checkpoint_probe=first_probe, final_checkpoint_probe=final_probe,
        actual_births=births, final_cells=64, final_time=end_time, matched_old_partial_observations=matched_observations,
        old_completed_births_reproduced_exactly=True, max_volume_error=maximum, min_radius=minimum,
        peak_gpu_allocated=peak, peak_gpu_reserved=reserved, total_gpu_memory=total,
        seconds=time.monotonic()-start, completed_utc=R.now(), protocol_sha256=R.sha(ROOT/'protocol.json'))
    write(ROOT/'qualification.json', result)
    print('Actual-state memory qualification PASSED', result['seconds'], flush=True)


def run():
    with (ROOT/'coordinator.lock').open('w') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX|fcntl.LOCK_NB)
        p = R.read(ROOT/'protocol.json'); R.verify(p)
        assert R.read(ROOT/'status.json')['state'] == 'prepared'
        start = time.monotonic(); done = []; refs = []
        def status(state, **extra):
            write(ROOT/'status.json', dict(state=state, completed_paths=2+len(done), total_paths=4,
                completed_references=8+len(refs), total_references=16, reused_controls=True,
                completed_new_paths=len(done), total_new_paths=2, completed_new_references=len(refs), total_new_references=8,
                independent_histories=[1203], new_histories=0, seconds=time.monotonic()-start,
                updated_utc=R.now(), **extra))
        def child(action, key=None):
            if action == 'qualify': cmd = [sys.executable, '-u', str(HERE/'recover.py'), 'qualify']
            else:
                cmd = [sys.executable, '-u', str(HERE/'run.py'), action, '--branch', 'division']
                if key: cmd += ['--key', key]
            env = dict(os.environ)
            if action not in ('gpu', 'qualify'): env['CUDA_VISIBLE_DEVICES'] = ''
            subprocess.run(cmd, cwd=REPO, env=env, check=True)
        try:
            status('memory_qualification'); child('qualify')
            assert R.read(ROOT/'qualification.json')['passed']
            # Restart scientific paths at the original entries rather than
            # treating engineering recovery as a complete scientific trajectory.
            for job in [j for j in p['jobs'] if j['branch'] == 'division']:
                status('gpu_running', branch='division', job=job['key'], progress_file=str(ROOT/'division'/job['key']/'progress.json'))
                child('gpu', job['key']); done.append(job['key'])
            status('cpu_reference', branch='division')
            with ThreadPoolExecutor(2) as pool:
                futures = {pool.submit(child, 'reference', j['key']):j for j in p['references'] if j['branch'] == 'division'}
                for future in as_completed(futures):
                    future.result(); refs.append(futures[future]['key']); status('cpu_reference', branch='division')
            status('saved_data_review', branch='division'); child('review')
            report = R.read(ROOT/'division/review.json'); assert report['aggregate_accepted']
            R.verify(p); R.verify(R.read(BASE/'review.json'))
            write(ROOT/'assessment.json', dict(complete=True, aggregate_accepted=True, independent_histories=[1203],
                new_histories=0, completed_gpu_paths=4, reused_gpu_paths=2, completed_cpu_references=16, reused_cpu_references=8,
                branches={b:dict(file=str(f), sha256=R.sha(f)) for b,f in [('no_division',BASE/'review.json'),('division',ROOT/'division/review.json')]},
                source_validation_sha256=R.sha(ROOT/'source-validation.json'), qualification_sha256=R.sha(ROOT/'qualification.json'),
                original_reproduction_sha256=R.sha(BASE/'original-reproduction.json'),
                formation_during_division=report['formation_during_division']['pair_overlap'],
                protocol_sha256=R.sha(ROOT/'protocol.json'), completed_utc=R.now(),
                biological_identity_established=False, next_history_queued=False, failed_attempt_preserved=str(OLD_ROOT)))
            status('complete_reviewed', passed=True, next_history_queued=False)
        except Exception:
            status('failed', passed=False, error=traceback.format_exc()); raise


if __name__ == '__main__':
    parser = argparse.ArgumentParser(); parser.add_argument('action', choices=['prepare','qualify','run'])
    action = parser.parse_args().action
    if action == 'prepare': prepare()
    elif action == 'qualify': qualify()
    else: run()
