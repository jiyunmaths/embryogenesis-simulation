"""Recover the specific contact-index JSON failure without rewriting old evidence."""
import argparse
import copy
import fcntl
import json
import os
from pathlib import Path
import shutil
import sys
import time

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO))
import numpy as np
import torch
from embryo import mechanics_assays as assay

PARENT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/moving-mechanics')
ROOT = PARENT.with_name('moving-mechanics-reporting-recovery')
FAILED = 'h1103_combined_fine'
REMAINING = 'h1103_combined_refined'
EXPECTED_ERROR = "TypeError('Object of type int64 is not JSON serializable')"


def prepare():
    if ROOT.exists():
        raise FileExistsError(ROOT)
    old = assay.read(PARENT/'protocol.json')
    status = assay.read(PARENT/'status.json')
    failure = assay.read(PARENT/FAILED/'failure.json')
    assert status['state'] == 'failed' and status['error'] == EXPECTED_ERROR
    assert failure['error'] == EXPECTED_ERROR and failure['physical_time'] == 318.015
    snapshot = REPO/'archive/study-source-snapshots/2026-10-27-moving-mechanics'
    changed = {}
    for filename, before in old['source_sha256'].items():
        path = Path(filename); after = assay.digest(path)
        if after != before:
            relative = path.relative_to(REPO)
            assert str(relative) in ['embryo/mechanics_assays.py', 'tests/test_mechanics_assays.py']
            assert assay.digest(snapshot/relative) == before
            changed[filename] = dict(before=before, after=after, original=str(snapshot/relative))
    assert len(changed) == 2
    # Prove the only runner change converts two report-index lists to Python int.
    original = (snapshot/'embryo/mechanics_assays.py').read_text()
    repaired = original.replace('gains.update(map(tuple, np.argwhere(gained)))',
        'gains.update(tuple(map(int, edge)) for edge in np.argwhere(gained))').replace(
        'losses.update(map(tuple, np.argwhere(lost)))',
        'losses.update(tuple(map(int, edge)) for edge in np.argwhere(lost))')
    assert repaired == (REPO/'embryo/mechanics_assays.py').read_text()
    for filename, expected in old['input_sha256'].items():
        assert assay.digest(filename) == expected
    evidence = [PARENT/'protocol.json', PARENT/'status.json', PARENT/'prefixes.json', PARENT/'stage-e6.json']
    for job in old['jobs']:
        folder = PARENT/job['key']
        evidence.extend(folder/name for name in ['prefix.json','short-result.json','history.json','progress.json'])
        if job['key'] not in [FAILED, REMAINING]:
            result = assay.read(folder/'result.json')
            assert result['passed'] and result['elapsed'] == 60
            assert assay.digest(folder/'history.json') == result['history_sha256']
            assert assay.digest(folder/'final.npz') == result['checkpoint_sha256']
            evidence.extend([folder/'result.json', folder/'final.npz'])
        else:
            assert not (folder/'result.json').exists()
            evidence.append(folder/'short.npz')
    evidence.extend(PARENT/FAILED/name for name in ['failure.json','failure.npz','final.npz'])
    pairs = sorted(PARENT.glob('*-e60-pair.json'))
    assert len(pairs) == 11 and all(assay.read(p)['passed'] for p in pairs)
    assert assay.read(PARENT/REMAINING/'progress.json')['elapsed'] == 6
    assert not (PARENT/REMAINING/'final.npz').exists()
    evidence.extend(pairs)
    p = copy.deepcopy(old)
    p['config']['root'] = str(ROOT)
    p['recovery'] = dict(parent=str(PARENT), parent_protocol_sha256=assay.digest(PARENT/'protocol.json'),
        created_utc=assay.now(), failure=EXPECTED_ERROR, reporting_changes=changed,
        completed_paths_reused=22, endpoint_report_to_recover=FAILED, remaining_path=REMAINING,
        numerical_solver_unchanged=True, thresholds_and_horizons_unchanged=True)
    p['source_sha256'].update(assay.pin([Path(f) for f in changed]+[Path(__file__)]))
    p['input_sha256'].update(assay.pin(evidence))
    ROOT.mkdir()
    for job in p['jobs']:
        src = PARENT/job['key']; dest = ROOT/job['key']
        if job['key'] not in [FAILED, REMAINING]:
            dest.symlink_to(src, target_is_directory=True)
            continue
        dest.mkdir()
        names = ['prefix.json','short.npz','short-result.json','history.json','progress.json']
        if job['key'] == FAILED:
            names.append('final.npz')
        for name in names:
            if job['key'] == REMAINING and name in ['history.json','progress.json']:
                shutil.copyfile(src/name, dest/name)
            else:
                (dest/name).symlink_to(src/name)
    for source in [PARENT/'prefixes.json', PARENT/'stage-e6.json', *pairs]:
        (ROOT/source.name).symlink_to(source)
    assay.record(ROOT/'protocol.json', p)
    assay.record(ROOT/'status.json', dict(state='prepared', recovery=True,
        updated_utc=assay.now(), protocol_sha256=assay.digest(ROOT/'protocol.json')))
    print(ROOT, flush=True)


def recover_endpoint(p):
    folder = ROOT/FAILED
    job = next(j for j in p['jobs'] if j['key'] == FAILED)
    rows = assay.read(folder/'history.json'); progress = assay.read(folder/'progress.json')
    assert len(rows) == 201 and rows[-1]['elapsed'] == progress['elapsed'] == 60
    sim = assay.MatureMechanicsGpu.restore(folder/'final.npz')
    assert sim.time == 318 and sim.step_number == 169600
    current = assay.observation(sim, job, p)
    for key in ['chemistry','volumes','centers','polarity','delta','ids','parents','support','shape_covariance']:
        np.testing.assert_allclose(current[key], rows[-1][key], rtol=0, atol=1e-12)
    assert assay.path_quality(sim.audit(), p['physical_limits'])
    clone = assay.MatureMechanicsGpu.restore(folder/'final.npz')
    assay.exact(sim, clone)
    for _ in range(8):
        sim.step(); clone.step(); assay.exact(sim, clone)
        assert assay.path_quality(sim.audit(), p['physical_limits'])
        assert assay.path_quality(clone.audit(), p['physical_limits'])
    del clone
    previous = assay.MatureMechanicsGpu.restore(PARENT/FAILED/'failure.npz')
    assay.exact(sim, previous)
    del sim, previous
    torch.cuda.empty_cache()
    report = dict(passed=True, job=FAILED, elapsed=60., audit=progress['audit'],
        exact_restart_steps=8, seconds=progress['seconds'],
        seconds_scope='Original integration duration only; lost report timing cannot be reconstructed.',
        checkpoint_sha256=assay.digest(folder/'final.npz'), history_sha256=assay.digest(folder/'history.json'),
        contact_changes=assay.stable_contact_changes(rows, 1.5, .3),
        recovery=dict(original_endpoint_reused=True, endpoint_observation_checked=True,
            exact_replay_repeated=True, original_post_replay_failure_state_matches=True,
            scientific_state_is_final_not_failure=True, original_failure=str(PARENT/FAILED/'failure.json')))
    assay.record(folder/'result.json', report)
    print('Endpoint recovered', json.dumps(report['contact_changes']), flush=True)


def run():
    p = assay.read(ROOT/'protocol.json')
    assert assay.read(ROOT/'status.json')['state'] == 'prepared'
    assert os.environ.get('CUDA_VISIBLE_DEVICES') == p['config']['gpu_uuid']
    assay.verify(p)
    assert assay.provenance() == p['backend_provenance']
    torch.set_num_threads(1)
    began = time.monotonic()
    with (ROOT/'run.lock').open('x') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        try:
            assay.record(ROOT/'status.json', dict(state='recovering_report', job=FAILED, updated_utc=assay.now()))
            recover_endpoint(p)
            job = next(j for j in p['jobs'] if j['key'] == REMAINING)
            assay.record(ROOT/'status.json', dict(state='moving_test', job=REMAINING,
                stage_end=60., stage_paths_complete=23, stage_pairs_complete=11, total_paths=24,
                updated_utc=assay.now(), recovery=True))
            assay.run_segment(ROOT, job, p, 60.)
            assay.check_pair(ROOT, p['jobs'][-2:], p, 60.)
            paths = [assay.read(ROOT/j['key']/'result.json') for j in p['jobs']]
            pairs = [assay.read(ROOT/f"h{j['history']}_{j['branch']}-e60-pair.json") for j in p['jobs'][::2]]
            assert all(r['passed'] for r in paths+pairs)
            assay.record(ROOT/'stage-e60.json', dict(passed=True, paths=paths, pairs=pairs))
            short = assay.read(ROOT/'stage-e6.json')
            summary = dict(passed=True, independent_review_pending=True, independent_histories=3, new_histories=0,
                prefixes=assay.read(ROOT/'prefixes.json')['results'], paths=short['paths']+paths,
                pairs=short['pairs']+pairs, science=assay.science_summary(ROOT,p),
                recovery=p['recovery'], seconds=time.monotonic()-began, seconds_scope='Recovery process only')
            assay.record(ROOT/'summary.json', summary)
            assay.record(ROOT/'status.json', dict(state='completed_pending_review', paths_complete=24,
                updated_utc=assay.now(), seconds=time.monotonic()-began, recovery=True))
        except BaseException as error:
            assay.record(ROOT/'status.json', dict(state='failed', error=repr(error), updated_utc=assay.now(), recovery=True))
            raise


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action', choices=['prepare','run'])
    args = parser.parse_args()
    (prepare if args.action == 'prepare' else run)()
