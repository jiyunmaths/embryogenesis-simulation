"""Resume missing daughter-response work without rewriting the failed attempt."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
import argparse
import copy
import fcntl
import json
import tempfile
import time
import traceback

from embryo.response_recovery_workers import coordinator, install

RUN = coordinator()
REPO = RUN.REPO
ORIGINAL = Path(RUN.read(RUN.CONFIG)['root'])
ROOT = ORIGINAL/'worker-recovery'
REUSED = ('no_division_control_fine', 'no_division_control_refined')


def assert_same_design(original, recovered):
    """Storage/provenance metadata may change; every scientific setting must match."""
    normalized = copy.deepcopy(recovered)
    normalized['config']['root'] = original['config']['root']
    for key in ('pinned_sha256', 'created_utc'):
        normalized[key] = original[key]
    normalized.pop('recovery', None)
    if normalized != original:
        raise ValueError('Recovery changed the registered scientific protocol')


def verify_reuse(root, p):
    for relative, source in p['recovery']['reused_files'].items():
        target = root/relative
        if not target.is_symlink() or target.resolve() != Path(source).resolve():
            raise ValueError(f'Unexpected recovery input: {relative}')
        if RUN.sha(target) != p['pinned_sha256'][source]:
            raise ValueError(f'Changed recovery input: {relative}')


def prepare():
    assert not ROOT.exists(), 'Preserve existing recovery attempts'
    original = RUN.read(ORIGINAL/'protocol.json')
    RUN.BASE.verify(original)
    assert RUN.read(ORIGINAL/'status.json')['state'] == 'failed'
    failure = RUN.read(ORIGINAL/'failure.json')['error']
    assert 'PicklingError' in failure and 'response_amount_audit' in failure
    review = RUN.read(REPO/'docs/daughter_response_review.json')
    assert review['data_review_passed'] and not review['whole_experiment_accepted']
    for path, digest in review['verified_hashes'].items():
        assert RUN.sha(path) == digest, path
    daughters = RUN.read(ORIGINAL/'daughters/assessment.json')
    assert daughters['complete'] and daughters['passed'] and daughters['categorical_agreement']
    assert daughters['cases'] == 72 and daughters['adaptive_integrations'] == 288
    for key in REUSED:
        result = RUN.read(ORIGINAL/key/'result.json')
        assert result['passed'] and all(result['checks'].values())
        assert RUN.read(ORIGINAL/f'{key}_preflight.json')['passed']
        for name, digest in result['files'].items():
            assert RUN.sha(ORIGINAL/key/name) == digest

    p = copy.deepcopy(original)
    p['config']['root'] = str(ROOT)
    p['created_utc'] = RUN.now()
    # Record the entire failed attempt before creating the recovery subtree.
    old_files = [f for f in ORIGINAL.rglob('*') if f.is_file()]
    extras = [Path(__file__), REPO/'embryo/response_recovery_workers.py',
              REPO/'tests/test_daughter_response_recovery.py',
              REPO/'docs/daughter_response_recovery.md',
              REPO/'docs/daughter_response_review.md', REPO/'docs/daughter_response_review.json',
              REPO/'archive/study-reviews/2026-10-29-daughter-response/review_completed.py']
    for f in old_files+extras:
        p['pinned_sha256'][str(f.resolve())] = RUN.sha(f)
    reuse = {}
    for f in (ORIGINAL/'daughters').iterdir():
        if f.is_file():
            reuse[str(f.relative_to(ORIGINAL))] = str(f.resolve())
    for f in (ORIGINAL/'snapshots').iterdir():
        if f.is_file():
            reuse[str(f.relative_to(ORIGINAL))] = str(f.resolve())
    for key in REUSED:
        for f in (ORIGINAL/key).iterdir():
            assert f.is_file(), 'Do not reuse partial reference folders'
            reuse[str(f.relative_to(ORIGINAL))] = str(f.resolve())
        f = ORIGINAL/f'{key}_preflight.json'
        reuse[f.name] = str(f.resolve())
    p['recovery'] = dict(original_root=str(ORIGINAL), original_protocol_sha256=RUN.sha(ORIGINAL/'protocol.json'),
        reason='Importable worker wrappers; numerical functions and scientific protocol unchanged',
        reused_files=reuse, reused_gpu_jobs=list(REUSED), reused_frozen_cases=72,
        remaining_gpu_jobs=2, remaining_frozen_cases=72)
    assert_same_design(original, p)
    ROOT.mkdir()
    for sub in ('sources', 'pairs', 'snapshots', 'daughters'):
        (ROOT/sub).mkdir()
    for relative, source in reuse.items():
        target = ROOT/relative
        target.parent.mkdir(exist_ok=True)
        target.symlink_to(source)
    for f in extras:
        (ROOT/'sources'/f.name).write_bytes(f.read_bytes())
    RUN.write(ROOT/'protocol.json', p)
    verify_reuse(ROOT, p)
    RUN.write(ROOT/'status.json', dict(state='prepared', updated_utc=RUN.now(),
              reused_gpu_jobs=list(REUSED), reused_frozen_cases=72))
    print(json.dumps(dict(root=str(ROOT), pins=len(p['pinned_sha256']), reused_files=len(reuse),
                          protocol_sha256=RUN.sha(ROOT/'protocol.json'))), flush=True)


def pipeline():
    lock = (ROOT/'run.lock').open('w')
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    assert RUN.read(ROOT/'status.json')['state'] == 'prepared', 'Do not overwrite an attempt'
    p = RUN.read(ROOT/'protocol.json')
    assert_same_design(RUN.read(ORIGINAL/'protocol.json'), p)
    install()
    RUN.torch.set_num_threads(1)
    begin = time.monotonic()
    try:
        RUN.BASE.verify(p)
        verify_reuse(ROOT, p)
        daughters = RUN.read(ROOT/'daughters/assessment.json')
        controls = []
        for branch in ('control', 'combined'):
            jobs = [j for j in p['jobs'] if j['branch'] == branch]
            for job in jobs:
                if job['key'] in p['recovery']['reused_gpu_jobs']:
                    print('Reusing completed GPU path:', job['key'], flush=True)
                    continue
                RUN.write(ROOT/'status.json', dict(state='gpu_preflight', job=job['key'], updated_utc=RUN.now()))
                with tempfile.TemporaryDirectory(prefix='daughter-recovery-preflight-') as tmp:
                    probe = RUN.preflight_job(p, job, Path(tmp))
                RUN.write(ROOT/f"{job['key']}_preflight.json", probe)
                RUN.live(ROOT, p, job)
            controls.append(RUN.paired_controls(ROOT, p, jobs))
            print('Completed independent control audit:', branch, flush=True)
        mothers = RUN.frozen_stage(ROOT, p, 'mothers')
        assert daughters['categorical_agreement'] and mothers['categorical_agreement']
        RUN.BASE.verify(p)
        verify_reuse(ROOT, p)
        RUN.final_report(ROOT, p, daughters, mothers, controls, time.monotonic()-begin)
        RUN.write(ROOT/'status.json', dict(state='complete', passed=True,
                  seconds=time.monotonic()-begin, updated_utc=RUN.now()))
    except Exception:
        RUN.write(ROOT/'failure.json', dict(error=traceback.format_exc(), updated_utc=RUN.now()))
        RUN.write(ROOT/'status.json', dict(state='failed', updated_utc=RUN.now()))
        raise
    finally:
        lock.close()


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('stage', choices=('prepare', 'run'))
    args = parser.parse_args()
    prepare() if args.stage == 'prepare' else pipeline()
