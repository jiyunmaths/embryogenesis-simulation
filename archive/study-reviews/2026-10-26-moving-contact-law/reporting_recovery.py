"""Explicit one-field reporting recovery; original protocol/source stay intact."""
import argparse
import fcntl
import inspect
import os
from pathlib import Path
import sys
import time

# Direct script invocation needs the repository, not the archive directory.
REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO))
import numpy as np
import torch
from embryo import moving_assays as original
from embryo.qualify_development_gpu import read, pin, digest, verify

PARENT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/moving-contact-law')
ROOT = PARENT.with_name(PARENT.name+'-reporting-recovery')
OLD = 'maxima = dict(max_volume_error=0., min_radius=1e100, max_clipping=0., dilution_amount_error=0.)'
NEW = 'maxima = dict(max_volume_error=0., min_radius=1e100, max_clipping=0., dilution_amount_error=0., volume_projection_max=0.)'


def adapted_source():
    source = inspect.getsource(original.run_path)
    if source.count(OLD) != 1:
        raise ValueError('Pinned reporting context changed')
    return source.replace(OLD, NEW)


def corrected_runner():
    namespace = dict(original.run_path.__globals__)
    exec(compile(adapted_source(), str(Path(__file__))+'::one-field-reporting-fix', 'exec'), namespace)
    return namespace['run_path']


def prepare():
    if ROOT.exists():
        raise FileExistsError(ROOT)
    p = read(PARENT/'protocol.json'); verify(p)
    status = read(PARENT/'status.json')
    if (status['state'] != 'failed' or status['error'] != "KeyError('volume_projection_max')" or
            status['qualification_complete'] != 8 or status['paths_complete'] != 0):
        raise ValueError('This recovery applies only to the recorded pre-step reporting failure')
    review_path = Path(__file__).with_name('startup_review.json')
    startup = read(review_path)
    if not startup['passed'] or startup['protocol_sha256'] != digest(PARENT/'protocol.json'):
        raise ValueError('Saved-state startup audit must pass first')
    for file, expected in startup['evidence_sha256'].items():
        if digest(file) != expected:
            raise ValueError('Reviewed preparation changed')
    first = PARENT/p['jobs'][0]['key']
    failure = read(first/'failure.json')
    if failure['physical_time'] != p['config']['origin'] or (first/'history.json').exists():
        raise ValueError('A scientific trajectory had advanced')
    # Prove the failed coordinator never changed any saved physical/correction array.
    with np.load(first/'prepared.npz') as a, np.load(first/'failure.npz') as b:
        if a.files != b.files:
            raise ValueError('Failure checkpoint schema changed')
        for name in a.files:
            np.testing.assert_array_equal(a[name], b[name], err_msg=name)
    adapted_source()
    inputs = [PARENT/'protocol.json', PARENT/'status.json', PARENT/'qualification.json',
        first/'failure.json', first/'failure.npz', review_path, review_path.with_suffix('.py')]
    for job in p['jobs']:
        inputs.extend(PARENT/job['key']/n for n in ('prepared.npz','prefix.json'))
    p = dict(p, config=dict(p['config'], root=str(ROOT)),
        recovery=dict(parent=str(PARENT), parent_protocol_sha256=digest(PARENT/'protocol.json'),
            reason='Initialize the pre-existing volume_projection_max audit accumulator; failure occurred before the first step',
            old_fragment=OLD, new_fragment=NEW, exact_failure_checkpoint_unchanged=True,
            reused_prefixes=8, source_script=str(Path(__file__).resolve())),
        source_sha256={**p['source_sha256'], **pin([Path(__file__), Path('tests/test_moving_assay_recovery.py')])},
        input_sha256={**p['input_sha256'], **pin(inputs)})
    ROOT.mkdir(parents=True)
    for job in p['jobs']:
        folder = ROOT/job['key']; folder.mkdir()
        for name in ('prepared.npz','prefix.json'):
            (folder/name).symlink_to(PARENT/job['key']/name)
    original.record(ROOT/'protocol.json', p)
    original.record(ROOT/'status.json', dict(state='prepared', protocol_sha256=digest(ROOT/'protocol.json'),
        qualification_complete=8, paths_complete=0, reused_qualification=True, updated_utc=original.now()))
    return ROOT


def run():
    p = read(ROOT/'protocol.json'); verify(p)
    state = read(ROOT/'status.json')
    if state['state'] != 'prepared' or state['protocol_sha256'] != digest(ROOT/'protocol.json'):
        raise ValueError('Fresh recovery protocol required')
    if os.environ.get('CUDA_VISIBLE_DEVICES') != p['config']['gpu_uuid']:
        raise ValueError('Wrong GPU')
    if original.provenance() != p['backend_provenance'] or original.adapter_provenance() != p['adapter_provenance']:
        raise ValueError('Numerical backend changed')
    torch.set_num_threads(1); torch.backends.cuda.matmul.allow_tf32 = False
    runner = corrected_runner(); reports = []; pairs = []; began = time.monotonic()
    with (ROOT/'run.lock').open('w') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        try:
            for i in range(0, len(p['jobs']), 2):
                for job in p['jobs'][i:i+2]:
                    original.record(ROOT/'status.json', dict(state='running', job=job['key'],
                        qualification_complete=8, reused_qualification=True, paths_complete=len(reports),
                        total_paths=8, updated_utc=original.now()))
                    reports.append(runner(ROOT, job, p))
                pairs.append(original.check_pair(ROOT, p['jobs'][i:i+2], p))
            original.record(ROOT/'summary.json', dict(passed=True, independent_review_pending=True,
                protocol_sha256=digest(ROOT/'protocol.json'), paths=reports, timestep_pairs=pairs,
                independent_histories=1, new_histories=0, seconds=time.monotonic()-began,
                qualification_parent=str(PARENT)))
            original.record(ROOT/'status.json', dict(state='completed_pending_review', paths_complete=8,
                qualification_complete=8, updated_utc=original.now(), seconds=time.monotonic()-began))
        except BaseException as error:
            original.record(ROOT/'status.json', dict(state='failed', error=repr(error),
                qualification_complete=8, paths_complete=len(reports),
                updated_utc=original.now(), seconds=time.monotonic()-began))
            raise


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action', choices=['prepare','run'])
    args = parser.parse_args()
    if args.action == 'prepare':
        print(prepare())
    else:
        run()
