"""Prepare, run, or re-assess the bounded common-ligand control on CPU."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[3]))

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime, timezone
import fcntl
import itertools
import multiprocessing
import os
import platform
import time
import traceback

import numpy as np
import scipy

from embryo.common_ligand import assess, digest, read, worker
from embryo.frozen_assays import write
from embryo.regulatory_response import indices

REPO = Path(__file__).resolve().parents[3]
CONFIG = REPO/'docs/common_ligand_config.json'


def now():
    return datetime.now(timezone.utc).isoformat()


def verify(protocol):
    for path, expected in protocol['pinned_sha256'].items():
        if digest(path) != expected:
            raise ValueError('Changed pinned file: '+path)


def prepare():
    config = read(CONFIG); root = Path(config['root']); parent = Path(config['parent'])
    if root.exists():
        raise FileExistsError('Preserve earlier attempts: '+str(root))
    review_file = REPO/'docs/daughter_response_final_review.json'
    review = read(review_file); old = read(parent/'protocol.json')
    reviewed_hashes = {str(Path(path).resolve()): value for path, value in review['verified_hashes'].items()}
    if not (review['passed'] and review['complete'] and read(parent/'assessment.json')['passed']):
        raise ValueError('Accepted completed source required')
    if digest(parent/'protocol.json') != review['protocol_sha256']:
        raise ValueError('Source protocol changed since acceptance')
    jobs = []; consumed = [parent/'protocol.json']; metadata_files = [parent/'assessment.json']
    for stage, branch, clock, recipient in itertools.product(
            ('mothers', 'daughters'), ('control', 'combined'), ('fine', 'refined'), ('N_high', 'G_high')):
        snapshot = parent/'snapshots'/f'{stage}_{branch}_{clock}.json'
        stem = parent/stage/f'{branch}_{clock}__{recipient}__crossed__0'
        record = read(stem.with_suffix('.json'))
        if not (record['passed'] and record['pulse'] == 0 and record['state'] == 'crossed'):
            raise ValueError('Invalid source case')
        target, donor = indices(read(snapshot), old['selected'], recipient)
        expected_arrays = reviewed_hashes.get(str(stem.with_suffix('.npz').resolve()))
        if (record['stage'], record['branch'], record['clock'], record['recipient'],
                record['target'], record['donor'], record['sha256']) != (
                stage, branch, clock, recipient, target, donor, expected_arrays):
            raise ValueError('Source metadata disagrees with accepted arrays or ancestry')
        jobs.append(dict(key=f'{stage}_{branch}_{clock}_{recipient}', stage=stage,
                         branch=branch, clock=clock, recipient=recipient,
                         snapshot=str(snapshot), source_arrays=str(stem.with_suffix('.npz')),
                         source_record=str(stem.with_suffix('.json'))))
        consumed += [snapshot, stem.with_suffix('.npz')]
        metadata_files.append(stem.with_suffix('.json'))
    # Revalidate the exact small files consumed, against the completed review.
    # Do not reread unrelated multi-gigabyte mechanics checkpoints.
    pins = {}
    for file in set(consumed):
        expected = reviewed_hashes.get(str(file.resolve()))
        if expected is None or digest(file) != expected:
            raise ValueError('Consumed source not verified by the completed audit: '+str(file))
        pins[str(file)] = expected
    # The prior audit hashes arrays and snapshots, not every JSON wrapper.
    # Bind validated wrappers now; exact source reruns separately audit their arrays.
    for file in metadata_files:
        pins[str(file)] = digest(file)
    snapshot = read(parent/'snapshots/daughters_control_refined.json')
    selected = old['selected']
    if [selected[k]['mother'] for k in ('N_high', 'G_high')] != [30, 23]:
        raise ValueError('Unexpected preselected families')
    initial = {}
    for name in ('N_high', 'G_high'):
        target, _ = indices(snapshot, selected, name)
        initial[name] = (np.asarray(snapshot['amounts'])[:2, target]/snapshot['volumes'][target]).tolist()
    parameters = {key: snapshot['config'][key] for key in ('alpha', 'K', 'tau_g')}
    for key in ('duration', 'interval', 'max_step', 'tolerances'):
        if config[key] != old['config']['frozen'][key]:
            raise ValueError('Original source solver setting changed: '+key)
    for job in jobs:
        other = read(job['snapshot'])
        if parameters != {key: other['config'][key] for key in parameters}:
            raise ValueError('Kinetic parameters differ')
        indices(other, selected, job['recipient'])
    extras = [CONFIG, REPO/'docs/common_ligand.md', Path(__file__), review_file,
              REPO/'tests/test_common_ligand.py']
    for module in list(sys.modules.values()):
        file = getattr(module, '__file__', None)
        if file and Path(file).resolve().is_relative_to(REPO/'embryo'):
            extras.append(Path(file))
    for file in set(extras):
        pins[str(file.resolve())] = digest(file)
    protocol = dict(config=config, source_config=old['config']['frozen'], selected=selected,
                    initials=initial, parameters=parameters, jobs=jobs, pinned_sha256=pins,
                    independent_histories=[1101], new_histories=0, created_utc=now(),
                    environment=dict(python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__))
    root.mkdir(parents=True); (root/'cases').mkdir(); (root/'sources').mkdir()
    for file in extras:
        (root/'sources'/file.name).write_bytes(file.read_bytes())
    write(root/'protocol.json', protocol)
    write(root/'status.json', dict(state='prepared', protocol_sha256=digest(root/'protocol.json'), updated_utc=now()))
    print(dict(root=str(root), cases=len(jobs), pins=len(pins), initials=initial), flush=True)


def run(root):
    with (root/'coordinator.lock').open('w') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        protocol = read(root/'protocol.json'); status = read(root/'status.json')
        if status['state'] != 'prepared' or status['protocol_sha256'] != digest(root/'protocol.json'):
            raise ValueError('A fresh prepared attempt is required')
        verify(protocol)
        for key in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
            if os.environ.get(key) != '1':
                raise ValueError('Set '+key+'=1 before launch')
        started = time.monotonic(); started_utc = now(); completed = []
        def update(state, **extra):
            write(root/'status.json', dict(state=state, started_utc=started_utc, updated_utc=now(),
                pid=os.getpid(), completed=len(completed), total=len(protocol['jobs']),
                completed_keys=completed, seconds=time.monotonic()-started, **extra))
        update('running')
        try:
            with ProcessPoolExecutor(protocol['config']['workers'], mp_context=multiprocessing.get_context('spawn')) as pool:
                pending = {pool.submit(worker, (str(root), job)): job['key'] for job in protocol['jobs']}
                try:
                    for future in as_completed(pending):
                        result = future.result(); completed.append(result['job']['key'])
                        update('running')
                        print(f"{len(completed)}/{len(pending)} {result['job']['key']} {result['seconds']:.1f}s {result['errors']}", flush=True)
                except Exception:
                    for future in pending:
                        future.cancel()
                    raise
            verify(protocol)
            result = assess(root, protocol)
            result['reviewed_utc'] = now(); write(root/'assessment.json', result)
            if not result['passed']:
                raise ValueError('Registered aggregate gate failed')
            update('complete', passed=True)
            print('Complete: '+str(root/'assessment.json'), flush=True)
        except Exception:
            update('failed', passed=False, error=traceback.format_exc())
            raise


if __name__ == '__main__':
    parser = argparse.ArgumentParser(); parser.add_argument('action', choices=('prepare', 'run', 'assess'))
    args = parser.parse_args(); root = Path(read(CONFIG)['root'])
    if args.action == 'prepare':
        prepare()
    elif args.action == 'run':
        run(root)
    else:
        protocol = read(root/'protocol.json'); verify(protocol)
        result = assess(root, protocol); result['reviewed_utc'] = now()
        write(root/'saved_data_review.json', result)
        print(dict(passed=result['passed'], cases=len(result['cases'])), flush=True)
