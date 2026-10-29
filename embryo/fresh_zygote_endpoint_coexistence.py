"""Frozen chemical coexistence on qualified fresh-history maintenance endpoints."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import fcntl
import json
import multiprocessing
from pathlib import Path
import time

import numpy as np

from .feedback_long import digest
from .neighbor_context import validate_graph
from .parameter_robustness import CRITERIA, worker, verify
from .resolution import write_json

PARENT = Path('output/studies/fresh-zygote-maintenance')
ASSESSMENT = Path('docs/fresh_zygote_maintenance_assessment.json')
ROOT = Path('output/studies/fresh-zygote-endpoint-coexistence')


def strict_outcome(result):
    """Require actual near-uniform returns, not only a stable uniform Jacobian."""
    trials = result['trials']
    numerical = bool(result['numerical_pass'])
    returned = len(trials) == 5 and all(t['endpoint_kind'] == 'uniform' for t in trials[3:])
    coexistence = numerical and result['all_trials_settled'] and result['maintenance_supported'] and result['uniform_stable'] and returned
    phase = result['phase']
    if phase == 'coexistence' and not coexistence:
        phase = 'mixed_sampled_basins' if result['all_trials_settled'] else 'unresolved'
    return dict(numerical_pass=numerical, all_trials_settled=bool(result['all_trials_settled']),
                maintenance_supported=bool(result['maintenance_supported']),
                uniform_stable=bool(result['uniform_stable']), uniform_perturbations_return=returned,
                local_coexistence_supported=bool(coexistence),
                initiation_supported=bool(result['initiation_supported']), phase=phase)


def prepare(root=ROOT):
    root = Path(root).absolute()
    if root.exists():
        raise FileExistsError('Never overwrite an existing study')
    accepted = json.loads(ASSESSMENT.read_text())
    if not accepted['scoped_maintenance_timestep_accepted'] or not accepted['maintenance_240_qualified']:
        raise ValueError('Qualified maintenance required')
    review_path = Path(accepted['independent_review']['path'])
    if digest(review_path) != accepted['independent_review']['sha256']:
        raise ValueError('Changed independent parent review')
    review = json.loads(review_path.read_text())
    parent = json.loads((PARENT / 'protocol.json').read_text())
    if digest(PARENT / 'protocol.json') != accepted['protocol_sha256'] or not review['review_completed']:
        raise ValueError('Changed parent protocol')
    sources = {str(p.absolute()): digest(p) for p in sorted(Path('embryo').glob('*.py'))}
    sources.update({str(Path('tests/test_fresh_zygote_endpoint_coexistence.py').absolute()): digest('tests/test_fresh_zygote_endpoint_coexistence.py')})
    inputs = {str(p.absolute()): digest(p) for p in [ASSESSMENT, review_path, PARENT/'protocol.json', PARENT/'summary.json']}
    inputs[str(Path('docs/fresh_zygote_endpoint_coexistence.md').absolute())] = digest('docs/fresh_zygote_endpoint_coexistence.md')
    extracted = []
    for job in parent['jobs']:
        folder = PARENT / job['key']
        paths = [folder/'gpu-history.json', folder/'gpu-e180.npz', folder/'gpu-result.json']
        for path in paths:
            actual = digest(path)
            if actual != review['original_files_sha256'][str(path.absolute())]:
                raise ValueError('Changed reviewed endpoint: '+str(path))
            inputs[str(path.absolute())] = actual
        row = json.loads(paths[0].read_text())[-1]
        if row['time'] != 258. or len(row['ids']) != 16 or row['dividing_ids']:
            raise ValueError('Incomplete endpoint')
        state = np.array(row['chemistry'])
        delta, volumes = validate_graph(row['delta'], row['volumes'])
        with np.load(paths[1], allow_pickle=False) as z:
            if not np.array_equal(state, np.array([z['activator'], z['inhibitor']])) or not np.array_equal(row['ids'], z['ids']):
                raise ValueError('Endpoint checkpoint/observation mismatch')
        extracted.append((job, state, delta, volumes, row['ids']))
    root.mkdir(parents=True)
    jobs = []
    for job, state, delta, volumes, ids in extracted:
        folder = root/job['key']; folder.mkdir()
        source = folder/'source.npz'
        np.savez_compressed(source, trajectories=state[None,None], delta=delta, volumes=volumes, ids=ids)
        inputs[str(source)] = digest(source)
        c = job['config']
        jobs.append(dict(job_key=job['key'], seed=job['seed'], branch=job['branch'], level=job['level'],
                         ratio=c['signal_dh']/c['signal_da'], db=c['signal_dh'], da=c['signal_da'], beta=c['signal_beta'], source=str(source)))
    protocol = dict(parent_protocol_sha256=accepted['protocol_sha256'], source_sha256=sources, input_sha256=inputs,
        jobs=jobs, time_pairs=parent['time_pairs'], histories=[1101,1102,1103], independent_histories=3,
        new_scientific_histories=0, noise_seeds=[0,1], pattern_log_noise=.01, uniform_log_noise=.001,
        horizons=[240.,960.], interval=2., criteria=dict(CRITERIA), workers=2,
        uniform_basin_rule='Require both sampled near-uniform starts to return to uniform, all five starts settled, and a stable uniform Jacobian.',
        stop_policy='Stop before the next endpoint pair on solver failure or coarse/fine classification disagreement. Preserve unresolved scientific endpoints; no horizon/tolerance fallback.',
        scope='24 frozen endpoint contexts nested within three existing histories; five starts each, independent DOP853/Radau solves. Fixed volumes and transport, no mechanics or dilution. Local sampled chemical basins, not moving stability, cell autonomy or biological identity. CPU ODE reference assay; moving GPU backend unchanged.')
    write_json(root/'protocol.json', protocol)
    write_json(root/'status.json', dict(state='prepared', completed=0, total=24, pairs_completed=0, protocol_sha256=digest(root/'protocol.json')))
    return root


def run(root=ROOT):
    root=Path(root).absolute()
    with (root/'coordinator.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX|fcntl.LOCK_NB)
        p=json.loads((root/'protocol.json').read_text()); verify(p)
        status=json.loads((root/'status.json').read_text())
        if status['state']!='prepared' or status['protocol_sha256']!=digest(root/'protocol.json'):
            raise ValueError('Only a fresh prepared run is allowed')
        ph=digest(root/'protocol.json'); jobs={j['job_key']:j for j in p['jobs']}
        started=time.monotonic(); results=[]; pairs=[]
        write_json(root/'status.json',dict(state='running',completed=0,total=24,pairs_completed=0,protocol_sha256=ph))
        try:
            with ProcessPoolExecutor(max_workers=p['workers'],mp_context=multiprocessing.get_context('spawn')) as pool:
                for pair in p['time_pairs']:
                    batch=list(pool.map(worker,[(root,jobs[k],p) for k in pair['cases']]))
                    decisions=[strict_outcome(x) for x in batch]
                    numerical=all(x['numerical_pass'] for x in decisions)
                    agreement=decisions[0]==decisions[1]
                    report=dict(pair,decisions=decisions,numerical_pass=numerical,classifications_agree=agreement,
                                passed=numerical and agreement,protocol_sha256=ph)
                    write_json(root/f"pair-h{pair['seed']}-{pair['branch']}.json",report)
                    results.extend(batch);pairs.append(report)
                    write_json(root/'status.json',dict(state='running' if report['passed'] else 'failed',
                        completed=len(results),total=24,pairs_completed=len(pairs),active=pair['cases'],
                        seconds=time.monotonic()-started,protocol_sha256=ph))
                    print(pair['seed'],pair['branch'],decisions,flush=True)
                    if not report['passed']:
                        raise RuntimeError('Endpoint solver or paired-outcome gate failed')
            verify(p)
            summary=dict(execution_completed=True,qualification_accepted=False,independent_review_pending=True,
                         independent_histories=3,new_scientific_histories=0,results=results,pairs=pairs,
                         seconds=time.monotonic()-started,protocol_sha256=ph)
            write_json(root/'summary.json',summary)
            write_json(root/'status.json',dict(state='completed_provisional',completed=24,total=24,pairs_completed=12,
                independent_review_pending=True,qualification_accepted=False,seconds=summary['seconds'],protocol_sha256=ph))
        except BaseException as error:
            write_json(root/'failure.json',dict(error=repr(error),completed=len(results),pairs_completed=len(pairs),protocol_sha256=ph))
            write_json(root/'status.json',dict(state='failed',completed=len(results),total=24,pairs_completed=len(pairs),protocol_sha256=ph))
            raise


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('action',choices=['prepare','run'])
    parser.add_argument('--root',type=Path,default=ROOT);args=parser.parse_args()
    if args.action=='prepare':print(prepare(args.root))
    else:run(args.root)
