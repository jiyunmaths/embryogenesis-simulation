"""Narrow reporting-only recovery; the registered simulation source is retained."""
import argparse
import inspect
from pathlib import Path

from . import moving_delayed_crossed_age_response as original
from .qualify_development_gpu import read, digest

BROKEN = '==(seed,env,age,state))'
FIXED = '==(seed,env,age,state,level))'


def assessor_source():
    source = inspect.getsource(original.assess)
    if source.count(BROKEN) != 1:
        raise ValueError('Expected reporting defect has changed')
    return source.replace(BROKEN, FIXED)


def assess(root, protocol, seed, jobs, output=None):
    namespace = dict(original.assess.__globals__)
    if output is not None:
        output = Path(output)
        output.mkdir(parents=True, exist_ok=True)
        write = namespace['write']
        namespace['write'] = lambda path, data: write(output/Path(path).name, data)
    exec(compile(assessor_source(), '<delayed-crossed-age-reporting-fix>', 'exec'), namespace)
    return namespace['assess'](root, protocol, seed, jobs)


def validate_recovery(root, record):
    if record['kind'] != 'reporting-only-stopiteration-recovery':
        raise ValueError('Not this reviewed reporting recovery')
    stopped = record['stopped_status']
    if (stopped['state'] != 'failed' or stopped['error'] != 'StopIteration()'
            or stopped['completed'] != 64 or read(root/'status.json') != stopped):
        raise ValueError('Only the exact reviewed stopped state may be recovered')
    if digest(root/'protocol.json') != record['protocol_sha256']:
        raise ValueError('Original protocol drift')
    for path, expected in record['recovery_sources_sha256'].items():
        if digest(path) != expected:
            raise ValueError('Recovery source drift')
    if digest(record['review_path']) != record['review_sha256']:
        raise ValueError('Recovery review drift')
    review = read(record['review_path'])
    if (not review['passed'] or review['completed_paths'] != 64
            or review['protocol_sha256'] != record['protocol_sha256']):
        raise ValueError('Missing scoped completed-data review')
    if list(root.rglob('failure.json')):
        raise ValueError('Numerical path failure requires separate review')


def run(root):
    record = read(root/'reporting-recovery.json')
    validate_recovery(root, record)
    source = inspect.getsource(original.run)
    clause = "previous['state'] not in (['prepared','running','interrupted'] if resume else ['prepared'])"
    if source.count(clause) != 1:
        raise ValueError('Original coordinator changed')
    # Recheck the exact reviewed failure under the original run lock. This does
    # not admit arbitrary failed runs or change any numerical gate.
    source = source.replace(clause, "previous != recovery['stopped_status']")
    namespace = dict(original.run.__globals__, assess=assess, recovery=record)
    exec(compile(source, '<reviewed-reporting-recovery>', 'exec'), namespace)
    return namespace['run'](root, resume=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--root', type=Path, default=original.ROOT)
    args = parser.parse_args()
    run(args.root)
