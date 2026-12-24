"""Run only the exact preflight-qualified bounded identity continuation."""
import hashlib
import json
from pathlib import Path
import resource
import sys


REPO = Path(__file__).resolve().parents[3]
ARCHIVE = Path(__file__).resolve().parent
ROOT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/endogenous-identity-v1')


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(8*1024*1024), b''): h.update(block)
    return h.hexdigest()


def main():
    # A per-process address-space ceiling is inherited by the four workers.
    # The bounded sparse systems normally use far less than this allowance.
    resource.setrlimit(resource.RLIMIT_AS, (8*1024**3, 8*1024**3))
    sys.path.insert(0, str(REPO))
    from benchmarks.stage_response.endogenous_identity import run, source_names
    protocol = REPO/'docs/endogenous_identity_protocol.json'
    cfg = json.loads(protocol.read_text())
    preflight = json.loads((ARCHIVE/'preflight.json').read_text())
    if not preflight['passed']:
        raise ValueError('Preflight has not passed')
    actual = {name: sha(REPO/name) for name in source_names(cfg)}
    if actual != preflight['sources']:
        raise ValueError('Preflight source freeze no longer matches')
    result = run(protocol, ROOT)
    print(json.dumps({key: result[key] for key in ['complete', 'numerical_pass', 'trajectory_count',
        'segments', 'elapsed_seconds', 'new_chemical_preparations', 'new_developmental_histories']}), flush=True)
    raise SystemExit(0 if result['numerical_pass'] else 1)


if __name__ == '__main__': main()
