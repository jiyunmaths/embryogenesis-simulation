"""Reuse the exact first-cohort read-only verifier with explicit new paths."""
import json
from common import ARCHIVE, ROOT, load_v1


def verify(root=ROOT, archive=ARCHIVE):
    base = load_v1('verify.py'); base.ROOT, base.ARCHIVE = root, archive
    return base.verify(root=root, archive=archive)


if __name__ == '__main__':
    result = verify()
    print(json.dumps({k:v for k,v in result.items() if k not in ('verified_artifacts','false_count_challenges')}))
