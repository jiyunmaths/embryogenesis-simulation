"""Reuse saved-count extraction, with no new outcomes or integrations."""
import json
from common import ARCHIVE, ROOT, load_v1


def describe(root=ROOT, archive=ARCHIVE):
    base = load_v1('describe.py'); base.ROOT, base.ARCHIVE = root, archive
    return base.describe(root=root,archive=archive)


if __name__ == '__main__':
    result=describe()
    print(json.dumps(dict(qualified=True,producer=result['producer'],independent_check_count=result['independent_check_count'],grouped_rows=result['grouped_rows'])))
