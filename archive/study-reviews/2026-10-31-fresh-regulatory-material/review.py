"""Complete the unchanged material audit in a separate, read-only review scope.

The execution coordinator stopped while serializing NumPy booleans. This
adapter converts only NumPy scalars to their Python equivalents and redirects
the auditor's two outputs into this directory. It never modifies study files,
the pinned auditor, its assertions, or the failed coordinator's status.
"""
import importlib.util
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
EXECUTION = REPO/'archive/study-runs/2026-10-30-fresh-regulatory-mechanics-restart'
sys.path.insert(0, str(EXECUTION))
import run as C

spec = importlib.util.spec_from_file_location('material_pinned_auditor', EXECUTION/'review.py')
A = importlib.util.module_from_spec(spec); spec.loader.exec_module(A)


def json_value(value):
    if isinstance(value, np.generic):
        value = value.item()
        if isinstance(value, np.generic):
            raise TypeError('Extended-precision scalar is outside this adapter')
    if isinstance(value, dict):
        return {key: json_value(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [json_value(item) for item in value]
    return value


def output_writer(mapping, written):
    def write(path, value):
        path = Path(path)
        if path not in mapping:
            raise ValueError('Unregistered output; source study is read-only: '+str(path))
        target = mapping[path]
        if target.exists():
            raise FileExistsError('Never overwrite an earlier review: '+str(target))
        text = json.dumps(json_value(value), indent=2, allow_nan=False)+'\n'
        target.write_text(text)
        written.append(dict(original_destination=str(path), review_destination=str(target), sha256=C.R.sha(target)))
    return write


def main():
    source = C.ROOT/'material'
    protected = [C.ROOT/name for name in ('status.json', 'protocol.json', 'launch.json')]
    protected += [EXECUTION/'run.log']
    before = {str(p): C.R.sha(p) for p in protected}
    status = C.R.read(C.ROOT/'status.json')
    assert status['state'] == 'failed' and status['completed_paths'] == 2 and status['completed_references'] == 8
    mapping = {source/'pairs/clock.json': HERE/'clock.json', source/'review.json': HERE/'review.json'}
    assert all(not p.exists() for p in mapping)  # Neither failed output was published.
    assert all(not p.exists() for p in mapping.values())
    written = []
    original = C.R.write
    assert A.M.R is C.R
    C.R.write = output_writer(mapping, written)
    try:
        result = A.review('material')
    finally:
        C.R.write = original
    assert len(written) == 2
    for path, expected in before.items():
        assert C.R.sha(path) == expected, path
    record = dict(reviewed_utc=C.R.now(), aggregate_accepted=bool(result['aggregate_accepted']),
        original_coordinator_state='failed', original_status_preserved=True,
        source_root=str(C.ROOT), independent_histories=[1201], branch='material',
        completed_gpu_paths=2, completed_cpu_references=8,
        remaining_gpu_paths=4, remaining_cpu_references=16,
        gates_or_equations_changed=False, new_integrations=0, new_jobs_launched=False,
        output_only_change='NumPy scalar conversion plus isolated review destinations',
        original_files_unchanged=before, redirected_outputs=written,
        source_pins_verified=len(C.R.read(source/'protocol.json')['pinned_sha256']),
        result_artifacts_verified=len(result['pinned_sha256']),
        sources={str(f): C.R.sha(f) for f in (Path(__file__), EXECUTION/'review.py',
            EXECUTION.with_name('2026-10-30-fresh-regulatory-mechanics')/'review.py')})
    original(HERE/'execution-record.json', record)
    print(json.dumps(record, indent=2), flush=True)


if __name__ == '__main__':
    main()
