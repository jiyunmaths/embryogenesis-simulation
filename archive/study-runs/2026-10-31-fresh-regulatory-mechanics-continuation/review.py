"""Output-only recovery for the unchanged, pinned scientific audit."""
import importlib.util
import json
from pathlib import Path
import numpy as np
from run import R, ROOT, SOURCE, HERE, OLD, BRANCHES

spec = importlib.util.spec_from_file_location('continuation_pinned_audit', OLD/'review.py')
A = importlib.util.module_from_spec(spec); spec.loader.exec_module(A)


def json_value(value):
    if isinstance(value, np.generic):
        value = value.item()
        if isinstance(value, np.generic):
            raise TypeError('Extended-precision scalar is outside this adapter')
    if isinstance(value, dict): return {key: json_value(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)): return [json_value(item) for item in value]
    return value


def output_writer(mapping, written):
    def write(path, value):
        path = Path(path)
        if path not in mapping: raise ValueError('Unregistered review output: '+str(path))
        target = mapping[path]
        if target.exists(): raise FileExistsError('Preserve earlier review: '+str(target))
        text = json.dumps(json_value(value), indent=2, allow_nan=False)+'\n'
        temporary = target.with_suffix(target.suffix+'.tmp')
        temporary.write_text(text); temporary.replace(target)
        written.append(dict(source=str(path), destination=str(target), sha256=R.sha(target)))
    return write


def review(branch, validation=False):
    if validation:
        assert branch == 'material'
        source, output = SOURCE, HERE/'validation'
        output.mkdir(exist_ok=False)
    else:
        assert branch in BRANCHES
        source, output = ROOT, ROOT/branch
    root = source/branch
    mapping = {root/'pairs/clock.json': output/('clock.json' if validation else 'pairs/clock.json'),
               root/'review.json': output/'review.json'}
    before = {str(f): R.sha(f) for f in (source/'status.json', source/'protocol.json', source/'launch.json')}
    written = []; old_root, old_writer = A.ROOT, R.write
    A.ROOT = source; R.write = output_writer(mapping, written)
    try:
        result = A.review(branch)
    finally:
        A.ROOT, R.write = old_root, old_writer
    assert len(written) == 2
    for f, expected in before.items(): assert R.sha(f) == expected
    old_writer(output/'review-execution.json', dict(reviewed_utc=R.now(), validation=validation,
        aggregate_accepted=bool(result['aggregate_accepted']), unchanged_inputs=before,
        output_only_change=True, scientific_assertions_unchanged=True, written=written,
        adapter_sha256=R.sha(__file__), pinned_auditor_sha256=R.sha(OLD/'review.py')))
    return json_value(result)
