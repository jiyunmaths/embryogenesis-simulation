"""Scoped lossless output and an exact replay of the preceding branch audit."""
import importlib.util
import json
from pathlib import Path
import numpy as np
from run import R, ROOT, HERE, PRIOR, OLD

spec = importlib.util.spec_from_file_location('reserved_history_audit', HERE/'audit.py')
A = importlib.util.module_from_spec(spec); spec.loader.exec_module(A)


def json_value(value):
    if isinstance(value, np.generic):
        value = value.item()
        if isinstance(value, np.generic): raise TypeError('Unsupported extended-precision scalar')
    if isinstance(value, dict): return {k: json_value(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)): return [json_value(v) for v in value]
    return value


def review(branch, validation=False):
    before = A.ROOT, A.BASE, A.HISTORY, R.write
    source = PRIOR if validation else ROOT
    output = HERE/'validation' if validation else ROOT/branch
    if validation:
        assert branch == 'polarity'
        output.mkdir(exist_ok=False)
        A.BASE = PRIOR/'control'; A.HISTORY = 1202
    A.ROOT = source
    mapping = {source/branch/'pairs/clock.json': output/('clock.json' if validation else 'pairs/clock.json'),
               source/branch/'review.json': output/'review.json'}
    written = []
    def write(path, value):
        path = Path(path)
        if path not in mapping: raise ValueError('Unregistered audit output: '+str(path))
        target = mapping[path]
        if target.exists(): raise FileExistsError('Preserve earlier audit: '+str(target))
        text = json.dumps(json_value(value), indent=2, allow_nan=False)+'\n'
        temporary = target.with_suffix(target.suffix+'.tmp')
        temporary.write_text(text); temporary.replace(target)
        written.append(dict(file=str(target), sha256=R.sha(target)))
    R.write = write
    try: result = A.review(branch)
    finally: A.ROOT, A.BASE, A.HISTORY, R.write = before
    assert len(written) == 2
    if not validation:
        R.write(output/'review-execution.json', dict(reviewed_utc=R.now(), written=written,
            aggregate_accepted=bool(result['aggregate_accepted']), scientific_assertions_unchanged=True,
            adapter_sha256=R.sha(__file__), auditor_sha256=R.sha(HERE/'audit.py'),
            prior_auditor_sha256=R.sha(OLD/'review.py')))
    return json_value(result)
