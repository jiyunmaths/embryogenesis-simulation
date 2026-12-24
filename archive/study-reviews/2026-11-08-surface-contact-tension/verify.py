"""Repeat the published saved-field audit read-only after export recovery."""
import hashlib
import importlib.util
import json
from pathlib import Path

HERE=Path(__file__).resolve().parent
REPO=HERE.parents[2]
spec=importlib.util.spec_from_file_location('surface_contact_verify_workflow',
    REPO/'archive/study-runs/2026-11-08-surface-contact-tension/run.py')
w=importlib.util.module_from_spec(spec);spec.loader.exec_module(w)
manifest=w.read(HERE/'source_manifest.json')
root=Path(manifest['root'])
for name,wanted in manifest['files'].items():
    if w.sha(root/name)!=wanted: raise ValueError('Published source changed: '+name)
provenance=w.read(root/'report-recovery/provenance.json')
for name,wanted in provenance['original_artifacts_sha256'].items():
    path=Path(name)
    if path==root/'status.json': path=root/'report-recovery/original-status.json'
    if w.sha(path)!=wanted: raise ValueError('Original artifact changed: '+str(path))
for name,wanted in provenance['source_sha256'].items():
    if w.sha(name)!=wanted: raise ValueError('Recovery source changed: '+name)
original_read=w.read
def redirected(path):
    path=Path(path)
    if path.name=='result.json' and path.parent.parent==root/'cases':
        return original_read(root/'report-recovery'/(path.parent.name+'.json'))
    return original_read(path)
w.read=redirected
try:
    rebuilt=w.assess(root)
finally:
    w.read=original_read
published=w.read(root/'report-recovery/review.json')
rebuilt.pop('reviewed_utc');published.pop('reviewed_utc')
if rebuilt!=published: raise ValueError('Recomputed review differs')
print(json.dumps(dict(verified=True,paths=len(rebuilt['paths']),
    numerical_passed=rebuilt['numerical_passed'],physical=rebuilt['physical'],
    verifier_sha256=w.sha(__file__)),indent=2))
