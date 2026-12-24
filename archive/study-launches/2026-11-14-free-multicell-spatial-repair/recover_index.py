"""Preserve and repair only the static producer's shadowed index metadata.

No saved geometry, result, scientific source, gate or static map is changed.
The exact original frozen auditor runs on byte-identical bounded copies, with
one newly reconstructed index. Every expected case must be present exactly once.
"""
from __future__ import annotations

from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

sys.dont_write_bytecode = True
ROOT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/free-multicell-spatial-repair-v1')
REPO = Path(__file__).resolve().parents[3]


def sha(path):
    with Path(path).open('rb') as stream: return hashlib.file_digest(stream, 'sha256').hexdigest()


def main():
    cfg = json.loads((ROOT/'registration.json').read_text())
    result = json.loads((ROOT/'result.json').read_text())
    if json.loads((ROOT/'index.json').read_text()) != 2:
        raise ValueError('This recovery applies only to the preserved integer2 index defect')
    expected = ['analytic-n'+str(n) for n in cfg['analytic_references']['subdivisions']]
    expected += [c+'-t'+str(int(t)) for c in cfg['saved_snapshots']['case_ids'] for t in cfg['saved_snapshots']['times']]
    if len(expected) != 11 or len(set(expected)) != 11 or [r['id'] for r in result['records']] != expected:
        raise ValueError('Registered11-state coverage differs; no outcome selection permitted')
    actual = {p.stem for p in ROOT.glob('*.npz')}
    if actual != set(expected): raise ValueError('Missing or additional original NPZ states')
    files = ['registration.json', 'result.json', 'sources.json', 'index.json']
    files += [name+suffix for name in expected for suffix in ('.json', '.npz')]
    sources = json.loads((ROOT/'sources.json').read_text())
    files += ['source/'+name for name in sources]
    before = {name: sha(ROOT/name) for name in files}
    for name, pin in sources.items():
        if sha(REPO/name) != pin or sha(ROOT/'source'/name) != pin:
            raise ValueError('Frozen/live source changed: '+name)
    base = ROOT/'analysis/index-recovery-v1'
    base.mkdir(parents=True, exist_ok=False)
    view = base/'view'; view.mkdir()
    shutil.copyfile(ROOT/'index.json', base/'original-index.json')
    # The first invocation emitted stderr to the tool stream, not a log file.
    # Preserve its exact returned exception and source provenance honestly.
    failure = dict(stage='original_independent_auditor_before_array_reconstruction',
        exception='TypeError', message="object of type 'int' has no len()",
        location='benchmarks/audit_free_multicell_spatial_repair.py:149',
        original_index_sha256=before['index.json'], original_auditor_sha256=sources['benchmarks/audit_free_multicell_spatial_repair.py'],
        capture='Original tool-returned error; the first process did not create an stderr log or audit result. Frozen original index bytes retained separately.')
    (base/'initial-audit-failure.json').write_text(json.dumps(failure, indent=2)+'\n')
    copied = ['registration.json', 'result.json', 'sources.json']+[name+'.npz' for name in expected]+['source/'+name for name in sources]
    for name in copied:
        dst = view/name; dst.parent.mkdir(parents=True, exist_ok=True); shutil.copyfile(ROOT/name, dst)
        if sha(dst) != before[name]: raise ValueError('Recovery copy differs: '+name)
    index = [dict(id=name, file=name+'.npz', sha256=before[name+'.npz']) for name in expected]
    (view/'index.json').write_text(json.dumps(index, indent=2)+'\n')
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE='1', OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1', MKL_NUM_THREADS='1', NUMBA_NUM_THREADS='1')
    frozen_auditor = ROOT/'source/benchmarks/audit_free_multicell_spatial_repair.py'
    with (base/'audit.log').open('xb') as stream:
        completed = subprocess.run([sys.executable, str(frozen_auditor), '--root', str(view)], env=env, stdout=stream, stderr=subprocess.STDOUT, check=False)
    after = {name: sha(ROOT/name) for name in files}
    if after != before: raise ValueError('Original consumed files changed during metadata recovery')
    for name, pin in sources.items():
        if sha(REPO/name) != pin or sha(ROOT/'source'/name) != pin:
            raise ValueError('Frozen/live source changed during recovery: '+name)
    audit_path = view/'independent_audit.json'
    independent = json.loads(audit_path.read_text()) if audit_path.is_file() else None
    receipt = dict(version='free-multicell-spatial-repair-metadata-recovery-v1', utc=datetime.now(timezone.utc).isoformat(),
        original_root=str(ROOT), recovery_view=str(view), metadata_only=True,
        old_index_preserved=True, old_index_sha256=before['index.json'], corrected_index_sha256=sha(view/'index.json'),
        expected_case_count=11, actual_case_count=len(index), all_expected_cases_present_once=True,
        original_consumed_hashes=before, original_consumed_files_unchanged=before == after,
        byte_identical_view_files={name: sha(view/name) for name in copied}, only_metadata_changed='index.json',
        frozen_auditor_used=str(frozen_auditor), frozen_auditor_sha256=sha(frozen_auditor),
        auditor_exit_code=completed.returncode, independent_audit_passed=bool(independent and independent['passed']),
        audit_sha256=sha(audit_path) if independent else None, audit_log_sha256=sha(base/'audit.log'),
        static_candidate_qualified=result['candidate_static_qualified'], moving_run_admitted=False,
        new_physical_steps=0, new_trajectories=0, new_integrations=0, original_physical_gates_unchanged=True)
    (base/'recovery.json').write_text(json.dumps(receipt, indent=2)+'\n')
    print(json.dumps({k: receipt[k] for k in ['metadata_only','actual_case_count','original_consumed_files_unchanged','auditor_exit_code','independent_audit_passed','static_candidate_qualified','moving_run_admitted']}))
    if completed.returncode: raise SystemExit(completed.returncode)


if __name__ == '__main__': main()
