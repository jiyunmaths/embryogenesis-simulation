"""Preserve the reviewed reporting failure and resume only its remaining work."""
import hashlib
import json
import os
import shutil
import subprocess
from datetime import datetime, timedelta
from pathlib import Path
from zoneinfo import ZoneInfo

REPO=Path('/home/sji/Documents/Programming/Python/embryogenesis-simulation')
ROOT=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/moving-delayed-crossed-age-response')
REVIEW=REPO/'archive/study-reviews/2026-10-25-moving-delayed-crossed-age-recovery'
read=lambda p:json.loads(p.read_text())
digest=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
r=read(REVIEW/'review.json');stopped=read(ROOT/'status.json')
assert r['passed'] and r['completed_paths']==64 and r['paired_comparisons']==32
assert stopped==r['stopped_status'] and stopped['state']=='failed' and stopped['error']=='StopIteration()'
assert digest(ROOT/'protocol.json')==r['protocol_sha256']
assert digest(REVIEW/'review.py')==r['review_source_sha256']
assert not list(ROOT.rglob('failure.json'))
destination=REPO/'docs/moving_delayed_crossed_age_response_relaunch.json'
if destination.exists() or (ROOT/'reporting-recovery.json').exists():
    raise FileExistsError('A recovery launch is already registered; inspect before proceeding')
relocated={}
for name,archive in [('status.json','failed-status.json'),('run.log','failed-run.log')]:
    source=ROOT/name;target=REVIEW/archive
    assert digest(source)==r['evidence_sha256'][str(source)]
    shutil.copyfile(source,target)
    assert digest(target)==digest(source)
    relocated[str(source)]=str(target)
sources=[REPO/'embryo/moving_delayed_crossed_age_recovery.py',
         REPO/'tests/test_moving_delayed_crossed_age_recovery.py',
         REPO/'docs/moving_delayed_crossed_age_recovery.md',REVIEW/'review.py',Path(__file__).resolve()]
record=dict(kind='reporting-only-stopiteration-recovery',stopped_status=stopped,
    protocol_sha256=r['protocol_sha256'],review_path=str(REVIEW/'review.json'),review_sha256=digest(REVIEW/'review.json'),
    recovery_sources_sha256={str(f):digest(f) for f in sources},historical_evidence_relocations=relocated,
    preserved_failure_sha256={path:digest(Path(path)) for path in relocated.values()},
    modification='Add timestep level to the waiting-report lookup; numerical runner and all gates unchanged.',
    tests_passed=61,reused_completed_paths=64,remaining_paths=80,
    scope='Scoped reporting recovery following partial saved-data/BDF review; no final three-history acceptance.')
(ROOT/'reporting-recovery.json').write_text(json.dumps(record,indent=2)+'\n')
(REPO/'docs/moving_delayed_crossed_age_response_recovery.json').write_text(json.dumps(record,indent=2)+'\n')
command=['/home/sji/miniforge3/envs/deeplearning/bin/python','-m','embryo.moving_delayed_crossed_age_recovery']
env=os.environ.copy();env.update(CUDA_VISIBLE_DEVICES='GPU-2991ab3d-dcbd-41f3-eac1-133be278f56e',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',PYTHONUNBUFFERED='1')
now=datetime.now(ZoneInfo('America/New_York'))
with (ROOT/'recovery-run.log').open('ab',buffering=0) as log:
    process=subprocess.Popen(command,cwd=REPO,env=env,stdin=subprocess.DEVNULL,stdout=log,stderr=subprocess.STDOUT,start_new_session=True)
out=dict(relaunched_at=now.isoformat(),pid=process.pid,command=command,root=str(ROOT),
    protocol_sha256=r['protocol_sha256'],recovery_manifest_sha256=digest(ROOT/'reporting-recovery.json'),
    retained_paths=64,remaining_paths=80,tests_passed=61,log=str(ROOT/'recovery-run.log'),
    estimated_remaining_hours=[5.5,7.],estimated_finish_range=[(now+timedelta(hours=x)).isoformat() for x in [5.5,7]],
    partial_review=str(REVIEW/'review.json'),partial_review_sha256=digest(REVIEW/'review.json'))
destination.write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
