"""Record the completed integrity phase for an unchanged-data continuation.

Run only after stopping the first audit, after its hash-completion marker.
The scientific run is already complete and is not modified by this script.
"""
import hashlib
import json
from pathlib import Path
import subprocess
import time

O = Path(__file__).resolve().parent
source = (O/'review.py').read_text()
log = (O/'review.log').read_text()
assert 'ALL PINNED SOURCE/INPUT/COMPLETED CHECKPOINT HASHES PASS' in log
assert 'Traceback' not in log
marker = "print('VERIFYING',len(pins),'FILE HASHES',flush=True)"
assert source.count(marker) == 1
namespace = dict(__name__='__main__', __file__=str(O/'review.py'))
exec(compile(source[:source.index(marker)], '<reconstruct-verified-manifest>', 'exec'), namespace)
pins = namespace['pins']
assert f'VERIFYING {len(pins)} FILE HASHES' in log
started = int(subprocess.check_output(['stat','-c','%W',str(O/'review.log')],text=True).strip())
assert started > 0
identity = {}
for path in pins:
    f=Path(path);s=f.stat()
    assert max(s.st_mtime_ns,s.st_ctime_ns) < started*10**9, f'Evidence changed since integrity audit began: {path}'
    identity[path]=dict(resolved=str(f.resolve()),device=s.st_dev,inode=s.st_ino,size=s.st_size,mtime_ns=s.st_mtime_ns,ctime_ns=s.st_ctime_ns)
out=dict(completed_hash_stage=True,evidence_sha256=pins,file_identity=identity,
         original_review_source_sha256=hashlib.sha256(source.encode()).hexdigest(),
         completed_hash_log_sha256=hashlib.sha256((O/'review.log').read_bytes()).hexdigest(),
         elapsed_seconds=time.time()-started,started_epoch=started,
         scope='The retained independent script completed every source/input/output hash check. All evidence files predate that audit and retain their file identities. Only this completed integrity phase is reused; saved-array, member-hash and BDF checks execute in the continuation. No scientific path or gate changed.',
         certificate_source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
(O/'hash-stage.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
print('CERTIFIED COMPLETED INTEGRITY PHASE:',len(pins),'files')
