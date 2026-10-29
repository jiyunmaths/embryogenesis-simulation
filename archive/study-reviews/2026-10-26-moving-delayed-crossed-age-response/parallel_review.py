"""Continue the independent audit after its completed integrity phase.

Reuse only file hashes actually verified by the retained first-stage script.
File identity, resolution, size, modification and change times must still match.
All saved-data/BDF checks are unchanged; independent member hashes run on six
threads. No simulation module, checkpoint, threshold or scientific job changes.
"""
import hashlib
import json
from pathlib import Path

O = Path(__file__).resolve().parent
certificate = json.loads((O/'hash-stage.json').read_text())
source = (O/'review.py').read_text()
assert hashlib.sha256(source.encode()).hexdigest() == certificate['original_review_source_sha256']
assert hashlib.sha256((O/'review.log').read_bytes()).hexdigest() == certificate['completed_hash_log_sha256']
assert hashlib.sha256((O/'certify_hash_stage.py').read_bytes()).hexdigest() == certificate['certificate_source_sha256']
assert 'ALL PINNED SOURCE/INPUT/COMPLETED CHECKPOINT HASHES PASS' in (O/'review.log').read_text()

marker = "print('VERIFYING',len(pins),'FILE HASHES',flush=True)"
assert source.count(marker) == 1
insertion = '''
check(pins == _certificate['evidence_sha256'], 'Verified hash manifest changed')
for path, expected in pins.items():
    f=Path(path);s=f.stat();record=_certificate['file_identity'][path]
    current=dict(resolved=str(f.resolve()),device=s.st_dev,inode=s.st_ino,size=s.st_size,mtime_ns=s.st_mtime_ns,ctime_ns=s.st_ctime_ns)
    check(current==record,'Previously verified file changed: '+path)
    cache[(str(f.resolve()),s.st_size,s.st_mtime_ns)]=expected
for f in [O/'hash-stage.json',O/'review.py',O/'review.log',O/'certify_hash_stage.py']:
    pins[str(f)]=digest(f)
print('COMPLETED HASH PHASE REUSED WITH UNCHANGED FILE IDENTITIES',flush=True)
'''
source = source.replace(marker, insertion+'\n'+marker)
marker = 'hist={};arrays={};bdfs={};reports=[];max_bdf=0.;max_wave=0.'
assert source.count(marker) == 1
insertion = '''
member_paths=sorted({j['source'] for j in completed}|{str(R/j['key']/'prepared.npz') for j in completed})
print('VERIFYING NONCHEMICAL MEMBERS IN',len(member_paths),'CHECKPOINTS ON SIX THREADS',flush=True)
with ThreadPoolExecutor(max_workers=6) as pool:
    for i,_ in enumerate(pool.map(member_hashes,member_paths),1):
        if i%20==0:print('MEMBER HASHES',i,'/',len(member_paths),flush=True)
'''
source = source.replace(marker, insertion+'\n'+marker)
source = source.replace('began=time.monotonic();p=', "began=time.monotonic()-_certificate['elapsed_seconds'];p=", 1)
namespace = dict(__name__='__main__', __file__=str(Path(__file__).resolve()), _certificate=certificate)
exec(compile(source, str(O/'review.py')+' [parallel continuation]', 'exec'), namespace)
