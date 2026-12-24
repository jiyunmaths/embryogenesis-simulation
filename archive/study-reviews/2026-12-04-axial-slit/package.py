"""Make a portable archive of the solved mesh/fields, controls, code and checksums."""
import hashlib,json,sys,shutil,platform
from pathlib import Path
def save(S,D):
    here=Path(__file__).resolve().parent
    D.mkdir(exist_ok=False);code=D/'code';code.mkdir()
    for f in here.glob('*.py'):shutil.copyfile(f,code/f.name)
    for pat in ('*.md','*.json'):
        for f in here.glob(pat):shutil.copyfile(f,D/f.name)
    for pattern in ['level*_mesh.npz','level*_fields.npz','level*.log','level*_flow.json','level*_adapt.json','level*_profile.json','*ladder.json','ladder.log','extension.log','storage.json','local_disk_screen.json','storage.log','verification.json','pressure_audit.json','pressure_and_flow.png','versions.json']:
        for f in S.glob(pattern):shutil.copyfile(f,D/f.name)
    if (S/'ooc_control').exists():
        dst=D/'storage_control';dst.mkdir()
        for pat in ['level*.log','level3_flow.json','level3_fields.npz']:
            for f in (S/'ooc_control').glob(pat):shutil.copyfile(f,dst/f.name)
    ps=sorted(f for f in D.rglob('*') if f.is_file())
    def sha(f):
        h=hashlib.sha256()
        with f.open('rb') as i:
            for a in iter(lambda:i.read(2**20),b''):h.update(a)
        return h.hexdigest()
    (D/'SHA256SUMS').write_text(''.join(f'{sha(f)}  ./{f.relative_to(D)}\n' for f in ps))
    print(f'{len(ps)} hashed files, {sum(f.stat().st_size for f in ps)/2**20:.1f} MiB')
if __name__=='__main__':save(Path(sys.argv[1]),Path(sys.argv[2]))
