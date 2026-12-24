from pathlib import Path
import sys,shutil,hashlib,json
def pack(S,out):
    d=Path(__file__).resolve().parent;out.mkdir(exist_ok=False);c=out/'code';c.mkdir()
    for p in sorted(d.glob('*.py')):shutil.copyfile(p,c/p.name)
    for p in d.glob('*.md'):shutil.copyfile(p,out/p.name)
    for pattern in ['*.npz','*.json','*.log','assessment.md','four_patches.png','protocol.md']:
        for p in S.glob(pattern):shutil.copyfile(p,out/p.name)
    ctrl=out/'control';ctrl.mkdir()
    for pat in ['*.json','*.log','*_reaction.npz','*_fields.npz','*_mesh.npz']:
        for p in (S/'control').glob(pat):shutil.copyfile(p,ctrl/p.name)
    files=sorted(p for p in out.rglob('*') if p.is_file());sums=[]
    for p in files:
        with p.open('rb') as f:sums.append(f"{hashlib.file_digest(f,'sha256').hexdigest()}  ./{p.relative_to(out)}\n")
    (out/'SHA256SUMS').write_text(''.join(sums));print(len(files),'files',round(sum(f.stat().st_size for f in files)/2**20,2),'MiB')
if __name__=='__main__':pack(Path(sys.argv[1]),Path(sys.argv[2]))
