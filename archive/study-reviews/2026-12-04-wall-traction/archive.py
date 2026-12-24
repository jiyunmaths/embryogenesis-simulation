from pathlib import Path
import sys,shutil,hashlib
def pack(S,d):
    here=Path(__file__).resolve().parent;d.mkdir(exist_ok=False)
    c=d/'code';c.mkdir()
    for f in here.glob('*.py'):shutil.copyfile(f,c/f.name)
    for f in here.glob('*.md'):shutil.copyfile(f,d/f.name)
    for pat in ['*.json','n*_mesh.npz','n*_fields.npz','n*_reaction.npz','*.log','patch_forces.png','patch_map.png']:
        for f in S.glob(pat):shutil.copyfile(f,d/f.name)
    # n1_mesh is byte-identical to source_mesh. The axial comparator inputs remain in their original archive.
    for name,patterns in [('control',['*.json','*.npz']),('replay',['*_reaction.npz','*_wall.json']),('disk',['*.log','*_flow.json','*_wall.json'])]:
        dd=d/name;dd.mkdir()
        for pat in patterns:
            for f in (S/name).glob(pat):shutil.copyfile(f,dd/f.name)
    files=sorted(f for f in d.rglob('*') if f.is_file())
    def sha(f):
        with open(f,'rb') as stream:return hashlib.file_digest(stream,'sha256').hexdigest()
    (d/'SHA256SUMS').write_text(''.join(f'{sha(f)}  ./{f.relative_to(d)}\n' for f in files))
    print('Hashed files',len(files),'MiB',sum(f.stat().st_size for f in files)/2**20)
if __name__=='__main__':pack(Path(sys.argv[1]),Path(sys.argv[2]))
