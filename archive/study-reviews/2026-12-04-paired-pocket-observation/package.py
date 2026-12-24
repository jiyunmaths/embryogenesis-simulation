"""Make a self-contained lightweight audit bundle and retain only new losslessly compressed TIFFs."""
from pathlib import Path
import json,sys,subprocess,shutil,hashlib,gzip
from stage import IDS
from prepare import sha
H=Path(__file__).resolve().parent
def bundle(S):
    dest=S/'bundle';dest.mkdir(exist_ok=False)
    for f in H.iterdir():
        if f.is_file():shutil.copy2(f,dest/f.name)
    for pat in ['*_inputs.json','*_native.json','*_grid.json','*_stress_skipped.json','independent_controls.json','ideal_summary.json','all_bursts_manifest.json']:
        for f in S.glob(pat):shutil.copy2(f,dest/f.name)
    for f in S.glob('*.csv'):
        with f.open('rb') as a,gzip.open(dest/(f.name+'.gz'),'wb',compresslevel=5) as b:shutil.copyfileobj(a,b)
    verified={}
    for row in json.loads((S/'minute_inputs.json').read_text()):
        if row['minutes']==0:continue
        p=Path(row['path']);assert p.parent.name in IDS and sha(p)==row['sha256']
        out=dest/'calibration_frames'/p.parent.name/(p.name+'.zst');out.parent.mkdir(parents=True,exist_ok=True)
        subprocess.run(['zstd','-q','-2','-T1',str(p),'-o',str(out)],check=True)
        proc=subprocess.Popen(['zstd','-qdc',str(out)],stdout=subprocess.PIPE)
        h=hashlib.file_digest(proc.stdout,'sha256').hexdigest();assert proc.wait()==0 and h==row['sha256']
        verified[str(out.relative_to(dest))]=h
    assert len(verified)==20
    (dest/'raw_roundtrip.json').write_text(json.dumps(verified,indent=1)+'\n')
    files=sorted(p for p in dest.rglob('*') if p.is_file())
    (dest/'SHA256SUMS').write_text(''.join(f'{sha(p)}  {p.relative_to(dest)}\n' for p in files))
    print(len(files),'files',sum(p.stat().st_size for p in files)/1024**2,'MiB')
if __name__=='__main__':bundle(Path(sys.argv[1]))
