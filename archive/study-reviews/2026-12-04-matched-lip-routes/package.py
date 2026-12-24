"""Package completed, independently verified cases. Never overwrite a different existing result."""
from pathlib import Path
import sys,hashlib,shutil
from make import HERE
def sha(f):
    with f.open('rb') as a:return hashlib.file_digest(a,'sha256').hexdigest()
def put(src,dst):
    assert src.is_file()
    dst.parent.mkdir(exist_ok=True,parents=True)
    if dst.exists():assert sha(src)==sha(dst),dst
    else:shutil.copy2(src,dst)
def build(S,D):
    D.mkdir(exist_ok=True,parents=True)
    for f in ['join_checks.json','section_pressure.json','overlay_build.log']:
        if (S/f).exists():put(S/f,D/f)
    for case in ['','wide','wide2','fine_join','overlay']:
        w=S/case
        if not w.exists():continue
        for f in ['patches.json','sources.json','comparison.json']:
            if (w/f).is_file():put(w/f,D/case/f)
        for n in (['ra','rb','rh'] if case=='overlay' else ['r0','r1']):
            if not (w/(n+'_verification.json')).exists():continue
            files=[n+'.log']+[n+'_'+s for s in ['construction.json','mesh.npz','fields.npz','flow.json','reaction.npz','wall.json','verification.json']]
            for s in ['resources','overlap']:
                if (w/(n+'_'+s+'.json')).exists():files.append(n+'_'+s+'.json')
            for f in files:put(w/f,D/case/f)
    for f in HERE.glob('*'):
        if f.is_file():put(f,D/'report_and_code'/f.name)
    src=HERE.parent/'2026-12-04-transverse-lip'
    for f in ['meshes.py','patches.py','study.py','audit.py','flow.py','reaction.py','sections.py']:
        put(src/f,D/'solver'/f)
    allf=sorted(p for p in D.rglob('*') if p.is_file() and p.name!='SHA256SUMS');tx=''.join(f'{sha(f)}  {f.relative_to(D)}\n' for f in allf)
    if (D/'SHA256SUMS').exists():assert (D/'SHA256SUMS').read_text()==tx
    else:(D/'SHA256SUMS').write_text(tx)
    print(len(allf),'files',D)
if __name__=='__main__':build(Path(sys.argv[1]),Path(sys.argv[2]))
