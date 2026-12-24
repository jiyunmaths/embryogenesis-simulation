import json,sys,shutil,hashlib
from pathlib import Path
import numpy as np
from flow import run
from patches import post
def check(S,A):
    R=S/'replay';R.mkdir(exist_ok=True);shutil.copyfile(S/'patches.json',R/'patches.json');out={}
    sums={s.split(maxsplit=1)[1].strip().removeprefix('./'):s.split()[0] for s in (A/'SHA256SUMS').read_text().splitlines()}
    for name in ['n4','level4','level5']:
        for suffix in ['mesh.npz','fields.npz']:
            file=name+'_'+suffix;src=(S if name=='n4' else A)/file
            h=hashlib.sha256(src.read_bytes()).hexdigest()
            if name!='n4':assert h==sums[file]
            shutil.copyfile(src,R/file)
        run(R,name,replay=True); pp=post(R,name);out[name]=pp
        if name=='n4':
            base=json.loads((S/'n4_wall.json').read_text());v=lambda q:np.array([p['reaction_pN'] for p in q])
            error=max(abs(v(pp)/v(base)-1));assert error<1e-6;out['roundtrip_max_relative']=error
        (S/'crosscheck.json').write_text(json.dumps(out,indent=1)+'\n')
        print(name,len(pp),flush=True)
if __name__=='__main__':check(Path(sys.argv[1]),Path(sys.argv[2]))
