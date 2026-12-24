import sys,hashlib,json
from pathlib import Path
import numpy as np
from scipy.interpolate import RegularGridInterpolator
HERE=Path(__file__).resolve().parent;OLD=HERE.parent/'2026-12-03-swept-neck';sys.path.insert(0,str(OLD))
import production,run,kernel
from kernel import start,Grid,split,Wet,Geometry,ARC,put,sha
SOURCE=ARC.parent/'blastocyst-swept-neck-v1'
def newstart(f):
    l,h,r,e,rest,V=start(3)
    x=split(l.xx,{0,l.n-1},f);s=split(l.ss,{0,1,l.m-2,l.m-1},f)
    hi=RegularGridInterpolator((l.xx,l.ss),h)(np.stack(np.meshgrid(x,s,indexing='ij'),-1))
    interp=lambda a:np.column_stack([np.interp(x,l.xx,v) for v in a.T])
    return Grid(x,s,l.k),hi,interp(r),interp(e),interp(rest),V
def evolve(args):
    S,lab,f=args;run.start=newstart;run.LV={lab:(f,.025)}
    return production.launch((S,lab,16.))
def lock(S):
    assert sha(S/'protocol.md')==sha(HERE/'protocol.md');files=[HERE/'protocol.md',HERE/'setup_case.py',ARC/'input.npz',ARC/'direct_fine_combined.npz',SOURCE/'end3.npz',OLD/'run.py',OLD/'kernel.py',OLD/'ordered.py',OLD/'production.py']
    for folder in (SOURCE,ARC):
        sums={s.split(maxsplit=1)[1].strip().lstrip('*').removeprefix('./'):s.split()[0] for s in (folder/'SHA256SUMS').read_text().splitlines()}
        for f in files:
            if f.parent==folder:assert sha(f)==sums[f.name]
    assert not (S/'receipt.json').exists();put(S/'receipt.json',dict(files={str(f):sha(f) for f in files}))
if __name__=='__main__':
    from concurrent.futures import ProcessPoolExecutor,as_completed
    S=Path(sys.argv[1]);lock(S)
    with ProcessPoolExecutor(max_workers=2) as pool:
        for job in as_completed([pool.submit(evolve,(S,'front'+str(f),f)) for f in [2,3]]):print(job.result(),flush=True)
