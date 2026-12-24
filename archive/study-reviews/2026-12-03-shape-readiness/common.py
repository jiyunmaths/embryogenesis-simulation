from pathlib import Path
import json,hashlib,sys
import numpy as np
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[2];sys.path.insert(0,str(ROOT))
B=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
def sha(p):return hashlib.file_digest(p.open('rb'),'sha256').hexdigest()
def put(p,d):
    def cast(v):
        if isinstance(v,np.ndarray):return v.tolist()
        if isinstance(v,np.generic):return v.item()
        raise TypeError(type(v))
    p.write_text(json.dumps(d,indent=1,default=cast,allow_nan=False)+'\n')
def lock(S,track,files,settings):
    p=S/(track+'_registration.json')
    if p.exists():raise FileExistsError(p)
    assert sha(S/'protocol.md')==sha(HERE/'protocol.md')
    put(p,dict(files={str(f):sha(f) for f in files+[HERE/'protocol.md',HERE/'common.py']},settings=settings))
