from pathlib import Path
import hashlib,json,sys
import numpy as np
HERE=Path(__file__).resolve().parent
OLD=HERE.parent/'2026-12-03-mobile-rim'
ARC=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-mobile-rim-v1/support')
sys.path.insert(0,str(OLD))
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def put(p,v):
    p.write_text(json.dumps(v,indent=1,allow_nan=False,default=lambda x:x.tolist() if isinstance(x,np.ndarray) else x.item())+'\n')
def lock(S,name,names,extras=()):
    p=S/(name+'_receipt.json')
    if p.exists():raise FileExistsError(p)
    paths=[HERE/'protocol.md',HERE/'shared.py']+[HERE/x for x in names]+list(extras)
    assert digest(HERE/'protocol.md')==digest(S/'protocol.md')
    put(p,{'files':{str(k):digest(k) for k in paths}})
def interp(h,r,n,m):
    x=np.linspace(0,len(h)-1,n+1)
    s=np.linspace(0,h.shape[1]-1,m+1)
    from scipy.ndimage import map_coordinates
    X,Y=np.meshgrid(x,s,indexing='ij')
    return map_coordinates(h,np.array([X,Y]),order=1,mode='nearest'),np.column_stack([np.interp(x,np.arange(len(h)),v) for v in r.T])
def prepare(S):
    import importlib.util
    fp=OLD/'support/walls.py'
    spec=importlib.util.spec_from_file_location('original_supported_wall',fp);mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
    lock(S,'geometry',[],[fp,ARC/'fine_mobile.npz',ARC/'registration.json'])
    H,R,_,_=mod.run(32,.001,.005,'mobile')
    z=np.load(ARC/'fine_mobile.npz');ix=np.rint(z['shape_times']/.005).astype(int)
    np.testing.assert_array_equal(H[ix],z['walls']);np.testing.assert_array_equal(R[ix],z['rims'])
    ids=np.unique([round(tt/.005)+j for tt in [2,7,7.05] for j in [-2,-1,0,1,2]])
    np.savez_compressed(S/'input.npz',t=ids*.005,H=H[ids],R=R[ids],X2=z['X_positive'][80])
def get(S,t,clock=.01):
    f=np.load(S/'input.npz');k=np.argmin(abs(f['t']-t));dk=round(clock/.005)
    assert abs(f['t'][k]-t)<1e-8 and abs(f['t'][k+dk]-t-clock)<1e-8
    return f['H'][k],f['R'][k],(f['H'][k+dk]-f['H'][k-dk])/(2*clock),(f['R'][k+dk]-f['R'][k-dk])/(2*clock)
if __name__=='__main__':prepare(Path(sys.argv[1]))
