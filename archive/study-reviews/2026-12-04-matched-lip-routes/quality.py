"""Geometry-only tetrahedron shape diagnostics. Longest edge divided by smallest altitude."""
from make import *
def aspect(path):
    x,t=load(path);ans=[]
    for start in range(0,len(t),8000):
        v=x[t[start:start+8000]];det=abs(np.linalg.det(v[:,1:]-v[:,:1]));f=v[:,F]
        an=np.linalg.norm(np.cross(f[:,:,1]-f[:,:,0],f[:,:,2]-f[:,:,0]),axis=-1).max(1)
        ed=np.linalg.norm(v[:,E[:,1]]-v[:,E[:,0]],axis=-1).max(1)
        ans.extend(ed*an/det)
    ans=np.asarray(ans);return dict(median=float(np.median(ans)),p999=float(np.quantile(ans,.999)),maximum=float(ans.max()),over_1e8=int((ans>1e8).sum()),cells=len(t))
if __name__=='__main__':
    S=Path(sys.argv[1]);records={name:aspect(P) for name,P in [('original_R2',PRE/'r2_mesh.npz'),('original_joint',WALL/'n10_mesh.npz')]+[(n,S/'overlay'/f'{n}_mesh.npz') for n in ['ra','rb','rh']]}
    write(S/'shape_quality.json',records);print(records)
