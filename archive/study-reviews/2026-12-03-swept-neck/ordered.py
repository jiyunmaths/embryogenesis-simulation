"""Nested dissection on the original block; append slab pressures last."""
import numpy as np,ctypes,ctypes.util,zlib
from scipy.sparse.linalg import splu
lib=ctypes.CDLL(ctypes.util.find_library('metis'));ip=ctypes.POINTER(ctypes.c_int32)
def arg(a):return a.ctypes.data_as(ip)
cache={}
class Ordered:
    def __init__(self,A,k):
        n=A.shape[0]-k;K=A[:n,:n].tocsr();K.setdiag(0);K.eliminate_zeros();K.sort_indices()
        key=(n,k,zlib.crc32(K.indptr),zlib.crc32(K.indices))
        perm=cache.get(key)
        if perm is None:
            adj=(K.astype(bool)+K.astype(bool).T).tocsr()
            adj.sort_indices();ai=np.asarray(adj.indptr,np.int32);aj=np.asarray(adj.indices,np.int32)
            size=ctypes.c_int32(n);p=np.empty(n,np.int32);inv=p.copy()
            status=lib.METIS_NodeND(ctypes.byref(size),arg(ai),arg(aj),None,None,arg(p),arg(inv))
            if status!=1:raise RuntimeError(status)
            perm=np.r_[p,np.arange(n,n+k)];cache[key]=perm
        self.p=perm
        # The Stokes pressure and velocity blocks have very different units. Symmetric diagonal
        # scaling reduces gratuitous pivoting while keeping the solved saddle equations unchanged.
        R=abs(A).max(axis=1).toarray().ravel()
        scale=1/np.sqrt(np.maximum(R,1e-250));self.scale=scale
        from scipy.sparse import diags
        AA=(diags(scale)@A@diags(scale)).tocsc()[perm][:,perm].tocsc();AA.eliminate_zeros()
        self.lu=splu(AA,permc_spec='NATURAL',diag_pivot_thresh=.01)
    def solve(self,b):
        p=self.p;y=np.empty(len(p));y[p]=self.lu.solve((self.scale*b)[p]);return self.scale*y
