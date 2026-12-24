"""Independently count exact tetrahedron overlaps between two existing meshes."""
from make import *
from scipy.spatial import cKDTree
def same_cells(x,t,y,u,tol=2e-13):
    ds,ids=cKDTree(x).query(y)
    unique=ds<tol
    assert len(np.unique(ids[unique]))==unique.sum()
    valid=unique[u].all(1)
    def key(T):
        M=np.ascontiguousarray(np.sort(T,axis=1),dtype=np.int32)
        return M.view(np.dtype((np.void,M.itemsize*M.shape[1]))).ravel()
    return int(np.isin(key(ids[u[valid]]),key(t)).sum())
def main(S):
    a,b=load(PRE/'r2_mesh.npz'),load(WALL/'n10_mesh.npz')
    for case in ['','wide','fine_join','wide2']:
        W=S/case
        for r in [0,1]:
            if not (W/f'r{r}_mesh.npz').is_file():continue
            q=load(W/f'r{r}_mesh.npz');d=json.loads((W/f'r{r}_construction.json').read_text())
            ni=same_cells(*a,*q);nj=same_cells(*b,*q)
            record=dict(mesh_cells=len(q[1]),same_as_R2=ni,same_as_n10=nj,different_from_R2=len(q[1])-ni,different_from_n10=len(q[1])-nj,exact_local_graft=d['local'])
            assert ni>=d['local'] if r==1 else nj>=d['local']
            write(W/f'r{r}_overlap.json',record)
if __name__=='__main__':main(Path(sys.argv[1]))
