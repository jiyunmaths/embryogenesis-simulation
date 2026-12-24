"""Independent geometry, energy, metric, and KKT audit of static prerequisite."""
import hashlib
import json
from collections import Counter
from pathlib import Path
import numpy as np
from scipy.sparse import coo_matrix, csr_matrix, eye, kron
from scipy.linalg import cholesky

SOURCE=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/deformable-shared-gap-static-v2')
checks=0;errors=[];metrics={}
def check(label,value):
    global checks
    checks+=1
    if not value: errors.append(label)
def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def areas(x,f):
    p=x[f];return np.linalg.norm(np.cross(p[:,1]-p[:,0],p[:,2]-p[:,0]),axis=1)/2
def volume(x,f):
    p=x[f];return np.sum(p[:,0]*np.cross(p[:,1],p[:,2]))/6
def vgrad(x,f):
    p=x[f];g=np.zeros_like(x)
    for i,j,k in ((0,1,2),(1,2,0),(2,0,1)):
        np.add.at(g,f[:,i],np.cross(p[:,j],p[:,k])/6)
    return g
def topology(cells,patch):
    ip={tuple(sorted(map(int,f))) for f in patch}
    return [np.array([f for f in cell if tuple(sorted(map(int,f))) not in ip],int) for cell in cells]
def energy(x,cells,patch,g):
    free=topology(cells,patch);area=areas(x,patch).sum()
    return sum(areas(x,f).sum() for f in free)+(1.2+.8*(1-np.exp(-g/.1)))*area
def shell_metric(x,cells,patch):
    # Build independent physical two-shell quadratic form T^T M T.
    n=len(x); sz=3*n+1; total=csr_matrix((sz,sz))
    counter=Counter(tuple(sorted((int(f[k]),int(f[(k+1)%3])))) for f in patch for k in range(3))
    edges=np.array([e for e,c in counter.items() if c==1],int)
    for k,faces in enumerate(cells):
        ids=np.unique(faces);loc=np.searchsorted(ids,faces);eloc=np.searchsorted(ids,edges);count=len(ids)
        lengths=np.linalg.norm(x[edges[:,0]]-x[edges[:,1]],axis=1)
        row=[];col=[];val=[]
        for conn,meas,scale in ((loc,areas(x,faces),12),(eloc,.2*lengths,6)):
            width=conn.shape[1]
            for i in range(width):
                for j in range(width):
                    row.extend(conn[:,i]);col.extend(conn[:,j]);val.extend(meas*((1+(i==j))/scale))
        local=coo_matrix((val,(row,col)),shape=(count,count)).tocsr()
        row=[];col=[];vals=[]
        for j,idx in enumerate(ids):
            for axis in range(3):
                row.append(3*j+axis);col.append(3*int(idx)+axis);vals.append(1.)
            row.append(3*j+2);col.append(3*n);vals.append(.5 if k==0 else -.5)
        transform=coo_matrix((vals,(row,col)),shape=(3*count,sz)).tocsr()
        total+=transform.T@kron(local,eye(3,format='csr'),format='csr')@transform
    return total
def main():
    result=json.loads((SOURCE/'result.json').read_text())
    check('producer pass',result['passed'])
    check('pins unchanged',result['pins_before']==result['pins_after'] and all(sha(p)==h for p,h in result['pins_before'].items()))
    for n in (16,32):
        path=SOURCE/f'static_n{n}.npz';check(f'{n} hash',sha(path)==result['cases'][str(n)]['sha256'])
        with np.load(path,allow_pickle=False) as z:
            x=z['vertices'];cells=[z['cell_faces_0'],z['cell_faces_1']];patch=z['interface_faces'];g=float(z['gap']);d=z['direction'];b=z['load_gradient'];gradient=z['energy_gradient']
            h=1e-6;dx=d[:-1].reshape(x.shape);dg=d[-1]
            independent=(energy(x+h*dx,cells,patch,g+h*dg)-energy(x-h*dx,cells,patch,g-h*dg))/(2*h)
            check(f'{n} independent energy',abs(energy(x,cells,patch,g)-float(z['energy']))<1e-10)
            check(f'{n} energy gradient FD',abs(independent-gradient@d)<=1e-5*max(1,abs(independent)))
            ia=np.setdiff1d(np.unique(cells[0]),np.unique(cells[1]));ib=np.setdiff1d(np.unique(cells[1]),np.unique(cells[0]));bb=np.zeros_like(x);bb[ia,2]=1/len(ia);bb[ib,2]=-1/len(ib)
            check(f'{n} load gradient',np.array_equal(b,bb))
            mat=shell_metric(x,cells,patch);from scipy.sparse import csc_matrix
            supplied=csc_matrix((z['matrix_data'],z['matrix_indices'],z['matrix_indptr']),shape=tuple(z['matrix_shape']))
            difference=(mat-supplied).tocoo();err=np.max(abs(difference.data)) if difference.nnz else 0.
            check(f'{n} independently assembled metric',err<1e-12)
            try:cholesky(mat.toarray(),lower=True);positive=True
            except Exception:positive=False
            check(f'{n} SPD',positive);check(f'{n} cross term',np.max(abs(mat[:-1,-1].toarray()))>1e-12)
            C=np.c_[np.stack([vgrad(x,f).ravel() for f in cells]),np.zeros(2)]
            for key,gap,isclosed in (('closed',0.,True),('open',g,False)):
                v=z['velocity_'+key];lam=z['multipliers_'+key]
                constraints=np.vstack((C,np.r_[np.zeros(3*len(x)),1.])) if isclosed else C
                # Get energy gradient of all generalized coordinates via analytic triangle gradients.
                allgrad=np.zeros_like(x);free=topology(cells,patch)
                for f,w in [(free[0],1.),(free[1],1.),(patch,1.2+.8*(1-np.exp(-gap/.1)))]:
                    p=x[f];ab=p[:,1]-p[:,0];ac=p[:,2]-p[:,0];nn=np.cross(ab,ac);nn/=np.linalg.norm(nn,axis=1)[:,None]
                    gb=w*np.cross(ac,nn)/2;gc=w*np.cross(nn,ab)/2
                    for i,val in ((0,-gb-gc),(1,gb),(2,gc)):np.add.at(allgrad,f[:,i],val)
                grad=np.r_[allgrad.ravel(),8*areas(x,patch).sum()*np.exp(-gap/.1)]
                residual=grad-constraints.T@lam+mat@v/.05
                check(f'{n} {key} KKT',np.max(abs(residual))<=1e-10 and np.max(abs(constraints@v))<=1e-10)
                if isclosed:check(f'{n} positive reaction',lam[-1]>=0)
            sx=z['shell_vertices'];sf=[z['shell_faces_0'],z['shell_faces_1']]
            check(f'{n} map volumes',max(abs(volume(x,cells[k])-volume(sx,sf[k])) for k in range(2))<=1e-10)
            check(f'{n} map positions',all(np.array_equal(x[np.unique(cells[k])],sx[np.unique(sf[k])]) for k in range(2)))
            separate=sum(areas(sx,f).sum() for f in sf)-.8*areas(x,patch).sum()
            check(f'{n} zero gap energy independently',abs(separate-energy(x,cells,patch,0))<=1e-10)
            metrics[str(n)]={'metric_max_difference':float(err),'directional_gradient_difference':float(abs(independent-gradient@d))}
    out={'passed':not errors,'checks':checks,'errors':errors,'cases':metrics,'producer_sha256':sha(SOURCE/'result.json'),'auditor_sha256':sha(__file__)}
    Path(__file__).with_name('static-independent-audit.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
if __name__=='__main__':main()
