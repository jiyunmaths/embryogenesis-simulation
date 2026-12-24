"""Manufactured nonuniform pressure, its exact wall load, and vanishing fluid velocity."""
from pathlib import Path
import sys,json,itertools
import numpy as np
from flow import run
from patches import surface
import ufl
def control(S):
    S.mkdir(exist_ok=True); j=np.linspace(-1,1,4);x=np.array(list(itertools.product(j,j,j)))
    t=[]
    for v in itertools.product(range(3),repeat=3):
        for seq in itertools.permutations(range(3)):
            a=np.array(v);verts=[np.ravel_multi_index(a,(4,4,4))]
            for d in seq:a[d]+=1;verts.append(np.ravel_multi_index(a,(4,4,4)))
            t.append(verts)
    t=np.array(t);v=x[t];det=np.linalg.det(v[:,1:]-v[:,:1]);t[det<0]=t[det<0][:,[1,0,2,3]]
    np.savez_compressed(S/'linear_mesh.npz',points=x,cells=t,xstations=j,volume=8.,path=True,components=1)
    def source(msh,v,n,dx,ds,mu):
        x=ufl.SpatialCoordinate(msh);p=.31-.5*x[0]+.08*x[1]-.04*x[2]
        return ufl.dot(ufl.grad(p),v)*dx-p*ufl.dot(v,n)*ds(1)-p*ufl.dot(v,n)*ds(2)
    run(S,'linear',extra_load=source)
    ids,owner,v,n,area=surface(x,t); cc=v.mean(1)
    P=lambda v:.31-.5*v[...,0]+.08*v[...,1]-.04*v[...,2]
    z=np.load(S/'linear_fields.npz');row=np.load(S/'linear_reaction.npz')
    sort=lambda f:np.lexsort(np.sort(f,axis=1).T[::-1]);i=sort(ids);j=sort(row['face']);assert np.array_equal(np.sort(ids[i],1),np.sort(row['face'][j],1))
    wall=abs(cc[i,0])<1-1e-10; frac=np.max(abs(row['force'][j][wall]/area[i][wall]-P(cc[i][wall])))
    press=np.max(abs(z['p']-P(x[t].mean(1))));speed=np.max(abs(z['u']))
    assert max(frac,press,speed)<1e-9
    result=dict(wall_faces=int(wall.sum()),max_force_error_per_area_Pa=frac,max_cell_mean_pressure_error_Pa=press,max_velocity_error=speed)
    (S/'control.json').write_text(json.dumps(result,indent=1)+'\n');print(result)
if __name__=='__main__':control(Path(sys.argv[1]))
