"""Normal reaction from the uneliminated mixed-system residual at fixed walls."""
import numpy as np
from dolfinx import fem,mesh
from dolfinx.fem import petsc
from petsc4py import PETSc
import ufl
def export(S,name,msh,V,vm,ext,sol,a,lin,v,n,ds,dx,mu,form,stored=None):
    if stored is None:
        u,_=ufl.split(sol); action=ufl.action(a,sol)
    else:
        u,p=stored
        action=ufl.replace(a,{a.arguments()[1]:ufl.as_vector([u[0],u[1],u[2],p])})
    # Both normal wall traces are strongly constrained. Remove the normal part
    # of the tangential no-slip consistency term when testing a normal lift.
    res=action-lin+mu*ufl.dot(ufl.grad(u)*n,n)*ufl.dot(v,n)*ds(0)
    one=fem.Constant(msh,PETSc.ScalarType(1.))
    # Uniform fluid pressure +1 Pa with the same pressure on both open ports.
    gauge=-one*ufl.div(v)*dx+one*ufl.dot(v,n)*ds(1)+one*ufl.dot(v,n)*ds(2)
    def assemble(f):
        R=petsc.assemble_vector(form(f))
        R.ghostUpdate(addv=PETSc.InsertMode.ADD,mode=PETSc.ScatterMode.REVERSE)
        values=R.getArray().copy();R.destroy();return values[vm]
    r=assemble(res);s=assemble(gauge)
    g=msh.geometry; vids=mesh.entities_to_geometry(msh,2,ext,False);xyz=g.x[vids]
    normal=np.cross(xyz[:,1]-xyz[:,0],xyz[:,2]-xyz[:,0]);normal/=np.linalg.norm(normal,axis=1)[:,None]
    e2c=msh.topology.connectivity(2,3);tc=np.array([e2c.links(e)[0] for e in ext])
    cc=g.x[g.dofmap[tc]].mean(1);normal[np.einsum('ij,ij->i',normal,cc-xyz[:,0])>0]*=-1
    c2e=msh.topology.connectivity(3,2);local=np.array([np.flatnonzero(c2e.links(c)==e)[0] for c,e in zip(tc,ext)])
    entity=np.asarray(V.element.basix_element.entity_dofs[2])
    dofs=np.take_along_axis(V.dofmap.list[tc],entity[local],axis=1)
    assert len(np.unique(dofs))==dofs.size
    vals=[]
    for j in range(3):
        w=fem.Function(V);direction=np.eye(3)[j]
        w.interpolate(lambda x:np.broadcast_to(direction[:,None],(3,x.shape[1])).copy())
        vals.append(w.x.array[dofs])
    coeff=np.einsum('ijk,ki->ij',np.stack(vals,axis=-1),normal.T)
    R=-(r[dofs]*coeff).sum(1); unit=-(s[dofs]*coeff).sum(1)
    np.savez_compressed(S/(name+'_reaction.npz'),face=g.input_global_indices[vids],force=R,unit_force=unit)
