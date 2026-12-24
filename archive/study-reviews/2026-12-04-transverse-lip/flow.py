"""BDM1/DG0, symmetric interior-penalty vector Laplacian, pressure-traction open ports."""
from pathlib import Path
import sys,json,time,resource,os
import numpy as np
from mpi4py import MPI
from petsc4py import PETSc
import dolfinx,basix.ufl,ufl
from dolfinx import fem,mesh
from dolfinx.fem import petsc
from sections import integrate,port
from reaction import export
def run(S,name,heads=(1.,),alpha=12.,extra_load=None,replay=False):
    tic=time.monotonic();z=np.load(S/(name+'_mesh.npz'));x=z['points'];tet=z['cells'];xx=z['xstations'];mu=.02
    coord=basix.ufl.element('Lagrange','tetrahedron',1,shape=(3,))
    msh=mesh.create_mesh(MPI.COMM_SELF,tet.astype(np.int64),x,ufl.Mesh(coord))
    U=basix.ufl.element('BDM','tetrahedron',1);P=basix.ufl.element('DG','tetrahedron',0)
    W=fem.functionspace(msh,basix.ufl.mixed_element([U,P]));V,vm=W.sub(0).collapse()
    fdim=2;msh.topology.create_connectivity(fdim,3);ext=mesh.exterior_facet_indices(msh.topology);mid=mesh.compute_midpoints(msh,fdim,ext)
    labels=np.zeros(len(ext),dtype=np.int32);labels[abs(mid[:,0]-xx[0])<1e-13]=1;labels[abs(mid[:,0]-xx[-1])<1e-13]=2
    tags=mesh.meshtags(msh,2,ext,labels);walls=ext[labels==0]
    dofs=fem.locate_dofs_topological((W.sub(0),V),2,walls);bc=fem.dirichletbc(fem.Function(V),dofs,W.sub(0))
    u,p=ufl.TrialFunctions(W);v,q=ufl.TestFunctions(W);n=ufl.FacetNormal(msh);invh=ufl.FacetArea(msh)/(3*ufl.CellVolume(msh))
    outer=ufl.outer;gr=ufl.grad;ave=ufl.avg;inner=ufl.inner
    def jump(w):return outer(w('+'),n('+'))+outer(w('-'),n('-'))
    dx=ufl.Measure('dx',domain=msh);ds=ufl.Measure('ds',domain=msh,subdomain_data=tags);di=ufl.Measure('dS',domain=msh)
    K=mu*(inner(gr(u),gr(v))*dx+(-inner(ave(gr(u)),jump(v))-inner(jump(u),ave(gr(v)))+alpha*ave(invh)*inner(jump(u),jump(v)))*di+
          (-inner(gr(u),outer(v,n))-inner(outer(u,n),gr(v))+alpha*invh*inner(outer(u,n),outer(v,n)))*ds(0))
    a=K-p*ufl.div(v)*dx-q*ufl.div(u)*dx
    lin=-.5*ufl.dot(v,n)*ds(1)+.5*ufl.dot(v,n)*ds(2)
    if extra_load is not None:lin=extra_load(msh,v,n,dx,ds,mu)
    jo={'cache_dir':str(S/'jit_cache'),'timeout':180};fo={'quadrature_degree':2}
    form=lambda obj:fem.form(obj,jit_options=jo,form_compiler_options=fo)
    if replay:
        zf=np.load(S/(name+'_fields.npz'));oi=msh.topology.original_cell_index
        Vd=fem.functionspace(msh,basix.ufl.element('DG','tetrahedron',1,shape=(3,)))
        Pd=fem.functionspace(msh,P);ud=fem.Function(Vd);pd=fem.Function(Pd)
        ids=Vd.dofmap.list; points=Vd.tabulate_dof_coordinates()[ids]
        target=x[tet[oi]];perm=np.argmin(((points[:,:,None,:]-target[:,None,:,:])**2).sum(-1),axis=2)
        rows=np.arange(len(ids))[:,None]
        assert np.max(abs(points-target[rows,perm]))<1e-12
        ud.x.array.reshape(-1,3)[ids]=zf['u'][oi][rows,perm]
        pd.x.array[Pd.dofmap.list[:,0]]=zf['p'][oi]
        export(S,name,msh,V,vm,ext,None,a,lin,v,n,ds,dx,mu,form,(ud,pd))
        return
    A=petsc.assemble_matrix(form(a),bcs=[bc]);A.assemble()
    b=petsc.assemble_vector(form(lin));b.ghostUpdate(addv=PETSc.InsertMode.ADD,mode=PETSc.ScatterMode.REVERSE);petsc.set_bc(b,[bc])
    solver=PETSc.KSP().create(MPI.COMM_SELF);solver.setType('preonly');solver.setOperators(A);pc=solver.getPC();pc.setType('cholesky');A.setOption(PETSc.Mat.Option.SYMMETRIC,True);A.setOption(PETSc.Mat.Option.SPD,False);pc.setFactorSolverType('mumps')
    opts=PETSc.Options();opts['mat_mumps_icntl_14']=45;opts['mat_mumps_icntl_10']=4;solver.setFromOptions();sol=fem.Function(W);results=[]
    for head in heads:
        r=b.copy();r.scale(head);solver.solve(r,sol.x.petsc_vec);sol.x.scatter_forward();assert solver.getConvergedReason()>0
        Usol=sol.sub(0).collapse();pt=msh.geometry.x[msh.geometry.dofmap,:];cells=np.arange(len(pt),dtype=np.int32);uv=Usol.eval(pt.reshape(-1,3),np.repeat(cells,4)).reshape(-1,4,3)
        if head==1.:
            # Export in input tetrahedron and input local vertex order for adaptation.
            oi=msh.topology.original_cell_index
            target=x[tet[oi]]
            loc=np.argmin(((target[:,:,None,:]-pt[:,None,:,:])**2).sum(-1),axis=2)
            rows=np.arange(len(pt))[:,None]
            assert np.array_equal(pt[rows,loc],target) and len(np.unique(oi))==len(tet)
            uc=np.empty_like(uv); uc[oi]=uv[rows,loc]
            pc0=sol.sub(1).collapse().eval(pt.mean(1),cells).ravel()
            press=np.empty_like(pc0); press[oi]=pc0
            np.savez_compressed(S/(name+'_fields.npz'),u=uc,p=press)
            export(S,name,msh,V,vm,ext,sol,a,lin,v,n,ds,dx,mu,form)
        left,A0=port(pt,uv,xx[0]);right,A1=port(pt,uv,xx[-1]);ports=np.array([left,right]);Q=ports.mean()
        cut=xx[:-1,None]+np.diff(xx)[:,None]*np.array([.17,.43,.79]);rate=np.array([integrate(pt,uv,f)[0] for f in cut.ravel()])
        j=np.argmax(abs(rate-Q));err=abs(rate[j]-Q)
        d=pt[:,1:]-pt[:,:1];g=np.linalg.solve(d,uv[:,1:]-uv[:,:1]);vol=abs(np.linalg.det(d))/6;div=np.trace(g,axis1=1,axis2=2)
        # Viscous work excluding the mixed pressure blocks, with the unscaled algebraic matrix.
        vs=sol.x.petsc_vec.copy();a0=vs.getArray().copy();vs.getArray()[:]=0;vs.getArray()[vm]=a0[vm];tmp=r.duplicate();A.mult(vs,tmp);work=vs.dot(tmp)
        A.mult(sol.x.petsc_vec,tmp);tmp.axpy(-1,r);algebraic=tmp.norm(PETSc.NormType.NORM_INFINITY)
        results.append(dict(head=head,ports=ports.tolist(),G=float(Q/head) if head else None,Q=float(Q),area=[A0,A1],volume=vol.sum(),flux=rate.tolist(),cut_x=cut.ravel().tolist(),worst_cut=cut.ravel()[j],max_abs_error=err,max_relative_error=float(err/abs(Q)) if Q else None,gate=bool(err<=max(.05*abs(Q),1e-12)),div_L1=vol@abs(div),algebraic_residual=algebraic,viscous_work=work,port_work=head*Q,forcing_work=float(r.dot(sol.x.petsc_vec)),power_error=abs(work-r.dot(sol.x.petsc_vec)),path=bool(z['path']),nc=int(z['components'])))
        r.destroy();vs.destroy();tmp.destroy()
    out=dict(case=name,solver='BDM1/DG0 SIP, normal-height penalty',alpha=alpha,dofs=A.getSize()[0],tetra=len(tet),peak_rss_MB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024,wall_seconds=time.monotonic()-tic,results=results)
    (S/(name+'_flow.json')).write_text(json.dumps(out,indent=1,allow_nan=False)+'\n');solver.destroy();A.destroy();b.destroy();print(name,out['dofs'],Q,err,out['wall_seconds'],flush=True)
if __name__=='__main__':run(Path(sys.argv[1]),sys.argv[2],tuple(float(i) for i in sys.argv[3:]) or (1.,))
