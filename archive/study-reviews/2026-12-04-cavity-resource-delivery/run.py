"""Conservative diffusion and uptake on the enclosed September e1 geometry."""
from dataclasses import dataclass
import csv
import hashlib
import importlib.util
import itertools
import json
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import cg

HERE=Path(__file__).resolve().parent
LOCAL=HERE.parent/"2026-12-04-local-cavity-cortex"
LOCK="554e6d624dab69fcd686533aba08e599370cb8ffb8e1caffef89bf2688f276b7"
TRANSPARENT=np.inf


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def source():
    assert sha(HERE/"protocol.md")==LOCK
    assert sha(LOCAL/"measure.py")=="10efa9708ab832d4ccb04cf6713001a2490446e6cf58c8db9759c950da59572b"
    spec=importlib.util.spec_from_file_location("local_cortex",LOCAL/"measure.py")
    prior=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(prior)
    frames,labels,signals=prior.load()
    frame=frames[2]
    assert frame["t_h"]==4 and frame["burst"]=="20200910_042448_29"
    assert len(frames)==3 and all(row["covered"] for row in frames)
    return frame,labels,signals[2],prior, [row["sha256"] for row in frames]


@dataclass
class Grid:
    envelope: np.ndarray
    lumen: np.ndarray
    h: float
    R: float

    def __post_init__(self):
        assert not np.any(self.lumen & ~self.envelope)
        shape=self.envelope.shape
        assert not any(self.envelope.take(i,axis=k).any() for i in (0,-1) for k in range(3))
        assert ndi.label(self.envelope)[1]==1
        self.n=int(self.envelope.sum())
        self.isfluid=self.lumen[self.envelope]
        nums=np.full(shape,-1,dtype=np.int32)
        nums[self.envelope]=np.arange(self.n)
        b=np.zeros(self.n)
        left=[];right=[]
        for axis in range(3):
            first=[slice(None)]*3;first[axis]=slice(0,-1)
            second=first.copy();second[axis]=slice(1,None)
            before=nums[tuple(first)]
            after=nums[tuple(second)]
            ok=(before>=0)&(after>=0)
            left.append(before[ok]);right.append(after[ok])
            b+=np.bincount(before[(before>=0)&(after<0)],minlength=self.n)
            b+=np.bincount(after[(after>=0)&(before<0)],minlength=self.n)
        self.a=np.concatenate(left);self.b=np.concatenate(right)
        self.boundary_faces=b
        self.interfacial=self.isfluid[self.a]!=self.isfluid[self.b]
        # EDT measures center-to-center distance; subtract half a voxel for region selection.
        ext=ndi.distance_transform_edt(self.envelope,sampling=self.h)-self.h/2
        near=ndi.distance_transform_edt(~self.lumen,sampling=self.h)-self.h/2
        inner=self.envelope & ~self.lumen & (ext>=8)
        self.probes={key:mask[self.envelope] for key,mask in
                     dict(near=inner&(near<=6),all_inner=inner,deep=inner&(near>=10)).items()}

    def solve(self,load,ratio=1.,permeability=TRANSPARENT,outer=TRANSPARENT,fill="solid",tol=2e-10):
        # Divide the equations by D_t*h. The dimensionless diffusion conductance
        # is the reciprocal of each face resistance expressed in h/D_t.
        h,R=self.h,self.R
        if fill=="solid":
            diffusivity=np.ones(self.n)
            interface_resistance=0.
            sink=np.full(self.n,load*(h/R)**2)
        else:
            diffusivity=np.where(self.isfluid,ratio,1.)
            interface_resistance=self.interfacial*(R/(h*permeability))
            sink=(~self.isfluid)*load*(h/R)**2
        conductance=1./(.5/diffusivity[self.a]+.5/diffusivity[self.b]+interface_resistance)
        # The outer boundary touches tissue only.
        assert not np.any(self.boundary_faces[self.isfluid])
        bath=self.boundary_faces/(.5+R/(h*outer))
        diagonal=sink+bath+np.bincount(self.a,conductance,minlength=self.n)+np.bincount(self.b,conductance,minlength=self.n)
        idx=np.arange(self.n,dtype=np.int32)
        matrix=coo_matrix((np.concatenate((-conductance,-conductance,diagonal)),
                          (np.r_[self.a,self.b,idx],np.r_[self.b,self.a,idx])),
                         shape=(self.n,self.n)).tocsr()
        solution,status=cg(matrix,bath,x0=np.ones(self.n),rtol=tol,atol=0.,
                           M=diags(1/diagonal,format="csr"),maxiter=1800)
        assert status==0
        assert solution.min()>=-2e-8 and solution.max()<=1+2e-8
        # Fluxes are scaled by D_t*h*C_bath. Report relative budget separately.
        incoming=float(bath@(1-solution))
        consume=float(sink@solution)
        err=abs(incoming-consume)/max(1.,abs(incoming),abs(consume))
        assert err<8e-7
        return solution,dict(influx=incoming,consumption=consume,budget_error=err,
            relative_equation_residual=float(np.linalg.norm(matrix@solution-bath)/np.linalg.norm(bath)))


def geometry(frame,env,pocket,h):
    spacing=np.array(frame["spacing_zyx_um"])
    points=np.array(np.nonzero(env))
    lo=(np.floor(points.min(axis=1)*spacing/h).astype(int)-3)
    hi=(np.ceil(points.max(axis=1)*spacing/h).astype(int)+4)
    axes=[np.arange(a,b)*h/s for a,b,s in zip(lo,hi,spacing)]
    xyz=np.array(np.meshgrid(*axes,indexing="ij"))
    env_r=ndi.map_coordinates(env.astype("f"),xyz,order=1,prefilter=False)>=.5
    cavity=ndi.map_coordinates(pocket.astype("f"),xyz,order=1,prefilter=False)>=.5
    outside=int(np.count_nonzero(cavity&~env_r))
    assert outside==0
    return Grid(env_r,cavity,h,frame["R"]),lo*h


def metrics(grid,solution):
    result={}
    for name,mask in grid.probes.items():
        assert mask.any()
        values=solution[mask]
        result[name+"_mean"]=float(values.mean())
        result[name+"_p10"]=float(np.quantile(values,.1))
    return result


def cases(full):
    oxygen=[("oxygen",r,TRANSPARENT) for r in ((1.,1.5,3.) if full else (1.5,))]
    glucose=[("glucose",r,p) for r,p in itertools.product(
        (1.5,3.,10.) if full else (3.,),
        (.3,1.,3.,10.,30.,100.,TRANSPARENT) if full else (1.,10.,30.,TRANSPARENT))]
    return oxygen+glucose


def run():
    frame,labels,signal,prior,reads=source()
    output=[]; masks=[]
    for h,f,k in [(1.5,1.8,2.),(2.,1.8,2.),(1.,1.8,2.),
                  (1.5,1.5,2.),(1.5,2.1,2.),(1.5,1.8,2.25)]:
        env,clear=prior.shell(signal,k)
        pocket=labels[str(f)][2]==1
        assert clear and np.all(env[pocket])
        grid,origin=geometry(frame,env,pocket,h)
        meta=dict(h_um=h,cavity_threshold=f,cortex_threshold=k)
        masks.append(dict(**meta,envelope_um3=grid.n*h**3,lumen_um3=int(grid.isfluid.sum())*h**3,
                          **{name+"_um3":int(x.sum())*h**3 for name,x in grid.probes.items()}))
        full=(h,f,k)==(1.5,1.8,2.)
        key=cases(full)
        loads=(.03,.3,3.) if full else (.3,)
        design=[(load,TRANSPARENT,key) for load in loads]+[(.3,1.,[
                            ("oxygen",1.5,TRANSPARENT),("glucose",3.,10.),("glucose",3.,TRANSPARENT)])]
        for load,outer,scenarios in design:
            solid,sbudget=grid.solve(load,outer=outer)
            inert,ibudget=grid.solve(load,outer=outer,fill="inert")
            s=metrics(grid,solid);a=metrics(grid,inert)
            for species,ratio,p in scenarios:
                solution,cbudget=grid.solve(load,ratio,p,outer,fill="cavity")
                c=metrics(grid,solution)
                row=dict(**meta,da=load,outer_P="transparent" if np.isinf(outer) else outer,
                         species=species,ratio=ratio,P="transparent" if np.isinf(p) else p,
                         **{lab+"_"+key:value for lab,values in (("solid",s),("inert",a),("cavity",c)) for key,value in values.items()},
                         **{"total_pp_"+key:100*(c[key]-s[key]) for key in c},
                         **{"sink_only_pp_"+key:100*(a[key]-s[key]) for key in c},
                         **{"transport_only_pp_"+key:100*(c[key]-a[key]) for key in c},
                         **{"uptake_gain_pct_"+name:100*(c[name+"_mean"]/s[name+"_mean"]-1) for name in grid.probes},
                         **{lab+"_"+key:value for lab,values in (("solid",sbudget),("inert",ibudget),("cavity",cbudget)) for key,value in values.items()})
                output.append(row)
                if full and load==.3 and np.isinf(outer) and ((species=="oxygen" and ratio==1.5) or (species=="glucose" and ratio==3. and (p==1. or np.isinf(p)))):
                    modes={"solid":solid,"inert":inert,"cavity":solution}
                    maps={}
                    for label,vector in modes.items():
                        buf=np.full(grid.envelope.shape,np.nan)
                        buf[grid.envelope]=vector
                        maps[label]=buf
                    np.savez_compressed(HERE/f"{species}-{row['P']}-maps.npz",**maps,envelope=grid.envelope,fluid=grid.lumen,
                                       origin_zyx_um=origin,spacing_um=h)
        print("completed",meta,"voxels",grid.n,flush=True)
    with (HERE/"scores.csv").open("w",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(output[0]))
        writer.writeheader()
        writer.writerows(output)
    data=dict(protocol_sha256=LOCK,producer_sha256=sha(HERE/"run.py"),source_reads=reads,
         source="200909_e1",scored_frame=frame["burst"],t_h=frame["t_h"],R_um=frame["R"],
         frame_sha256=frame["sha256"],masks=masks,rows=len(output),score_sha256=sha(HERE/"scores.csv"))
    (HERE/"results.json").write_text(json.dumps(data,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    run()
