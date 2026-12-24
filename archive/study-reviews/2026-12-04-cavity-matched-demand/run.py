"""Match uptake capacity in a finite-volume resource model on September e1."""
import csv
import hashlib
import importlib.util
import json
from pathlib import Path
import sys

import numpy as np
from scipy import ndimage as ndi
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import cg

HERE=Path(__file__).resolve().parent
PRE=HERE.parent/"2026-12-04-cavity-resource-delivery"
LOCK="e5ae532136077dda47cda08245a65064a9519e7fe939221c2eb1717489e5a9b6"
INF=np.inf


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def load_library():
    assert sha(HERE/"protocol.md")==LOCK
    assert sha(PRE/"run.py")=="c9b98ed3ec67e7b84fdc8cdeb631b7dcf60984f3a038295a83e41a42deb33bc4"
    assert sha(PRE/"scores.csv")=="e9d3952acbbd2b855fdbac4d8edbf38a726f909075d1fe9ef2082784f1722232"
    spec=importlib.util.spec_from_file_location("delivery_ref", PRE/"run.py")
    mod=importlib.util.module_from_spec(spec)
    sys.modules[spec.name]=mod
    spec.loader.exec_module(mod)
    return mod


def uptake_maps(grid):
    h=grid.h
    isfluid=grid.isfluid
    target=grid.probes["near"]
    dist=(ndi.distance_transform_edt(~grid.lumen,sampling=h)-h/2)[grid.envelope]
    depth=(ndi.distance_transform_edt(grid.envelope,sampling=h)-h/2)[grid.envelope]
    eligible=~target & ~isfluid
    maps={"solid":np.ones(grid.n), "removed":(~isfluid).astype(float)}
    descriptions={}
    for name,recipient in (
            ("nearby",eligible&(dist>6)&(dist<=12)),
            ("distributed",eligible),
            ("near_9",eligible&(dist>6)&(dist<=9)),
            ("near_15",eligible&(dist>6)&(dist<=15)),
            ("inner_nearby",eligible&(dist>6)&(dist<=12)&(depth>=8))):
        assert recipient.any()
        weights=maps["removed"].copy()
        weights[recipient]+=isfluid.sum()/recipient.sum()
        assert not any(weights[isfluid]) and np.all(weights[target]==1)
        assert abs(np.sum(weights)-grid.n)/grid.n < 1e-13
        maps[name]=weights
        descriptions[name]=dict(recipient_volume_um3=float(recipient.sum()*h**3),
                                uptake_coefficient_factor=float(weights[recipient][0]),
                                center_to_surface_mean_um=float(depth[recipient].mean()))
    return maps,descriptions


class Transport:
    def __init__(self,grid,ratio,p,outer):
        # Work in the same per-face conductance units as the earlier solver.
        h,R=grid.h,grid.R
        tissue_resistance=np.where(grid.isfluid,.5/ratio,.5)
        faces=1/(tissue_resistance[grid.a]+tissue_resistance[grid.b]+grid.interfacial*R/(h*p))
        bath=grid.boundary_faces/(.5+R/(h*outer))
        degree=np.bincount(grid.a,faces,minlength=grid.n)+np.bincount(grid.b,faces,minlength=grid.n)
        self.bath=bath
        self.diagonal=degree+bath
        self.laplacian=coo_matrix((np.r_[-faces,-faces],(np.r_[grid.a,grid.b],np.r_[grid.b,grid.a])),
                                  shape=(grid.n,grid.n)).tocsr()
        self.scale=(h/R)**2

    def solve(self,da,weights,tol=2e-10):
        uptake=da*self.scale*weights
        diagonal=self.diagonal+uptake
        system=self.laplacian+diags(diagonal,format="csr")
        c,status=cg(system,self.bath,x0=np.ones(len(weights)),rtol=tol,atol=0.,
                    M=diags(1/diagonal,format="csr"),maxiter=1800)
        assert status==0 and c.min()>=-2e-8 and c.max()<=1+2e-8
        inward=float(self.bath@(1-c))
        sink=float(uptake@c)
        error=abs(inward-sink)/max(1,abs(inward),abs(sink))
        assert error<8e-7
        return c,error,inward,sink


def metrics(grid,c,weights):
    v={}
    for key,mask in grid.probes.items():
        v[key+"_mean"]=float(c[mask].mean())
        v[key+"_p10"]=float(np.quantile(c[mask],.1))
    v["capacity"]=float(weights.sum()/grid.n)
    v["whole_uptake_at_fixed_da"]=float((weights*c).sum()/grid.n)
    return v


def serialize(v):
    return "transparent" if np.isinf(v) else v


def parameter_sets(full):
    rep=[("oxygen",1.5,INF),("glucose",3.,.3),("glucose",3.,10.),("glucose",3.,INF)]
    if not full:
        return [(.3,INF,rep)]
    sweep=[("oxygen",r,INF) for r in (1.,1.5,3.)]
    sweep += [("glucose",r,p) for r in (1.5,3.,10.) for p in (.3,1.,3.,10.,30.,100.,INF)]
    return [(.3,INF,sweep),(.03,INF,rep),(3.,INF,rep),(.3,1.,rep)]


def run():
    prior=load_library()
    frame,labels,signal,local,reads=prior.source()
    output=[]
    geometries=[]
    checks=[]
    # Retain only the two relocation maps for segmentation and spacing checks.
    for h,f,k in [(1.5,1.8,2.),(2.,1.8,2.),(1.,1.8,2.),(1.5,1.5,2.),(1.5,2.1,2.),(1.5,1.8,2.25)]:
        env,clear=local.shell(signal,k)
        mask=labels[str(f)][2]==1
        assert clear and np.all(env[mask])
        grid,_=prior.geometry(frame,env,mask,h)
        maps,mapping=uptake_maps(grid)
        design=dict(h_um=h,cavity_threshold=f,cortex_threshold=k)
        full=(h,f,k)==(1.5,1.8,2.)
        tags=["removed","nearby","distributed"]
        geometries.append(dict(**design,embryo_voxels=grid.n,lumen_voxels=int(grid.isfluid.sum()),
                               target_voxels=int(grid.probes["near"].sum()),assignments=mapping))
        for da,outer,cases in parameter_sets(full):
            inert_model=Transport(grid,1.,INF,outer)
            solid,err0,flux0,uptake0=inert_model.solve(da,maps["solid"])
            original,_=grid.solve(da,outer=outer)
            assert np.max(abs(solid-original))<1e-7
            base=metrics(grid,solid,maps["solid"])
            more=tags+["near_9","near_15","inner_nearby"] if full and da==.3 and np.isinf(outer) else tags
            inert={tag:metrics(grid,inert_model.solve(da,maps[tag])[0],maps[tag]) for tag in more}
            for species,ratio,p in cases:
                model=Transport(grid,ratio,p,outer)
                names=more if (ratio==1.5 and species=="oxygen" or ratio==3. and species=="glucose" and p in (.3,10.,INF)) else tags
                for arm in names:
                    c,err,flux,sink=model.solve(da,maps[arm])
                    res=metrics(grid,c,maps[arm])
                    if arm=="removed" and full:
                        ref,_=grid.solve(da,ratio,p,outer,fill="cavity")
                        assert np.max(abs(c-ref))<1e-7
                    if ratio==1. and np.isinf(p):
                        assert abs(res["near_mean"]-inert[arm]["near_mean"])<1e-12
                    if full and da==.3 and np.isinf(outer) and arm in ("nearby","distributed") and (
                        (species=="oxygen" and ratio==1.5) or (species=="glucose" and ratio==3. and p==.3)):
                        tight=model.solve(da,maps[arm],tol=2e-13)[0]
                        e=float(np.max(abs(tight-c)));assert e<1e-6
                        checks.append(dict(arm=arm,species=species,max_concentration_error=e))
                    output.append(dict(**design,da=da,outer_P=serialize(outer),species=species,ratio=ratio,
                              P=serialize(p),assignment=arm,
                              concentration_balance_error=err,solid_balance_error=err0,
                              model_influx=flux,model_consumption=sink,solid_influx=flux0,solid_consumption=uptake0,
                              capacity_ratio=res["capacity"],whole_uptake_ratio=res["whole_uptake_at_fixed_da"]/base["whole_uptake_at_fixed_da"],
                              target_uptake_gain_pct=100*(res["near_mean"]/base["near_mean"]-1),
                              **{f"solid_{key}":base[key] for key in ("near_mean","near_p10","all_inner_mean","deep_mean")},
                              **{f"gain_pp_{key}":100*(res[key]-base[key]) for key in ("near_mean","near_p10","all_inner_mean","deep_mean")},
                              inert_gain_pp_near_mean=100*(inert[arm]["near_mean"]-base["near_mean"]),
                              transport_gain_pp_near_mean=100*(res["near_mean"]-inert[arm]["near_mean"])))
        print(f"Finished h={h}, masks {f}/{k}, voxel count {grid.n}",flush=True)
    with (HERE/"scores.csv").open("w",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(output[0]))
        writer.writeheader()
        writer.writerows(output)
    manifest=dict(protocol_sha256=LOCK,producer_sha256=sha(HERE/"run.py"),scores_sha256=sha(HERE/"scores.csv"),
                  embryo="200909_e1",source_reads=reads,frame=frame["burst"],frame_sha256=frame["sha256"],
                  previous_scores_sha256=sha(PRE/"scores.csv"),geometries=geometries,checks=checks,rows=len(output))
    (HERE/"results.json").write_text(json.dumps(manifest,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    run()
