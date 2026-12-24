"""Compute depletion fields using only three pre-detection images of September e1."""
import csv
import hashlib
import importlib.util
import json
from pathlib import Path
import sys
import xml.etree.ElementTree as ET

import numpy as np
from scipy import ndimage as ndi
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import cg

HERE=Path(__file__).resolve().parent
LOCK="1a238e4525337b6c285a984aa261945aed7bcc155af4c9a01e0a20f4f8fd1552"
ROOT=HERE.parents[2]
PRIOR=HERE.parent/"2026-12-04-cavity-resource-delivery"
LOCAL=HERE.parent/"2026-12-04-local-cavity-cortex"
BASE=Path("/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-september-screen-v1")
FRAMES={1.5:"20200910_015448_30_blebstart",2.0:"20200910_022448_28",2.5:"20200910_025448_29"}


def digest(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def import_file(name,p,sha):
    assert digest(p)==sha
    spec=importlib.util.spec_from_file_location(name,p)
    module=importlib.util.module_from_spec(spec)
    sys.modules[name]=module
    spec.loader.exec_module(module)
    return module


def open_pre_detection():
    sys.path.insert(0,str(ROOT))
    from benchmarks import blastocyst_september_screen as detector
    import tifffile
    path=BASE/"september_measurements.csv"
    with path.open() as f:
        refs={r["burst"]:r for r in csv.DictReader(f) if r["embryo"]=="200909_e1" and r["burst"] in FRAMES.values()}
    for t,b in FRAMES.items():
        r=refs[b];assert float(r["time_h"])==t
        folder=BASE/"raw/200909_e1"
        image=folder/(b+"__t0001_Channel_1.tif")
        meta=folder/(b+"__companion.ome")
        assert digest(image)==r["sha256"]
        im=ET.parse(meta).find(".//{*}Image")
        assert im.get("Name")=="e1_Single plane"
        p=im.find("{*}Pixels")
        xyz=np.array([float(p.get("PhysicalSize"+k)) for k in "ZYX"])
        np.testing.assert_array_equal(xyz,[float(r["d"+k+"_um"]) for k in "zyx"])
        assert all(p.get("PhysicalSize"+k+"Unit")=="µm" for k in "ZYX")
        ent=p.find("{*}TiffData[@FirstT='0']")
        assert all(ent.get(k)==v for k,v in dict(FirstC="0",FirstZ="0",IFD="0",PlaneCount="41").items())
        with tifffile.TiffFile(image) as f:
            assert len(f.pages)==int(p.get("SizeZ"))==41
            assert ET.fromstring(f.pages[0].description).get("UUID")==ent.find("{*}UUID").text.strip()
            signal=np.stack([detector.preprocess_plane(page.asarray()).astype("float32") for page in f.pages])
        xyz*=np.array([1,detector.BLOCK,detector.BLOCK])
        c,R=detector.cortex_geometry_um(signal,*xyz[::-1])
        assert abs(R-float(r["cortex_equiv_radius_um"]))<1e-8
        faces=max(float(signal.take(k,axis=i).max()) for k in (0,-1) for i in range(3))
        assert faces<=2
        for threshold in detector.THRESHOLDS:
            comps,_=detector.enclosed_cavities(signal,threshold,xyz.prod())
            assert not comps
            assert not float(r[f"t{threshold}".replace(".","p")+"_largest_um3"])
        yield dict(time_h=t,burst=b,R=R,tissue_center_um=c[::-1].tolist(),spacing_zyx_um=xyz.tolist(),
                   tiff_sha256=r["sha256"],ome_sha256=digest(meta),face_max=faces,
                   detector_sha256=digest(Path(detector.__file__)),manifest_sha256=digest(path)),signal


def layered(grid,weights,load,uniform=False):
    # Same half-cell boundary and face weights as the established solid-fill solver.
    reaction=weights*load*(grid.h/grid.R)**2
    bath=2*grid.boundary_faces
    deg=np.bincount(grid.a,minlength=grid.n)+np.bincount(grid.b,minlength=grid.n)
    diagonal=deg+bath+reaction
    n=np.arange(grid.n)
    direction=np.r_[grid.a,grid.b,n];reverse=np.r_[grid.b,grid.a,n]
    coeff=np.r_[-np.ones(2*len(grid.a)),diagonal]
    mat=coo_matrix((coeff,(direction,reverse)),shape=(grid.n,grid.n)).tocsr()
    x,info=cg(mat,bath,x0=np.ones(grid.n),M=diags(1/diagonal,format="csr"),rtol=2e-10,maxiter=1800)
    assert info==0 and min(x)>=0 and max(x)<1+1.e-8
    inflow=bath@(1-x)
    consumption=reaction@x
    budget=float(abs(inflow-consumption)/max(1,inflow,consumption))
    assert budget<8.e-7
    return x,budget


def main():
    assert digest(HERE/"protocol.md")==LOCK
    prior=import_file("delivery_ref",PRIOR/"run.py","c9b98ed3ec67e7b84fdc8cdeb631b7dcf60984f3a038295a83e41a42deb33bc4")
    local=import_file("cortex_ref",LOCAL/"measure.py","10efa9708ab832d4ccb04cf6713001a2490446e6cf58c8db9759c950da59572b")
    summary=[]
    arrays={}
    for row,im in open_pre_detection():
        t=row["time_h"]
        designs=[(1.5,2.)]+([(1.5,2.25),(1.,2.)] if t==2.5 else [])
        for h,k in designs:
            env,clear=local.shell(im,k)
            assert clear
            grid,origin=prior.geometry(row,env,np.zeros_like(env,dtype=bool),h)
            xyz=np.argwhere(grid.envelope)*h+origin-np.array(row["tissue_center_um"])
            depth=(ndi.distance_transform_edt(grid.envelope,sampling=h)-h/2)[grid.envelope]
            label=f"t{t}_h{h}_c{k}"
            arrays[label+"_xyz"]=xyz
            arrays[label+"_depth"]=depth
            arrays[label+"_mask"]=grid.envelope
            solvers={}
            for scenario in ("weak","moderate","strong","surface_demand","limited_supply"):
                if k!=2. and scenario not in ("moderate","surface_demand"): continue
                load={"weak":.03,"strong":3.}.get(scenario,.3)
                weights=np.ones(grid.n)
                if scenario=="surface_demand":
                    weights=np.where(depth<8,3.,1.)
                    weights/=weights.mean()
                    c,err=layered(grid,weights,load)
                else:
                    c,budget=grid.solve(load,outer=1. if scenario=="limited_supply" else np.inf)
                    err=budget["budget_error"]
                if scenario=="moderate":
                    independent,_=layered(grid,weights,load)
                    assert np.max(abs(c-independent))<2e-8
                solvers[scenario]=dict(load=load,max_budget_error=err,relative_outer_consumption=float(weights[depth<8].mean()),
                                       relative_inner_consumption=float(weights[depth>=8].mean()))
                arrays[label+"_"+scenario]=c
            summary.append(dict(acquisition=row,spacing_um=h,cortex_threshold=k,label=label,grid_voxels=grid.n,
                                solvers=solvers,origin_zyx_um=origin.tolist()))
    path=HERE/"predicted_fields.npz"
    np.savez_compressed(path,**arrays)
    manifest=dict(protocol=LOCK,field_sha256=digest(path),producer_sha256=digest(Path(__file__)),entries=summary)
    (HERE/"forecast.json").write_text(json.dumps(manifest,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
