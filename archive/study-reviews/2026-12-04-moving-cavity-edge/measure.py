"""Account for normalized cavity displacement on the three exposed e1 stacks."""
import csv
import hashlib
import importlib.util
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

HERE=Path(__file__).resolve().parent
PRE=HERE.parent/"2026-12-04-enclosed-cavity-growth"
LOCK="12647836d17cf183a141a60b0c8a36da9f7d90dbebf7a9ac047791aec3d70a22"
SOURCE_HASH="47455cba18a0323ec7fb5a1dba7e985952a0bcbbe49dd521eecd1b430f0071a1"
RUN_HASH="3385296ed5c62f91b51ca02f4275b30cafe7d67c82dc24e034eef8a70313cf71"
Q=(.95,.99,1.)
FRAMES=("20200910_032448_30_blebend","20200910_035448_30","20200910_042448_29")


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def close(a,b):
    np.testing.assert_allclose(a,b,atol=2.e-12,rtol=0)


def kfactor(q):
    return brentq(lambda k:(2+3*k-k**3)/4-q,0.,1.,xtol=1e-14)


def calc(first,cur,k):
    observed=first["centroid"]-cur["centroid"]
    growth=k*(cur["rel_radius"]-first["rel_radius"])
    edge=first["edge"]-cur["edge"]
    prediction=growth+edge
    residual=observed-prediction
    span_delta=(cur["edge"]-cur["centroid"])-(first["edge"]-first["centroid"])
    close(residual,span_delta-growth)
    return dict(observed_inward=observed,modeled_growth=growth,edge_inward=edge,
                predicted_inward=prediction,fixed_edge_residual=observed-growth,
                moving_edge_residual=residual,abs_residual=abs(residual),observed_outer_span_change=span_delta)


def main():
    assert digest(HERE/"protocol.md")==LOCK
    assert digest(PRE/"results.json")==SOURCE_HASH and digest(PRE/"run.py")==RUN_HASH
    source=json.loads((PRE/"results.json").read_text())
    assert tuple(source["reads"])==FRAMES
    spec=importlib.util.spec_from_file_location("previous_enclosed",PRE/"run.py")
    prior=importlib.util.module_from_spec(spec);spec.loader.exec_module(prior)
    assert prior.FRAMES==FRAMES and "september-screen" in str(prior.SOURCE)
    assert prior.sha(prior.SOURCE/"september_measurements.csv")==source["manifest_sha256"]
    assert prior.sha(Path(prior.tracker.__file__))==source["tracker_sha256"]
    assert prior.sha(prior.ROOT/"benchmarks/blastocyst_september_screen.py")==source["preprocessing_sha256"]
    frames,masks,pictures=prior.images()
    del pictures
    assert frames==source["frames"] and all(f["covered"] for f in frames)
    scores=[]; readings=[]; lens=[]; max_old_error=0.
    for key,labs in masks.items():
        registered=source["tracking"][key]
        assert registered["passed"]
        for scheme,align in (("camera",False),("tissue",True)):
            pair=prior.tracker.track(labs,frames,np.array(frames[0]["spacing_zyx_um"]),(0,2),align)
            assert json.loads(json.dumps(pair["from_onset"]))==registered["registrations"][scheme]["path"]
        start={}
        for i,rank in registered["registrations"]["tissue"]["path"]:
            f=frames[i]
            vox=np.argwhere(labs[i]==rank)
            spacing=np.array(f["spacing_zyx_um"])
            pts=(vox*spacing-f["tissue_center_um"])/f["R"]
            c=pts.mean(axis=0)
            axis=c/np.linalg.norm(c)
            if i==0: axis0=axis.copy()
            turn=np.rad2deg(np.arccos(np.clip(axis@axis0,-1.,1.))) if i else 0.
            v=len(vox)*spacing.prod()
            rel_r=np.cbrt(3*v/(4*np.pi))/f["R"]
            oldp=f["pockets"][key][rank-1]
            close(v,oldp["volume_um3"]);close(np.linalg.norm(c),oldp["e"])
            for axis_name,direction in (("current_radial",axis),("onset_radial",axis0)):
                z=pts@direction
                zc=float(z.mean())
                for q,edge in zip(Q,np.quantile(z,Q)):
                    p=dict(threshold=float(key),time_h=f["t_h"],axis=axis_name,q=q,centroid=zc,edge=float(edge),
                           volume_pL=v/1000,rel_radius=rel_r,axis_rotation_deg=float(turn))
                    readings.append(p)
                    if i==0:
                        start[(axis_name,q)]=p
                        continue
                    methods=[("matched_percentile",kfactor(q))]
                    if q==.99: methods.insert(0,("original_full_radius",1.))
                    for method,k in methods:
                        sc=calc(start[axis_name,q],p,k)
                        scores.append(dict(threshold=float(key),time_h=f["t_h"],axis=axis_name,
                                           q=q,method=method,sphere_factor=k,**sc))
                        if axis_name=="current_radial" and q==.99 and method=="original_full_radius":
                            old=source["scores"][key][i-1]
                            for x,y in [(sc["fixed_edge_residual"],old["sphere_excess"]),
                                        (sc["edge_inward"],-old["outer_shift"]),(edge,oldp["outer"]),
                                        (zc,old["e"]),(sc["observed_inward"],-old["shift"])]:
                                close(x,y);max_old_error=max(max_old_error,abs(x-y))
                            lens.append(dict(threshold=float(key),time_h=f["t_h"],adjusted_bounds=[
                                x-sc["edge_inward"] for x in old["lens_excess_bounded"]]))
    inputs=[dict(burst=f["burst"],tiff_sha256=f["sha256"],ome_sha256=f["ome_sha256"]) for f in frames]
    data=dict(protocol_sha256=LOCK,previous_results_sha256=SOURCE_HASH,previous_loader_sha256=RUN_HASH,
              measurement_sha256=digest(HERE/"measure.py"),source="200909_e1",inputs=inputs,
              prior_geometry_max_error=max_old_error,readings=readings,scores=scores,lens_sensitivity=lens)
    (HERE/"results.json").write_text(json.dumps(data,indent=2,allow_nan=False)+"\n")
    with (HERE/"scores.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(scores[0]));w.writeheader();w.writerows(scores)
    for r in scores:
        if r["axis"]=="current_radial" and r["q"]==.99:
            print(*[r[x] for x in ("threshold","time_h","method")],
                  *[round(r[x]*100,4) for x in ("observed_inward","modeled_growth","edge_inward","predicted_inward","moving_edge_residual")])

if __name__=="__main__":
    main()
