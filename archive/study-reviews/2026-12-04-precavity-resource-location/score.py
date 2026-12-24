"""Compare frozen pre-detection fields to the already observed 3 h cavity direction."""
import csv
import json
from pathlib import Path

import numpy as np

from forecast import HERE,LOCK,digest

OBS=HERE.parent/"2026-12-04-enclosed-cavity-growth/results.json"


def unit(v):
    return v/np.linalg.norm(v)


def angles(v,dirs):
    return np.rad2deg(np.arccos(np.clip(dirs@v,-1,1)))


def controls(n=256):
    z=1-(2*np.arange(n)+1)/n
    phi=np.pi*(3-np.sqrt(5))*np.arange(n)
    xy=np.sqrt(1-z*z)
    return np.column_stack((z,xy*np.sin(phi),xy*np.cos(phi)))


def neighbor_directions(v):
    u=unit(np.cross(v,np.array([0.,0.,1.])))
    w=np.cross(v,u)
    around=np.deg2rad(np.arange(0,360,30))
    normals=np.cos(around[:,None])*u+np.sin(around[:,None])*w
    result=[v]
    for a in np.deg2rad([5,10,15]):
        result.extend(np.cos(a)*v+np.sin(a)*normals)
    return np.array(result)


def cone_means(points,values,dirs):
    keep=points@dirs.T>=np.cos(np.deg2rad(18))
    number=keep.sum(axis=0)
    means=keep.T@values/np.maximum(number[:,None],1)
    return means,number


def adjusted(c,depth):
    bins=(depth/2).astype(int)
    return c-(np.bincount(bins,c)/np.maximum(1,np.bincount(bins)))[bins]


def scores(c,reference,num,target,observed,dirs,desc=False):
    keep=num>=20
    assert target>=20 and keep.sum()>=240
    ctl=reference[keep]
    if desc:
        ctl=-ctl;c=-c
    best=np.where(keep)[0][np.argmin(ctl)]
    better=int((ctl<c-1.e-12).sum())
    return dict(better=better,eligible=int(keep.sum()),percentile=100*better/len(ctl),
                best_angle_deg=float(angles(observed,dirs[[best]])[0]),
                observed_value=-c if desc else c,mean_references=float(np.mean(ctl))*(-1 if desc else 1),
                strongest_direction_zyx=dirs[best].tolist())


def main():
    assert digest(HERE/"protocol.md")==LOCK
    assert (HERE/"forecast.sha256").read_text().split()[0]==digest(HERE/"forecast.json")
    forecast=json.loads((HERE/"forecast.json").read_text())
    assert forecast["field_sha256"]==digest(HERE/"predicted_fields.npz")
    assert forecast["producer_sha256"]==digest(HERE/"forecast.py")
    assert digest(OBS)=="47455cba18a0323ec7fb5a1dba7e985952a0bcbbe49dd521eecd1b430f0071a1"
    frame=json.loads(OBS.read_text())["frames"][0]
    assert frame["t_h"]==3
    center=np.array(frame["tissue_center_um"])
    positions={}
    for f in ("1.5","1.8","2.1"):
        observed=np.array(frame["pockets"][f][0]["centroid_zyx_um"])-center
        positions[f]=dict(axis=unit(observed),r_R=np.linalg.norm(observed)/frame["R"])
    dirs=controls()
    output=[]; controls_scores=[]
    with np.load(HERE/"predicted_fields.npz") as fields:
        for entry in forecast["entries"]:
            name=entry["label"]
            meta=dict(entry=name,t_h=entry["acquisition"]["time_h"],h_um=entry["spacing_um"],k=entry["cortex_threshold"])
            xyz=fields[name+"_xyz"]
            rad=np.linalg.norm(xyz,axis=1)
            depth=fields[name+"_depth"]
            R=entry["acquisition"]["R"]
            good=(.65*R<=rad)&(rad<=.85*R)&(depth>=4)
            unit_xyz=xyz[good]/rad[good,None]
            names=list(entry["solvers"])
            c=np.column_stack([fields[name+"_"+s][good] for s in names])
            depth_good=depth[good]
            v=np.column_stack((depth_good,c,*[adjusted(c[:,j],depth_good) for j in range(len(names))]))
            neighborhoods=neighbor_directions(positions["1.8"]["axis"])
            full=np.vstack((dirs,np.array([p["axis"] for p in positions.values()]),neighborhoods))
            md,counts=cone_means(unit_xyz,v,full)
            n=len(dirs)
            for j,scenario in enumerate(names):
                vector=fields[name+"_"+scenario]
                low=int(vector.argmin())
                for f in ("1.5","1.8","2.1"):
                    d=positions[f]["axis"]
                    q=n+list(positions).index(f)
                    row=dict(**meta,scenario=scenario,cavity_threshold=float(f),observed_r_R=positions[f]["r_R"],
                             voxels=int(counts[q]),absolute_min=float(vector[low]),
                             absolute_min_r_R=float(rad[low]/R),absolute_min_depth_um=float(depth[low]))
                    for key,offset in (("depth",0),("raw",j+1),("adjusted",len(names)+1+j)):
                        row[key]=scores(md[q,offset],md[:n,offset],counts[:n],counts[q],d,dirs,desc=key=="depth")
                        if f=="1.8":
                            row[key]["within_15deg_percentile_range"]=[float(x) for x in [
                                min(scores(md[q2,offset],md[:n,offset],counts[:n],counts[q2],d,dirs,desc=key=="depth")["percentile"] for q2 in range(n+3,len(full))),
                                max(scores(md[q2,offset],md[:n,offset],counts[:n],counts[q2],d,dirs,desc=key=="depth")["percentile"] for q2 in range(n+3,len(full)))]]
                    row["passes_location_rule"]=all(row[key]["percentile"]<=10 and row[key]["best_angle_deg"]<=30 for key in ("raw","adjusted"))
                    output.append(row)
                for k in range(n):
                    controls_scores.append(dict(**meta,scenario=scenario,dir_z=dirs[k,0],dir_y=dirs[k,1],dir_x=dirs[k,2],
                        depth_um=md[k,0],concentration=md[k,j+1],depth_adjusted=md[k,len(names)+1+j],voxels=int(counts[k])))
    (HERE/"scores.json").write_text(json.dumps(dict(protocol=LOCK,forecast_sha256=digest(HERE/"forecast.json"),
         score_sha256=digest(Path(__file__)),survey=[dict(k=k,axis=v["axis"].tolist(),r_R=v["r_R"]) for k,v in positions.items()],
         comparisons=output),indent=2,allow_nan=False)+"\n")
    with (HERE/"controls.csv").open("w",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(controls_scores[0]))
        writer.writeheader()
        writer.writerows(controls_scores)


if __name__=="__main__":
    main()
