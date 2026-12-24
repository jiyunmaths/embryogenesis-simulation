"""Compare matched cortical footprints within three allowed September e1 stacks."""
import csv
import hashlib
import importlib.util
import json
from pathlib import Path

import numpy as np

HERE=Path(__file__).resolve().parent
PRE=HERE.parent/"2026-12-04-local-cavity-cortex"
LOCK="b2b6c5151d36504be82b39342b49e2511619ab02275f7be10bf2104d0f59b56b"
GOLD=np.pi*(3-np.sqrt(5.))


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def dump(name,data):
    (HERE/name).write_text(json.dumps(data,indent=2,allow_nan=False)+"\n")


def unit(v):
    return v/np.linalg.norm(v)


def rotation(u,v):
    # Rodrigues rotation. Antipodes are handled by central reflection separately.
    w=np.cross(u,v)
    K=np.array([[0,-w[2],w[1]],[w[2],0,-w[0]],[-w[1],w[0],0]])
    c=float(u@v)
    if c<-.999: raise ValueError("Ambiguous transport of orientation")
    return np.eye(3)+K+(K@K)/(1+c)


def atlas(pole,offset=0):
    base=np.array([1.,0.,0.])
    if abs(base@pole)>.999: base=np.array([0.,1.,0.])
    east=unit(base-(base@pole)*pole); north=np.cross(pole,east)
    dirs={0:np.eye(3),1:-np.eye(3)}
    for i in range(48):
        z=(i+.5)/48*np.cos(np.deg2rad(20.))
        phi=i*GOLD+offset
        v=z*pole+np.sqrt(1-z*z)*(np.cos(phi)*east+np.sin(phi)*north)
        A=rotation(pole,v);dirs[2+2*i]=A;dirs[3+2*i]=-A
    return dirs


def library():
    assert digest(HERE/"protocol.md")==LOCK
    assert digest(PRE/"measure.py")=="10efa9708ab832d4ccb04cf6713001a2490446e6cf58c8db9759c950da59572b"
    assert digest(PRE/"results.json")=="7dd54e8b3ac2d734f14f90e72465de3e17856db61f28ca357295b1c2f4f432d1"
    spec=importlib.util.spec_from_file_location("local_e1",PRE/"measure.py")
    mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
    assert mod.FRAMES==("20200910_032448_30_blebend","20200910_035448_30","20200910_042448_29")
    return mod


def stats(c,op,ctrl):
    c=float(c); op=float(op); ctrl=np.asarray(ctrl)
    median=float(np.median(ctrl))
    return dict(cavity=c,opposite=op,reference_median=median,
                q25=float(np.quantile(ctrl,.25)),q75=float(np.quantile(ctrl,.75)),
                ref_min=float(ctrl.min()),ref_max=float(ctrl.max()),reference_n=len(ctrl),
                cavity_minus_opposite=c-op,cavity_minus_median=c-median,
                greater=int((ctrl>c+1.e-10).sum()),tied=int((np.abs(ctrl-c)<=1.e-10).sum()),
                opposite_span_loss=c+op)


def main():
    lib=library();frames,labels,signals=lib.load()
    old=json.loads((PRE/"results.json").read_text())
    envs={k:[lib.shell(sig,k) for sig in signals] for k in (1.75,2.,2.25)}
    support=[]; measurements=[];summary=[]; exclusions=[];checks=[]
    for k,env in envs.items():
        for i,(m,clear) in enumerate(env):
            support.append(dict(cortex_threshold=k,t_h=frames[i]["t_h"],clear=clear,
                cavity_containment={str(f):float(m[labels[str(f)][i]==1].mean()) for f in (1.5,1.8,2.1)}))
    configs=[(f,k,reg,0.) for f,k in ((1.8,2.),(1.8,2.25),(1.8,1.75),(1.5,2.),(2.1,2.))
             for reg in ("follow","fixed")]+[(1.8,2.,"follow",GOLD/2)]
    for f,k,reg,offset in configs:
        meta=dict(fluid_threshold=f,cortex_threshold=k,registration=reg,grid=("turned" if offset else "primary"))
        bad=[r["t_h"] for r in support if r["cortex_threshold"]==k and (not r["clear"] or r["cavity_containment"][str(f)]<.99)]
        if bad:
            exclusions.append(dict(**meta,ineligible_hours=bad));continue
        saved=[]
        for i,frame in enumerate(frames):
            sp=np.array(frame["spacing_zyx_um"]);c=np.array(frame["tissue_center_um"]);R=frame["R"]
            d=unit(np.array(frame["pockets"][str(f)][0]["centroid_zyx_um"])-c)
            _,offs=lib.cap(labels[str(f)][i]==1,sp,c,d,.99)
            if not i:
                d0=d;off0=offs;rots=atlas(d0,offset)
            if reg=="fixed":d=d0;offs=off0*(R/frames[0]["R"])
            Q=rotation(d0,d)
            vals=[]
            for n,A in rots.items():
                rot=Q@A@Q.T
                direc=rot@d; foot=offs@rot.T
                cross=lib.crossings((envs[k][i][0],),sp,c,direc,foot,R,.1)[0]
                if not np.isfinite(cross).all(): raise ValueError(("Missing surface",meta,frame["t_h"],n))
                z=float(np.median(cross));vals.append(z)
                measurements.append(dict(**meta,t_h=frame["t_h"],region=n,
                    dir_z=direc[0],dir_y=direc[1],dir_x=direc[2],rays=len(foot),rho_um=z,rho_R=z/R))
                if (f,k,reg,offset)==(1.8,2.,"follow",0.) and n in (0,1,2,27,52,97):
                    fine=lib.crossings((envs[k][i][0],),sp,c,direc,foot,R,.05)[0]
                    checks.append(dict(t_h=frame["t_h"],region=n,coarse_fine_um=z-float(np.median(fine))))
                if reg=="follow" and n==0:
                    oldr=next(r for r in old["measurements"] if r["fluid_threshold"]==f and r["cortex_threshold"]==k and
                              r["axis"]=="current" and r["cap_q"]==.99 and r["time_h"]==frame["t_h"])
                    assert abs(z-oldr["C_um"])<1.e-8
            saved.append(np.array(vals))
        incl=np.array([abs(abs((A@d0)[0])-abs(d0[0]))<=.15 for n,A in rots.items() if n>=2])
        for a,b in [(0,1),(1,2),(0,2)]:
            record=dict(**meta,start_h=frames[a]["t_h"],end_h=frames[b]["t_h"])
            for kind in ("um","R"):
                ra,rb=[1. if kind=="um" else frames[h]["R"] for h in (a,b)]
                disp=saved[a]/ra-saved[b]/rb
                record[kind]=stats(disp[0],disp[1],disp[2:])
                record["inclination_matched_"+kind]=stats(disp[0],disp[1],disp[2:][incl])
            summary.append(record)
    with (HERE/"regions.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=measurements[0]);w.writeheader();w.writerows(measurements)
    dump("results.json",dict(protocol_sha256=LOCK,producer_sha256=digest(Path(__file__)),
         inputs=old["inputs"],support=support,excluded=exclusions,intervals=summary,
         half_step_checks=checks,regions_sha256=digest(HERE/"regions.csv")))
    for row in summary:
        if row["start_h"]==3 and row["end_h"]==4:
            print(row["fluid_threshold"],row["cortex_threshold"],row["registration"],row["grid"],
                  [round(row["um"][name],3) for name in ("cavity","opposite","reference_median","cavity_minus_opposite","cavity_minus_median","greater")],flush=True)

if __name__=="__main__":main()
