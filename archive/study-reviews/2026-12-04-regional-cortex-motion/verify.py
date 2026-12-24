"""Check atlas symmetry, signs and synthetic surface controls; rescore the saved data."""
import csv
import json
import statistics as st
import numpy as np
from run import HERE,PRE,LOCK,atlas,library,unit,digest,dump


def synthetic():
    lib=library()
    sp=np.full(3,.5);c0=np.full(3,23.);R=17.
    ix=np.indices((101,101,101)).transpose(1,2,3,0)*sp
    pole=unit(np.array([.31,.61,.72]))
    h=unit(np.cross(pole,[0,0,1.]));v=np.cross(pole,h)
    offsets=np.array([np.zeros(3),.75*h,-.75*h,.75*v,-.75*v])
    rotations=atlas(pole)
    data={}
    for name,shift,r,depth in [("start",0.,R,0.),("static",0.,R,0.),("translate",1.,R,0.),
                                ("shrink",0.,R-2,0.),("indent",0.,R,4.5)]:
        c=c0+shift*np.array([1.,-1.,1.5]); xyz=ix-c
        t=np.linalg.norm(xyz,axis=-1)
        u=(xyz@pole)/np.maximum(t,1e-15)
        boundary=r-depth*np.exp(-(1-u)/.026)
        mask=(t<=boundary).astype("f")
        z=[]
        for A in rotations.values():
            d=A@pole;off=offsets@A.T
            crossing=lib.crossings((mask,),sp,c,d,off,R,.08)[0]
            assert np.isfinite(crossing).all()
            z.append(float(np.median(crossing)))
        data[name]=np.array(z)
    output={}
    for k in ("static","translate","shrink","indent"):
        delta=data["start"]-data[k]
        output[k]=dict(cavity=delta[0],opposite=delta[1],reference_median=float(np.median(delta[2:])),
                       maximum_absolute=float(np.max(np.abs(delta))),more_inward=int(np.sum(delta[2:]>delta[0]+1.e-10)))
        if k in ("static","translate"): assert max(abs(delta))<1.e-6
        elif k=="shrink": assert max(abs(delta-2.))<.5
        else: assert 4.<delta[0]<5. and abs(delta[1])<.2 and np.max(delta[2:])<delta[0]
    return output


def main():
    j=json.loads((HERE/"results.json").read_text());assert j["protocol_sha256"]==LOCK
    assert j["producer_sha256"]==digest(HERE/"run.py") and j["regions_sha256"]==digest(HERE/"regions.csv")
    with (HERE/"regions.csv").open() as f: rows=list(csv.DictReader(f))
    def key(r):
        return float(r["fluid_threshold"]),float(r["cortex_threshold"]),r["registration"],r["grid"]
    m={}
    for r in rows: m.setdefault(key(r),{}).setdefault(float(r["t_h"]),{})[int(r["region"])]=r
    assert len(j["excluded"])==2 and all(r["cortex_threshold"]==1.75 for r in j["excluded"])
    max_error=0.
    for config,frames in m.items():
        for time,locations in frames.items():
            assert len(locations)==98
            dirs=np.array([[float(locations[n][f"dir_{axis}"]) for axis in "zyx"] for n in range(98)])
            np.testing.assert_allclose(dirs[::2],-dirs[1::2],atol=1e-12)
            np.testing.assert_allclose(np.linalg.norm(dirs,axis=1),1.,atol=1e-12)
            assert max(np.abs(dirs[2:]@dirs[0]))<np.cos(np.deg2rad(20))
        for target in [r for r in j["intervals"] if config==key(r)]:
            a,b=[frames[target[k]] for k in ("start_h","end_h")]
            for unit_name in ("R","um"):
                x=[float(a[n]["rho_"+unit_name])-float(b[n]["rho_"+unit_name]) for n in range(98)]
                s=target[unit_name]
                vals={"cavity":x[0],"opposite":x[1],"reference_median":st.median(x[2:]),
                      "greater":sum(v>x[0]+1.e-10 for v in x[2:]),"ref_min":min(x[2:]),"ref_max":max(x[2:])}
                max_error=max(max_error,*[abs(v-s[k]) for k,v in vals.items()])
    assert max_error<1.e-12
    fine=max(abs(x["coarse_fine_um"]) for x in j["half_step_checks"]);assert fine<.05
    prev=json.loads((PRE/"results.json").read_text())
    old=next(r for r in prev["intervals"] if r["axis"]=="current" and r["fluid_threshold"]==1.8 and r["cortex_threshold"]==2. and r["cap_q"]==.99 and r["start"]==3 and r["end"]==4)
    res=next(r for r in j["intervals"] if key(r)==(1.8,2.,"follow","primary") and r["start_h"]==3 and r["end_h"]==4)
    before=abs(old["cortex_inward_um"]-res["um"]["cavity"]);assert before<1e-8
    dump("verification.json",dict(passed=True,readout_rows=len(rows),qualified_configs=len(m),
        independently_rescored_intervals=len(j["intervals"]),max_rescore_error=max_error,previous_site_error_um=before,
        max_half_step_difference_um=fine,synthetic=synthetic(),results_sha256=digest(HERE/"results.json"),verify_sha256=digest(HERE/"verify.py")))


if __name__=="__main__": main()
