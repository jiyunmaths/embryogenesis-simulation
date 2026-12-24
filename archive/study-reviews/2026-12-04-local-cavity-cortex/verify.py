"""Independent trilinear surface intersections and analytic synthetic checks."""
import json
from itertools import product

import numpy as np

from measure import H, E, LOCK, crossings, load, sha, shell, store


def interp(arr,x):
    # Physical ray coordinates are divided by voxel spacing before this call.
    n=np.floor(x).astype(int); f=x-n
    v=np.zeros(x.shape[:-1])
    for k in product(range(2),repeat=3):
        j=n+k
        good=np.all((j>=0)&(j<np.array(arr.shape)),axis=-1)
        u=j[good]
        v[good]+=np.prod(np.where(k,f[good],1-f[good]),axis=-1)*arr[tuple(u.T)]
    return v


def independent(mask,sp,c,ax,off,R):
    t=np.arange(0,2*R+.2,.2)
    origin=c+off
    vals=interp(mask,(origin[:,None,:]+t[None,:,None]*ax)/sp)
    ok=vals>=.5
    assert ok.any(axis=1).all() and not ok[:,-1].any()
    idx=len(t)-1-ok[:,::-1].argmax(axis=1)
    lo=t[idx];hi=lo+.2
    for _ in range(36):
        mid=(lo+hi)/2
        high=interp(mask,(origin+mid[:,None]*ax)/sp)>=.5
        lo=np.where(high,mid,lo);hi=np.where(high,hi,mid)
    return (lo+hi)/2


def synthetic():
    # Off-centre spherical fluid and envelope, outward-facing spherical caps.
    # Co-translate centers in the second configuration; shrink only the fluid in the third.
    sp=np.repeat(.25,3); ctr=np.array([13.,13.,5.]);ax=np.array([0.,0.,1.])
    xyz=np.indices((105,105,145)).transpose(1,2,3,0)*sp
    off=np.array([[0.,0.,0.],[0.,1.,0.],[.75,-1.25,0.],[-1.,1.5,0.]])
    rows=[]
    for name,translation,rf in [("initial",0.,5.),("stationary",0.,5.),
                                ("co_translation",-1.,5.),("widening",-1.,3.5)]:
        c=ctr+np.array([0.,0.,12.+translation])
        dist2=np.sum((xyz-c)**2,axis=-1)
        m1=(dist2<=rf**2).astype("f");m2=(dist2<=9.**2).astype("f")
        f,cx=crossings((m1,m2),sp,ctr,ax,off,20.,.1)
        rho=np.linalg.norm(off,axis=1)
        f_true=12+translation+np.sqrt(rf**2-rho**2)
        c_true=12+translation+np.sqrt(9**2-rho**2)
        gap_error=float(np.max(abs((cx-f)-(c_true-f_true))))
        assert gap_error<=.25 and np.max(abs(f-f_true))<=.25 and np.max(abs(cx-c_true))<=.25
        rows.append(dict(name=name,gap=float(np.median(cx-f)),analytic_gap=float(np.median(c_true-f_true)),max_gap_error_um=gap_error))
    assert abs(rows[0]["gap"]-rows[1]["gap"])<1e-10 and abs(rows[0]["gap"]-rows[2]["gap"])<1e-10
    assert rows[3]["gap"]-rows[0]["gap"]>1.4
    return rows


def main():
    J=json.loads((H/"results.json").read_text())
    assert LOCK==sha(H/"protocol.md")==J["protocol_sha256"] and sha(H/"measure.py")==J["producer_sha256"]
    cases=synthetic()
    ff,labs,pics=load()
    q=.99; out=[]; errors=[]
    for i,(frame,im) in enumerate(zip(ff,pics)):
        mask=labs["1.8"][i]==1
        sp=np.array(frame["spacing_zyx_um"]); c=np.array(frame["tissue_center_um"])
        pts=np.column_stack(np.nonzero(mask))*sp-c
        ax=pts.mean(axis=0);ax/=np.linalg.norm(ax)
        z=pts@ax;b=float(np.quantile(z,q));u=pts[z>=b];off=u-(u@ax)[:,None]*ax
        env,ok=shell(im,2.)
        assert ok
        cx=independent(env,sp,c,ax,off,frame["R"])
        fl=independent(mask,sp,c,ax,off,frame["R"])
        sample=dict(time_h=frame["t_h"],outer_cortex_um=float(np.median(cx)),outer_cavity_surface_um=float(np.median(fl)),
                    surface_gap_um=float(np.median(cx-fl)),percentile_gap_um=float(np.median(cx)-b))
        old=next(r for r in J["measurements"] if r["axis"]=="current" and r["cap_q"]==q and r["fluid_threshold"]==1.8 and r["cortex_threshold"]==2. and r["time_h"]==frame["t_h"])
        errors.extend([abs(sample["percentile_gap_um"]-old["gap_um"]),abs(sample["surface_gap_um"]-old["surface_gap_um"])])
        out.append(sample)
    assert max(errors)<.01
    end=next(r for r in J["intervals"] if r["start"]==3 and r["end"]==4 and r["fluid_threshold"]==1.8 and r["cortex_threshold"]==2 and r["axis"]=="current" and r["cap_q"]==q)
    e=json.loads((E/"results.json").read_text())
    previous=next(x["edge_inward"] for x in e["scores"] if x["time_h"]==4 and x["threshold"]==1.8 and x["axis"]=="current_radial" and x["q"]==q and x["method"]=="original_full_radius")
    assert abs(previous-end["cavity_inward_R"])<1e-12
    sub=max(abs(x) for d in J["half_step_differences_um"] for x in d.values())
    store("verification.json",dict(passed=True,protocol_sha256=LOCK,results_sha256=sha(H/"results.json"),
        verifier_sha256=sha(H/"verify.py"),primary_exact_crossings=out,max_primary_gap_difference_um=max(errors),
        max_half_step_change_um=sub,previous_edge_shift_error_R=abs(previous-end["cavity_inward_R"]),synthetic=cases))

if __name__=="__main__": main()
