"""Audit the rounded-lens prediction by revolving and integrating its outline."""
import csv
import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq, minimize_scalar
import run


def geometry(a, deg):
    theta=math.radians(deg)
    C=a/math.sin(theta)
    c=C*math.cos(theta)
    return theta,C,c


def section(a,angle,u,z):
    t,C,c=geometry(a,angle)
    if z<=u*math.cos(t):
        return a+math.sqrt(max(0.,u*u-z*z))
    return math.sqrt(max(0., (C+u)**2-(z+c)**2))


def volume(a,angle,u):
    t,C,c=geometry(a,angle)
    cut=u*math.cos(t)
    top=C-c+u
    return 2*math.pi*quad(lambda z:section(a,angle,u,z)**2,0,top,points=[cut],
                          epsabs=5e-10,epsrel=1e-12)[0]


def inv(a,angle,v):
    return brentq(lambda u:volume(a,angle,u)-v,0.,(3*v/(4*math.pi))**(1/3),xtol=2e-13)


def extent(a,angle,u,alpha):
    t,C,c=geometry(a,angle)
    top=C-c+u
    def neg(z):
        return -z*math.cos(alpha)-section(a,angle,u,z)*math.sin(alpha)
    cut=u*math.cos(t)
    v=[neg(0.), neg(top),neg(cut)]
    for lo,hi in ((0.,cut),(cut,top)):
        if hi-lo>1e-10:
            v.append(minimize_scalar(neg,bounds=(lo,hi),method="bounded", options={"xatol":1e-13}).fun)
    return -min(v)


def check():
    assert run.sha(run.HERE/"protocol.md")==run.LOCK
    p=json.loads((run.HERE/"results.json").read_text())
    old=json.loads((run.HERE.parent/"2026-12-02-cavity-observability/results.json").read_text())["trajectories"]["200909_e1"]
    assert set(p["scores"])=={"1.5","1.8","2.1"}
    sphere_error=abs(p["scores"]["1.8"][-1]["sphere_excess"]+old["peak_residual"])
    assert sphere_error<1e-10
    with (run.HERE/"sensitivity.csv").open() as f:
        grid=list(csv.DictReader(f))
    assert len(grid)==3*2*3*91
    errs=[]; angular=[]; interp=[]; all_links=[]
    for k,sc in p["scores"].items():
        rr=p["frames"]
        start=rr[0]["pockets"][k][0]
        for name,tr in p["tracking"][k]["registrations"].items():
            for (i,l),(_,r) in zip(tr["path"],tr["path"][1:]):
                ed=tr["edges"][i]["pairs"]
                row=next(s for s in ed if s["i"]==l and s["j"]==r)
                hit=lambda e:e["intersection"]/min(e["prev_vox"],e["next_vox"])>=.30 and e["intersection"]/(e["prev_vox"]+e["next_vox"]-e["intersection"])>=.10
                assert hit(row) and sum(hit(e) and (e["i"]==l or e["j"]==r) for e in ed)==1
                all_links.append((row["overlap_smaller"],row["iou"]))
        for j,end in enumerate(sc,1):
            obs=rr[j]["pockets"][k][0]
            rows=[x for x in grid if x["threshold"]==k and float(x["t_h"])==rr[j]["t_h"]]
            for x in rows:
                a=float(x["seed_radius_um"]);angle=int(x["angle_deg"])
                u0,u=(inv(a,angle,v["volume_um3"]) for v in (start,obs))
                def pred(alpha):
                    return (start["e"]+extent(a,angle,u0,alpha)/rr[0]["R"]
                            -extent(a,angle,u,alpha)/rr[j]["R"]-obs["e"])
                for al,key in [(0.,"axial_excess"),(np.pi/2,"transverse_excess")]:
                    errs.append(abs(pred(al)-float(x[key])))
                if angle==90:
                    assert abs(float(x["axial_excess"])-end["sphere_excess"])<2e-12
            # Unscored radii and intermediate orientations, using the independent geometry.
            for a in (1.505,1.635,1.945,2.357,2.395):
                for angle in run.ANGLES:
                    u0,u=(inv(a,angle,v["volume_um3"]) for v in (start,obs))
                    for alpha in np.deg2rad([0,15,30,45,60,75,90]):
                        v=pred(alpha)
                        lo,hi=end["lens_excess_bounded"]
                        assert lo<=v<=hi
                        interp.append(v)
                        angular.append(abs(extent(a,angle,u,alpha)-run.support(a,angle,alpha)-u))
    assert max(errs)<1e-8 and max(angular)<2e-7
    # Build synthetic measured centroid outcomes independently from a true fixed spherical tip.
    v0,vt,R0,R,e0=2000,9300,41,43,.77
    fixed=e0+(v0*3/(4*np.pi))**(1/3)/R0-(vt*3/(4*np.pi))**(1/3)/R
    for imposed in (0.,.12):
        mk=lambda e,v:dict(e=e,volume_um3=v,outer=1.,inner=0.)
        q,_=run.measure({"R":R0},{"t_h":1,"R":R},mk(e0,v0),mk(fixed-imposed,vt))
        assert abs(q["sphere_excess"]-imposed)<1e-12 and (q["sphere_excess"]>=.1)==(imposed>=.1)
    run.store("verification.json",dict(protocol=run.LOCK,producer=run.sha(run.HERE/"run.py"),
        verifier=run.sha(Path(__file__)),archived_sphere_error_R=sphere_error,grid_rows=len(grid),
        independent_extreme_scores=len(errs),max_independent_excess_error_R=max(errs),
        offgrid_tests=len(interp),max_independent_angular_support_error_um=max(angular),
        minimum_overlap_smaller=min(z[0] for z in all_links),minimum_iou=min(z[1] for z in all_links),
        synthetic_imposed_excess_R=[0,.12],passed=True))

if __name__=="__main__": check()
