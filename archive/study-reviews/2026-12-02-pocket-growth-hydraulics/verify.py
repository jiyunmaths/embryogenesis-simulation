"""Recount the links and cross-check the nominal hydraulics in physical minutes."""
import json
import numpy as np
from scipy.integrate import solve_ivp, simpson
from scipy.optimize import brentq
import tifffile

from shared import HERE, LOCK, OUT, digest, save, verify_lock
from growth import STAGE, original

def verify_images(data):
    verified = 0
    voxel_checks = []
    for name, embryo in data["embryos"].items():
        for key, group in embryo["results"].items():
            for run in group.values():
                for edge in run["links"]["edges"] + run["links"]["gap_checks"]:
                    eligible = []
                    for p in edge["pairs"]:
                        c=p["intersection"]; v=p["prev_vox"]; w=p["next_vox"]
                        if 10*c >= 3*min(v,w) and 10*c >= v+w-c:
                            eligible.append((p["i"],p["j"]))
                    for p in edge["pairs"]:
                        s=(p["i"],p["j"])
                        assert p["qualifies"]==(s in eligible)
                        assert p["unique"]==(s in eligible and sum(i==s[0] or j==s[1] for i,j in eligible)==1)
                        verified+=1
                for segment in ("forward","peak_segment","bridged"):
                    path=run[segment]
                    for a,b in zip(path,path[1:]):
                        i,j=a["frame"],b["frame"]
                        edge=next(e for e in run["links"]["edges"]+run["links"]["gap_checks"] if (e["before"],e["after"])==(i,j))
                        assert any(p["unique"] and (p["i"],p["j"])==(a["rank"],b["rank"]) for p in edge["pairs"])
                    for frame in path:
                        row=embryo["frames"][frame["frame"]]
                        first=embryo["frames"][path[0]["frame"]]
                        def frac(r,rank):
                            volume=r["pockets"][key][rank-1]["volume_pL"]*1000
                            return (volume/(4*np.pi*r["radius"]**3/3))**(1/3)
                        residual=frame["observed"]-abs(path[0]["observed"]+frac(first,path[0]["rank"])-frac(row,frame["rank"]))
                        assert abs(frame["residual"]-residual)<1e-12
        # Pixel-level independent intersection at each scored interval in the primary window.
        start,stop=embryo["window"]
        previous=None
        for i in range(start,stop+1):
            row=embryo["frames"][i]
            folder=STAGE/"evaluation_raw/november_lightsheet"/name
            with tifffile.TiffFile(folder/(row["burst"]+"__t0001_Channel_1.tif")) as tf:
                signal=np.stack([original.preprocess_plane(page.asarray()).astype("float32") for page in tf.pages])
            import xml.etree.ElementTree as ET
            pix=ET.parse(folder/(row["burst"]+"__companion.ome")).find(".//{*}Pixels")
            spacing=np.array([float(pix.get("PhysicalSize"+k)) for k in "ZYX"])*[1,original.BLOCK,original.BLOCK]
            lab=original.ranked_components(signal,1.8,spacing.prod())
            if previous is not None:
                edge=embryo["results"]["1.8"]["tissue"]["links"]["edges"][i-1]
                shift=np.rint((np.array(row["tissue_center_um"])-embryo["frames"][i-1]["tissue_center_um"])/spacing)
                assert np.array_equal(shift,edge["shift_voxels"])
                dims=np.array(lab.shape)
                for pair in edge["pairs"]:
                    indices=np.argwhere(previous==pair["i"])+shift.astype(int)
                    inside=indices[(np.all((indices>=0)&(indices<dims),axis=1))]
                    counted=np.count_nonzero(lab[tuple(inside.T)]==pair["j"])
                    assert counted==pair["intersection"]
                    voxel_checks.append([name,i-1,pair["i"],pair["j"],int(counted)])
            previous=lab
    return dict(pair_decisions=verified, primary_intersections=voxel_checks)


def verify_water(h):
    y0=np.array(h["measurements"]["1.8"][0])
    times=np.array(h["time_min"])
    clock=h["clock_min"]["stage5"]
    vstar=4*np.pi/3
    dense_times=np.linspace(0,60,1201)
    traces={}
    max_vol=max_t=max_budget=0.
    nominal=[r for r in h["simulations"] if r["geometry"]=="image_50nm" and r["clock"]=="stage5"]
    g=nominal[0]["conductance"]
    for r in nominal:
        pump,tension=np.array(h["arms"][r["arm"]])
        def rates(v):
            u=v/vstar
            p=2*tension*(u-.01)/(u**(1/3)*(u+.10))
            src=.015*pump*4*np.pi*u**(2/3)/(1+(.01/(u-.01))**2)
            return g*(p[0]-p[1]),src
        def rhs(t,v):
            flow,src=rates(v)
            return (src+[-flow,flow])/clock
        sol=solve_ivp(rhs,(0.,60.),y0,method="DOP853",rtol=1e-11,atol=1e-13,dense_output=True,max_step=1.)
        assert sol.success
        vals=sol.sol(dense_times).T
        max_vol=max(max_vol,float(np.max(np.abs(sol.sol(times).T-r["values"]))))
        diffs=vals[:,1]-vals[:,0]
        crosses=[brentq(lambda t: np.diff(sol.sol(t))[0],dense_times[i],dense_times[i+1])
                 for i in np.flatnonzero(np.signbit(diffs[1:])!=np.signbit(diffs[:-1]))]
        assert len(crosses)==len(r["crossings_min"])
        if crosses: max_t=max(max_t,float(np.max(np.abs(np.subtract(crosses,r["crossings_min"])))))
        rate=np.array([rates(v)[1] for v in vals])/clock
        added=simpson(rate,x=dense_times,axis=0)
        max_budget=max(max_budget,float(np.max(np.abs(added-r["pumped_pL"]))))
        assert abs(sum(added)-(sum(vals[-1])-sum(y0)))<1e-7
        if r["arm"] in ("uniform","pump_B_16","pump_B_8"):
            traces[r["arm"]]=vals[::10].tolist()
    assert max_vol<1e-5 and max_t<1e-5 and max_budget<1e-5
    # Equal baseline pumping gives the largest total surface area at equal volumes (fixed total).
    max_total={k:float((sum(y0)**(1/3) + 60/c * .015*4*np.pi*2**(1/3)/(3*vstar**(2/3)))**3)
               for k,c in h["clock_min"].items()}
    # Positive pressure above the invariant floor bounds the maximum A outflow under any B pumping.
    ucrit=(.24+np.sqrt(.24**2+4*.1*.01))/2
    peak_pressure=2*(ucrit-.01)/(np.cbrt(ucrit)*(ucrit+.1))
    min_A=float(y0[0]-60/clock*g*peak_pressure)
    assert all(sum(r["values"][-1])<=max_total[r["clock"]]+1e-8 for r in h["simulations"]
               if r["arm"]=="uniform" or r["arm"].startswith("tension"))
    assert min_A>h["high"][-1][0] and max_total["stage5"]<sum(h["low"][-1])
    return dict(nominal_arms=len(nominal), independent_vol_diff=max_vol, independent_event_diff=max_t,
                independent_source_integral_diff=max_budget, uniform_total_upper_pL=max_total,
                minimum_observed_total_pL=sum(h["low"][-1]), nominal_A_lower_pL=min_A,
                max_A_observed_pL=h["high"][-1][0], plot_time=dense_times[::10].tolist(), plot_volumes=traces)


def main():
    verify_lock()
    inputs={k:json.loads((OUT/(k+".json")).read_text()) for k in ("growth","hydraulics")}
    for k,d in inputs.items():
        assert d["protocol_sha256"]==LOCK and d["producer"]==digest(HERE/(k+".py"))
    save("audit.json", dict(protocol_sha256=LOCK, producer=digest(HERE/"verify.py"),
                            hashes={k:digest(OUT/(k+".json")) for k in inputs},
                            images=verify_images(inputs["growth"]),water=verify_water(inputs["hydraulics"])))

if __name__=="__main__":
    main()
