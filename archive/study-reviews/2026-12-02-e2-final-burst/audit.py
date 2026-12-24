"""Verify tracking overlaps, within-burst fits and model budgets using independent calculations."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.stats import linregress
import tifffile

from forecast import HERE, LOCK, digest, flux, load, save, start, times, weights
from measure import BURST, FIRST, LAST, RAW, track
from benchmarks.blastocyst_september_screen import enclosed_cavities

def median_pair_slope(x,y):
    a,b=np.triu_indices(len(x),k=1)
    return float(np.median((y[b]-y[a])/(x[b]-x[a])))

def main():
    m=load(HERE/"measurements.json"); r=load(HERE/"results.json"); pred=load(HERE/"forecasts.json")
    assert r["measurements"]==digest(HERE/"measurements.json") and r["protocol"]==m["protocol"]==LOCK
    rows=m["frames"]
    assert len({v["uuid"] for v in rows})==len({v["sha256"] for v in rows})==31
    spacing=np.array(m["spacing_zyx_um"])
    # Independent label segmentation and original full overlap calculation at start, middle and end.
    overlap_checks=0
    initial={}
    for i in (1,16,31):
        row=rows[i-1]
        p=({1:FIRST,31:LAST}.get(i,RAW))/(BURST+f"__t{i:04d}_Channel_1.tif")
        assert digest(p)==row["sha256"]
        with tifffile.TiffFile(p) as tf:
            signal=np.stack([track.preprocess_plane(page.asarray()).astype("float32") for page in tf.pages])
        for key in r["thresholds"]:
            group=row["thresholds"][key]
            cavities,_=enclosed_cavities(signal,float(key),spacing.prod())
            np.testing.assert_allclose(np.asarray(cavities)/1000,group["all_volumes_pL"],rtol=0,atol=1e-9)
            labels=track.ranked_components(signal,float(key),spacing.prod())
            if i==1:
                initial[key]=labels
                continue
            for frame in ("tissue","camera"):
                entry=group["from_first_"+frame]
                ref=rows[0]["thresholds"][key]["from_first_"+frame]["ids"]
                shift=np.array(entry["shift_voxels"])
                pairs=track.matching(initial[key],labels,shift,spacing)["pairs"]
                dest={v["i"]:v for v in pairs if v["unique"]}
                assert [dest.get(n,{}).get("j") for n in ref]==entry["ids"]
                for old,new,saved in zip(ref,entry["ids"],entry["links"]):
                    if new:
                        assert saved["intersection"]==dest[old]["intersection"]
                        overlap_checks+=1
    err=0.
    for name,arm in pred["arms"].items():
        if name=="straight_line": continue
        k,b=arm["k"],arm["b"]
        def rhs(t,v):
            sa,sb,q=flux(v)
            return [sa-k*q,b*sb+k*q]
        sol=solve_ivp(rhs,(0.,5.),start,t_eval=times,method="DOP853",rtol=1e-12,atol=1e-13)
        assert sol.success
        err=max(err,float(np.max(abs(sol.y.T-arm["volumes"]))))
    assert err<1e-7
    checks=0; max_slope_error=0.
    for key,group in r["thresholds"].items():
        if "windows" not in group: continue
        v=np.array([row["thresholds"][key]["adjacent_tissue"]["volumes"] for row in rows])
        for window,(i,j) in {"five_minutes":(0,30),"first_half":(0,15),"second_half":(15,30)}.items():
            sl=slice(i,j+1); x=times[sl]; a,b=v[sl].T
            f=np.array([flux(pair) for pair in v[sl]])
            integ=np.vstack((np.zeros(3),np.cumsum(.5*np.diff(x)[:,None]*(f[1:]+f[:-1]),axis=0)))
            sa,sb,q=integ.T
            for label,lx,ly in (("net_A",x,a),("net_B",x,b),("net_total",x,a+b),
                ("k_transfer",q,sa-a),("b_supply",sb,a+b-sa),
                ("transfer_pL_min",x,sa-a),("B_supply_pL_min",x,a+b-sa)):
                for method,val in (("ols",linregress(lx,ly).slope),("theil_sen",median_pair_slope(lx,ly))):
                    max_slope_error=max(max_slope_error,abs(val-group["windows"][window][method][label]))
                    checks+=1
        if key=="1.8":
            for name,arm in pred["arms"].items():
                diff=v[1:-1]-np.array(arm["volumes"])[1:-1]
                s=r["interior_scores"][name]
                np.testing.assert_allclose(np.abs(diff).sum(axis=0)/29,s["mae_A_B_pL"])
                np.testing.assert_allclose(np.linalg.norm(diff/weights)/np.sqrt(58),s["scaled_rmse"])
    assert max_slope_error<1e-8
    save(HERE/"audit.json",dict(results=digest(HERE/"results.json"),measurements=r["measurements"],
         distinct_acquisitions=31,original_overlap_links_verified=overlap_checks,all_pocket_counts_verified_frames=[1,16,31],
         solver_difference_pL=err,slope_checks=checks,max_slope_difference=max_slope_error))

if __name__=="__main__":
    main()
