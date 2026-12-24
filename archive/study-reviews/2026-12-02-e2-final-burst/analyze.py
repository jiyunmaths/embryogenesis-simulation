"""Apply the frozen rate and interpolation comparisons to the final e2 acquisition."""
import numpy as np
from scipy.integrate import cumulative_trapezoid
from scipy.stats import theilslopes

from forecast import HERE, LOCK, digest, flux, load, save, times, weights

WINDOWS={"five_minutes":(0,30),"first_half":(0,15),"second_half":(15,30),
         **{f"minute_{n+1}":(6*n,6*n+6) for n in range(5)}}

def slope(x,y,method):
    if method=="ols":
        x0=x-x.mean()
        return float((x0@(y-y.mean()))/(x0@x0))
    if method=="endpoints":
        return float((y[-1]-y[0])/(x[-1]-x[0]))
    return float(theilslopes(y,x).slope)

def window(t,v,mult):
    rates=np.array([flux(row) for row in v])
    rates[:,0]*=mult
    fa,fb,fq=cumulative_trapezoid(rates,x=t,axis=0,initial=0).T
    a,b=v.T
    out={}
    for method in ("ols","theil_sen","endpoints"):
        def fit(x,y):
            return slope(x,y,method)
        out[method]=dict(net_A=fit(t,a),net_B=fit(t,b),net_total=fit(t,a+b),
            k_transfer=fit(fq,fa-a),b_supply=fit(fb,a+b-fa),
            transfer_pL_min=fit(t,fa-a),B_supply_pL_min=fit(t,a+b-fa))
    return out

def main():
    pred=load(HERE/"forecasts.json"); measured=load(HERE/"measurements.json")
    assert measured["protocol"]==pred["protocol"]==LOCK
    assert digest(HERE/"forecasts.json")==measured["forecast"]==(HERE/"forecasts.sha256").read_text().strip()
    rows=measured["frames"]; assert len(rows)==31
    np.testing.assert_allclose([r["minute"] for r in rows],times+60)
    groups={}; accuracy={}
    for cutoff in measured["thresholds"]:
        key=str(cutoff)
        tags=("adjacent_tissue","adjacent_camera","from_first_tissue","from_first_camera")
        volumes={tag:np.array([r["thresholds"][key][tag]["volumes"] for r in rows],dtype=float) for tag in tags}
        v=volumes["adjacent_tissue"]
        qual={tag:np.isfinite(x).sum(axis=0).tolist() for tag,x in volumes.items()}
        agree={tag:bool(np.array_equal(v,x,equal_nan=True)) for tag,x in volumes.items()}
        result=dict(complete_frames_by_pocket=qual,agrees_with_primary_tracking=agree)
        if np.isfinite(v).all():
            result["windows"]={name:window(times[i:j+1],v[i:j+1],1.) for name,(i,j) in WINDOWS.items()}
            result["A_source_sensitivity"]={str(m):{name:window(times[i:j+1],v[i:j+1],m)
                for name,(i,j) in list(WINDOWS.items())[:3]} for m in (0,2)}
            delta=np.diff(v,axis=0)
            result["ten_second_up_down_flat"]={k:[int((d>0).sum()),int((d<0).sum()),int((d==0).sum())]
                for k,d in zip(("A","B","total"),[delta[:,0],delta[:,1],delta.sum(axis=1)])}
            if cutoff==1.8:
                for name,r in pred["arms"].items():
                    err=np.array(r["volumes"])[1:-1]-v[1:-1]
                    accuracy[name]=dict(mae_A_B_pL=np.mean(abs(err),axis=0).tolist(),
                        scaled_rmse=float(np.sqrt(np.mean((err/weights)**2))))
        groups[key]=result
    trends={}
    for param in ("k_transfer","b_supply","transfer_pL_min","B_supply_pL_min"):
        change={key:{m:g["windows"]["second_half"][m][param]-g["windows"]["first_half"][m][param]
                     for m in ("ols","theil_sen")} for key,g in groups.items() if "windows" in g}
        deltas=np.array([d for g in change.values() for d in g.values()])
        direction="unresolved"
        if len(change)==len(groups):
            if np.all(deltas<0): direction="fall"
            if np.all(deltas>0): direction="rise"
        trends[param]=dict(half_differences=change,consistent_direction=direction)
    save(HERE/"results.json",dict(protocol=LOCK,forecast=measured["forecast"],
         measurements=digest(HERE/"measurements.json"),producer=digest(HERE/"analyze.py"),
         thresholds=groups,interior_scores=accuracy,half_changes=trends))

if __name__=="__main__":
    main()
