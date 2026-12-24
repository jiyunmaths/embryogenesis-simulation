"""Challenge the frozen restoration predictor with dynamically prepared, distant states."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from benchmarks.stage_response import fresh_cutoff_swap as prior
from benchmarks.stage_response.fresh_reverse_pulse_score import classify

parent, p, read = prior.parent, prior.p, prior.read
model, feedback = parent.model, prior.fresh.feedback
NAME = "2026-11-25-distant-state-recovery"
LAUNCH = p.ROOT / "archive/study-launches" / NAME
REVIEW = p.ROOT / "archive/study-reviews" / NAME
OUT = parent.OUT.parent / "distant-state-recovery-v1"
PIN = LAUNCH / "registration.json"
FORECAST = LAUNCH / "predictions.json"
PROTOCOL = p.ROOT / "docs/distant_state_recovery_protocol.md"
PANELS = ("fine", "fine_rk45", "coarse")
ROUTES = ("sham", "GATA6", "NANOG", "receptor", "ERK", "opposed_G_N")
ARMS = [(0, 0.)] + [(route, delta) for route in range(1,6) for delta in (-.08,-.03,.03,.08)]
FAR = .10
AGE = 600


def hashes(paths):
    return {str(path):p.digest(path) for path in paths}


def register():
    parent.check(prior.PIN)
    parent.check(parent.FORECAST)
    files = [Path(__file__), PROTOCOL, prior.PIN, parent.FORECAST, prior.THRESHOLD,
             parent.OUT/"run.json", parent.OUT/"focal_0.npz", parent.OUT/"focal_1.npz",
             parent.OUT/"training.npz", Path(parent.__file__), Path(model.__file__), Path(model.nf.__file__),
             Path(feedback.__file__), Path(classify.__code__.co_filename), prior.design_path("fine")]
    p.write_json(PIN, dict(utc=datetime.now(timezone.utc).isoformat(), hashes=hashes(files),
                           far=FAR, age=AGE, routes=ROUTES, arms=ARMS))


def seeds(panel):
    fine = prior.source("fine")
    chosen = [(h,min(fine["cell"][fine["history"]==h])) for h in np.unique(fine["history"])]
    src = prior.source("coarse") if panel=="coarse" else fine
    lookup = dict(zip(zip(src["history"],src["cell"],strict=True), src["index"], strict=True))
    idx = np.array([lookup[key] for key in chosen if key in lookup])
    with np.load(parent.OUT/f"focal_{int(panel=='coarse')}.npz") as z:
        return {k:z[k][idx] for k in ("history","cell","x","anchor","ligand")} | {"index":idx}


def prep_rates(x, f, anchor, scales, independent):
    g,n,r,e = x.T
    mg,mn,mr,me = scales.T
    if independent:
        # Parameter-level construction, including the matched G-independent drive.
        par = dict(p.P, vsg1=mg*p.P["vsg1"], vsg2=mg*.25*p.P["vsg2"],
                   vsn1=mn*p.P["vsn1"], vsn2=mn*p.P["vsn2"],
                   vsfr1=mr*p.P["vsfr1"], vsfr2=mr*p.P["vsfr2"], va=me*p.P["va"])
        pg,dg,pn,dn,pr,dr,de = model.nf.cell_terms(par,g,n,r,e,f)
        pg += mg*.75*p.P["vsg2"]*anchor*feedback.permissive(n)
    else:
        pg,dg,pn,dn,pr,dr,de = model.nf.cell_terms(p.P,g,n,r,e,f)
        pg = mg*(pg+.75*p.P["vsg2"]*(anchor-feedback.activation(g))*feedback.permissive(n))
        pn,pr = mn*pn,mr*pr
        activation = p.P["va"]*r*f/(f+p.P["Kd"])*(1-e)/(p.P["Ka"]+1-e)
        de = de+(me-1)*activation
    return np.column_stack((pg-dg,pn-dn,pr-dr,de))


def distances(features, train):
    result = []
    for n in (4,5):
        scale = np.ptp(train[:,:n],axis=0)
        assert (scale>0).all()
        tree = cKDTree(train[:,:n]/scale)
        result.append(tree.query(features[:,:n]/scale)[0])
    return result


def prepare_panel(panel):
    base = seeds(panel)
    calibration = read(prior.THRESHOLD)
    clamps = np.array([calibration["native_highest_switch"],calibration["threshold"],
                       calibration["native_lowest_retainer"]])
    i, j, arm = np.indices((len(base["x"]),len(clamps),len(ARMS))).reshape(3,-1)
    route, delta = np.array(ARMS).T
    route, delta = route[arm].astype(int), delta[arm]
    scale = np.ones((len(i),4))
    for k in range(4):
        scale[route==k+1,k] += delta[route==k+1]
    scale[route==5,0] += delta[route==5]
    scale[route==5,1] -= delta[route==5]
    ligand, anchor = clamps[j], base["anchor"][i]
    x = base["x"][i]
    sham = route==0
    np.testing.assert_allclose(prep_rates(x[sham],ligand[sham],anchor[sham],scale[sham],False),
                       feedback.rates(x[sham],ligand[sham],.25,anchor[sham]),atol=1e-14)
    np.testing.assert_allclose(prep_rates(x,ligand,anchor,scale,False),
                               prep_rates(x,ligand,anchor,scale,True),atol=1e-14)
    independent = panel=="fine_rk45"
    method = "RK45" if independent else "DOP853"
    ready, starts, pred_drift = [],[],[]
    for begin in range(0,len(i),512):
        sl = slice(begin,begin+512)
        def rhs(t,y):
            return prep_rates(y,ligand[sl],anchor[sl],scale[sl],independent)
        window = model.solve(x[sl],rhs,method,np.r_[0,np.arange(AGE-24,AGE+1)]/p.CLOCK)[1:]
        assert window[...,3].max() <= 1+1e-8
        drift = np.max(abs(rhs(0,window[-1])/p.BOUNDS),axis=1)
        ready.append(classify(parent.restoration.labels(window),drift))
        starts.append(window[-1])
        pred_drift.append(drift)
    start,ready = np.concatenate(starts),np.concatenate(ready)
    features = np.column_stack((start,ligand))
    with np.load(parent.OUT/"training.npz") as z:
        d4,d5 = distances(features,z["x"])
    assert read(parent.FORECAST)["selected"]==15
    joint = parent.predict(features,15,True)
    cutoff = np.where(ligand<=clamps[1],0,2)
    primary = (j==1)&~sham&(ready==2)&(d4>=FAR)
    p.save(OUT/f"forecast_{panel}.npz",history=base["history"][i],cell=base["cell"][i],
           level=j,arm=arm,route=route,delta=delta,x=start,ligand=ligand,
           d4=d4,d5=d5,ready=ready,prep_drift=np.concatenate(pred_drift),
           joint=joint,cutoff=cutoff,primary=primary)
    return dict(rows=len(i),primary=int(primary.sum()),histories=len(np.unique(base["history"])),
                primary_histories=len(np.unique(base["history"][i][primary])))


def prepare():
    parent.check(PIN)
    if FORECAST.exists():
        raise FileExistsError("The prediction archive is already sealed")
    OUT.mkdir(parents=True,exist_ok=True)
    token = OUT/"registration.sha256"
    if token.exists() and token.read_text().strip()!=p.digest(PIN):
        raise ValueError("Output directory belongs to another registration")
    token.write_text(p.digest(PIN)+"\n")
    with ProcessPoolExecutor(max_workers=3) as workers:
        counts = dict(zip(PANELS,workers.map(prepare_panel,PANELS),strict=True))
    files = [PIN,*[OUT/f"forecast_{panel}.npz" for panel in PANELS]]
    p.write_json(FORECAST,dict(utc=datetime.now(timezone.utc).isoformat(),counts=counts,hashes=hashes(files)))
    print(counts,flush=True)


def evaluate_panel(panel):
    with np.load(OUT/f"forecast_{panel}.npz") as z:
        x,ligand = z["x"],z["ligand"]
    base = seeds(panel)
    size = len(x)
    x = np.concatenate((x,base["x"]))
    ligand = np.r_[ligand,base["ligand"]]
    method = "RK45" if panel=="fine_rk45" else "DOP853"
    markers, ends, drifts = [],[],[]
    for begin in range(0,len(x),512):
        sl = slice(begin,begin+512)
        def rhs(y):
            if panel=="fine_rk45":
                return feedback.independent_rates(y,ligand[sl],1.,0.)
            return model.target_rhs(y,ligand[sl])
        marker,end,drift = parent.final_window(x[sl],rhs,method)
        markers.append(marker)
        ends.append(end)
        drifts.append(drift)
    marker,end,drift = map(np.concatenate,(markers,ends,drifts))
    with np.load(parent.OUT/f"focal_{int(panel=='coarse')}.npz") as old:
        np.testing.assert_array_equal(marker[size:],old["classes"][0,base["index"]])
        error = float(np.max(abs(end[size:]-old["endpoint"][0,base["index"]])/p.BOUNDS))
    if error>=1e-5 or not np.isfinite(drift).all():
        raise ValueError(f"Invalid numerical control in {panel}")
    p.save(OUT/f"outcomes_{panel}.npz",marker=marker[:size],endpoint=end[:size],drift=drift[:size],
           control_error=error,control_class=marker[size:])
    return dict(cases=size,controls=len(base["history"]),control_error=error)


def evaluate():
    parent.check(PIN)
    parent.check(FORECAST)
    if (OUT/"run.json").exists():
        raise FileExistsError("A complete evaluation already exists")
    with ProcessPoolExecutor(max_workers=3) as workers:
        controls = dict(zip(PANELS,workers.map(evaluate_panel,PANELS),strict=True))
    p.write_json(OUT/"run.json",dict(utc=datetime.now(timezone.utc).isoformat(),forecast=p.digest(FORECAST),
                 controls=controls,hashes=hashes([OUT/f"outcomes_{panel}.npz" for panel in PANELS])))
    print(controls,flush=True)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase",choices=("register","prepare","evaluate"))
    {"register":register,"prepare":prepare,"evaluate":evaluate}[parser.parse_args().phase]()
