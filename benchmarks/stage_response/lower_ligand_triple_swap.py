"""Triple versus complete donor-state transfers in the 56 double-transfer recovery pairs."""
import argparse
import csv
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

from benchmarks.stage_response import lower_ligand_double_swap as double
from benchmarks.stage_response.lower_ligand_double_swap_score import load_npz
from benchmarks.stage_response.lower_ligand_component_swap_score import NAMES, frequency

parent, circuit, p = double.single.parent, double.circuit, double.p
PANELS = double.PANELS
ARMS = ("G_N", "G_R", "G_N_R", "G_N_R_ERK")
STUDY = "2026-11-26-lower-ligand-triple-swap"
LAUNCH = p.ROOT / "archive/study-launches" / STUDY
REVIEW = p.ROOT / "archive/study-reviews" / STUDY
OUT = double.OUT.parent / "lower-ligand-triple-swap-v1"
PIN = LAUNCH / "registration.json"
IDS = ("pair", "recipient_history", "recipient_cell", "donor_history", "donor_cell")


def design(panel):
    return LAUNCH / f"design_{panel}.npz"


def make_design(panel, selected_ids):
    old = load_npz(double.design(panel))
    source = load_npz(double.single.path(panel))
    lookup = {tuple(values): i for i,values in enumerate(zip(*(old[k] for k in IDS),strict=True))}
    rows = np.array([lookup[key] for key in selected_ids])
    native_rows = old["single_rows"][0,rows]
    recipients, donors = source["recipient"][native_rows], source["donor"][native_rows]
    for idx,prefix in [(recipients,"recipient"),(donors,"donor")]:
        np.testing.assert_array_equal(source["histories"][idx],old[prefix+"_history"][rows])
        np.testing.assert_array_equal(source["cells"][idx],old[prefix+"_cell"][rows])
    recipient_x, donor_x = source["native_x"][recipients], source["native_x"][donors]
    assert (source["origin"][recipients]==0).all() and (source["origin"][donors]==2).all()
    complete = (source["arm"]==4) & (source["origin"][source["recipient"]]==0)
    full_lookup = {(source["recipient"][i],source["donor"][i]):i for i in np.flatnonzero(complete)}
    full_rows = np.array([full_lookup[r,d] for r,d in zip(recipients,donors,strict=True)])
    np.testing.assert_array_equal(source["x"][full_rows],donor_x)
    triple = donor_x.copy()
    triple[:,3] = recipient_x[:,3]
    x = np.stack((old["x"][1,rows],old["x"][2,rows],triple,donor_x))
    for arm,cols in enumerate(((0,1),(0,2),(0,1,2),(0,1,2,3))):
        np.testing.assert_array_equal(x[arm],np.where(np.isin(np.arange(4),cols),donor_x,recipient_x))
    f = old["f"][rows]
    assert (parent.restoration.labels(x)==2).all() and np.all(donor_x[:,3]>recipient_x[:,3])
    assert np.all(f==double.single.read(circuit.prior.THRESHOLD)["native_highest_switch"])
    feature = np.column_stack((x.reshape(-1,4),np.tile(f,len(ARMS))))
    forecast = parent.predict(feature,15,True).reshape(len(ARMS),len(f))
    np.testing.assert_array_equal(forecast[:2],old["forecast"][1:,rows])
    np.testing.assert_array_equal(forecast[3],source["forecast"][full_rows])
    with np.load(double.OUT/f"{panel}.npz") as z:
        previous_marker = z["marker"][1:,rows]
    p.save(design(panel),x=x,f=f,forecast=forecast,double_rows=rows,full_rows=full_rows,
           previously_both_N=(previous_marker==0).all(axis=0),**{k:old[k][rows] for k in IDS})


def register():
    for module in (double.single,double):
        parent.check(module.PIN)
        manifest = module.OUT/"run.json"
        parent.check(manifest)
        assert double.single.read(manifest)["registration"]==p.digest(module.PIN)
    if PIN.exists():
        raise FileExistsError("Design already registered")
    with np.load(double.OUT/"fine.npz") as z, np.load(double.design("fine")) as d:
        rows=(z["marker"][1:]==0).all(axis=0)
        selected=list(zip(*(d[k][rows].tolist() for k in IDS),strict=True))
    assert len(set(selected))==len(selected)==56
    LAUNCH.mkdir(parents=True,exist_ok=True)
    paths=[Path(__file__),p.ROOT/"docs/lower_ligand_triple_swap_protocol.md",double.PIN,
           double.OUT/"run.json",double.single.PIN,double.single.OUT/"run.json",parent.FORECAST,
           parent.OUT/"training.npz",Path(parent.__file__),Path(circuit.model.__file__),
           Path(circuit.feedback.__file__),Path(circuit.model.nf.__file__),
           Path(circuit.classify.__code__.co_filename),circuit.prior.THRESHOLD]
    for panel in PANELS:
        make_design(panel,selected)
        paths.extend([design(panel),double.design(panel),double.OUT/f"{panel}.npz",
                      double.single.path(panel),double.single.OUT/f"{panel}.npz"])
    p.write_json(PIN,dict(utc=datetime.now(timezone.utc).isoformat(),pairs=len(selected),
                          arms=ARMS,hashes=circuit.hashes(paths)))


def evaluate(panel):
    d=load_npz(design(panel))
    method="RK45" if panel=="fine_rk45" else "DOP853"
    def rhs(x):
        if method=="RK45":
            return circuit.feedback.independent_rates(x,d["f"],1.,0.)
        return circuit.model.target_rhs(x,d["f"])
    hours=np.arange(parent.END+1)
    trace=circuit.model.solve(d["x"],lambda t,y:rhs(y),method,hours/p.CLOCK)
    if trace[...,3].max()>1+1e-8:
        raise ValueError("ERK outside its activity bounds")
    band=parent.restoration.labels(trace)
    drift=abs(rhs(trace[-1])/p.BOUNDS).max(axis=-1)
    marker=circuit.classify(band[-25:],drift)
    assert (band[0]==2).all() and np.isfinite(drift).all()
    with np.load(double.OUT/f"{panel}.npz") as ref:
        rows=d["double_rows"]
        np.testing.assert_array_equal(band[:,:2],ref["bands"][:,1:,:][:,:,rows])
        np.testing.assert_array_equal(marker[:2],ref["marker"][1:,rows])
        double_error=float(np.max(abs(trace[-1,:2]-ref["endpoint"][1:,rows])/p.BOUNDS))
    with np.load(double.single.OUT/f"{panel}.npz") as ref:
        rows=d["full_rows"]
        np.testing.assert_array_equal(band[:,3],ref["bands"][:,rows])
        np.testing.assert_array_equal(marker[3],ref["marker"][rows])
        full_error=float(np.max(abs(trace[-1,3]-ref["endpoint"][rows])/p.BOUNDS))
    if max(double_error,full_error)>=1e-5:
        raise ValueError("Archived control endpoint failed")
    p.save(OUT/f"{panel}.npz",bands=band,marker=marker,endpoint=trace[-1],drift=drift,
           double_error=double_error,full_error=full_error)


def run():
    parent.check(PIN)
    OUT.mkdir(parents=True,exist_ok=True)
    token=OUT/"registration.sha256"
    if (OUT/"run.json").exists() or (token.exists() and token.read_text().strip()!=p.digest(PIN)):
        raise FileExistsError("Completed run or conflicting registration")
    token.write_text(p.digest(PIN)+"\n")
    with ProcessPoolExecutor(max_workers=len(PANELS)) as workers:
        list(workers.map(evaluate,PANELS))
    p.write_json(OUT/"run.json",dict(utc=datetime.now(timezone.utc).isoformat(),
                 registration=p.digest(PIN),hashes=circuit.hashes([OUT/f"{q}.npz" for q in PANELS])))


def summarize(d,r,keep):
    marker=r["marker"][:,keep]
    persistent=(marker==2)&(r["bands"][:,:,keep]==2).all(axis=0)
    need=(marker[2]==0)&persistent[3]
    result=dict(pairs=int(keep.sum()),recipients=len(np.unique(d["recipient_history"][keep])),
                donors=len(np.unique(d["donor_history"][keep])),arms={},
                ERK_needed_for_N_to_DP=int(need.sum()),
                ERK_needed_recipient_histories=np.unique(d["recipient_history"][keep][need]).tolist(),
                ERK_needed_donor_histories=np.unique(d["donor_history"][keep][need]).tolist())
    for i,name in enumerate(ARMS):
        result["arms"][name]=dict(outcomes=frequency(marker[i]),persistent_DP=int(persistent[i].sum()),
            dp_after_excursion=int(((marker[i]==2)&~persistent[i]).sum()),
            recipient_histories_with_any_DP=np.unique(d["recipient_history"][keep][persistent[i]]).tolist(),
            donor_histories_with_any_DP=np.unique(d["donor_history"][keep][persistent[i]]).tolist(),
            frozen_forecasts=frequency(d["forecast"][i,keep]))
    return result


def score():
    parent.check(PIN)
    parent.check(OUT/"run.json")
    assert double.single.read(OUT/"run.json")["registration"]==p.digest(PIN)
    panels={k:(load_npz(design(k)),load_npz(OUT/f"{k}.npz")) for k in PANELS}
    fine,result=panels["fine"]
    summary={}
    for k,(d,r) in panels.items():
        for key in IDS:
            np.testing.assert_array_equal(d[key],fine[key])
        np.testing.assert_array_equal(r["marker"],circuit.classify(r["bands"][-25:],r["drift"]))
        summary[k]=dict(all_selected=summarize(d,r,np.ones(len(d["pair"]),bool)),
                        both_doubles_recovered=summarize(d,r,d["previously_both_N"]),
                        endpoint_changes_by_arm=(r["marker"]!=result["marker"]).sum(axis=1).tolist(),
                        band_row_changes_by_arm=np.any(r["bands"]!=result["bands"],axis=0).sum(axis=1).tolist(),
                        double_control_error=float(r["double_error"]),full_control_error=float(r["full_error"]))
    rows=[]
    for j in range(len(fine["pair"])):
        row={key:int(fine[key][j]) for key in IDS}
        row.update(recipient_ERK=float(fine["x"][2,j,3]),donor_ERK=float(fine["x"][3,j,3]),
                   both_doubles_recovered_coarse=bool(panels["coarse"][0]["previously_both_N"][j]))
        for i,name in enumerate(ARMS):
            exits=np.flatnonzero(result["bands"][:,i,j]!=2)
            row.update({name+"_fine":NAMES[result["marker"][i,j]],name+"_first_exit_hour":int(exits[0]) if exits.size else -1,
                        name+"_coarse":NAMES[panels["coarse"][1]["marker"][i,j]]})
        rows.append(row)
    REVIEW.mkdir(parents=True,exist_ok=True)
    with (REVIEW/"pairs.csv").open("x",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    p.write_json(REVIEW/"assessment.json",summary)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action",choices=("register","run","score"))
    {"register":register,"run":run,"score":score}[parser.parse_args().action]()
