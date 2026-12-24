"""Leave out donor GATA6 from the matched three-coordinate transfer."""
import argparse
import csv
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

from benchmarks.stage_response import lower_ligand_triple_swap as triple

p, circuit, parent = triple.p, triple.circuit, triple.parent
STUDY = "2026-11-26-lower-ligand-nanog-receptor"
LAUNCH = p.ROOT / "archive/study-launches" / STUDY
REVIEW = p.ROOT / "archive/study-reviews" / STUDY
OUT = triple.OUT.parent / "lower-ligand-nanog-receptor-v1"
PIN = LAUNCH / "registration.json"
ARMS = ("N_R", "G_N_R")


def design(panel):
    return LAUNCH / f"design_{panel}.npz"


def register():
    parent.check(triple.PIN)
    manifest = triple.OUT / "run.json"
    parent.check(manifest)
    assert triple.double.single.read(manifest)["registration"] == p.digest(triple.PIN)
    if PIN.exists():
        raise FileExistsError("This design has already been registered")
    LAUNCH.mkdir(parents=True, exist_ok=True)
    inputs = [Path(__file__), p.ROOT/"docs/lower_ligand_nanog_receptor_protocol.md",
              triple.PIN, manifest, parent.FORECAST, parent.OUT/"training.npz",
              Path(parent.__file__), Path(circuit.model.__file__), Path(circuit.feedback.__file__),
              Path(circuit.model.nf.__file__), Path(circuit.classify.__code__.co_filename)]
    for panel in triple.PANELS:
        old = triple.load_npz(triple.design(panel))
        src = triple.load_npz(triple.double.single.path(panel))
        rows = old["full_rows"]
        assert len(set(old["pair"])) == len(rows) == 56 and np.all(src["arm"][rows] == 4)
        rec, donor = src["recipient"][rows], src["donor"][rows]
        for idx, prefix in ((rec, "recipient"), (donor, "donor")):
            np.testing.assert_array_equal(src["histories"][idx], old[prefix+"_history"])
            np.testing.assert_array_equal(src["cells"][idx], old[prefix+"_cell"])
        rx, dx = src["native_x"][rec], src["native_x"][donor]
        assert np.all(src["origin"][rec] == 0) and np.all(src["origin"][donor] == 2)
        nr = rx.copy()
        nr[:,1:3] = dx[:,1:3]
        gnr = old["x"][triple.ARMS.index("G_N_R")]
        np.testing.assert_array_equal(nr[:,1:], gnr[:,1:])
        np.testing.assert_array_equal(gnr[:,:3], dx[:,:3])
        assert np.all(gnr[:,0] > nr[:,0])
        x = np.stack([nr, gnr])
        f = old["f"]
        assert np.all(f == triple.double.single.read(circuit.prior.THRESHOLD)["native_highest_switch"])
        assert (parent.restoration.labels(x) == 2).all()
        features = np.column_stack((x.reshape(-1,4), np.tile(f,len(ARMS))))
        forecast = parent.predict(features,15,True).reshape(len(ARMS),len(f))
        np.testing.assert_array_equal(forecast[1],old["forecast"][triple.ARMS.index("G_N_R")])
        p.save(design(panel), x=x, f=f, forecast=forecast, previously_both_N=old["previously_both_N"],
               **{k:old[k] for k in triple.IDS})
        inputs.extend([design(panel),triple.design(panel),triple.OUT/f"{panel}.npz",triple.double.single.path(panel)])
    p.write_json(PIN,dict(utc=datetime.now(timezone.utc).isoformat(),arms=ARMS,pairs=56,
                          hashes=circuit.hashes(inputs)))


def evaluate(panel):
    d = triple.load_npz(design(panel))
    method = "RK45" if panel=="fine_rk45" else "DOP853"
    def rate(x):
        if method=="RK45":
            return circuit.feedback.independent_rates(x,d["f"],1.,0.)
        return circuit.model.target_rhs(x,d["f"])
    hours = np.arange(parent.END+1)
    trace = circuit.model.solve(d["x"],lambda t,x:rate(x),method,hours/p.CLOCK)
    if trace[...,3].max() > 1+1e-8:
        raise ValueError("ERK exceeded the activity bound")
    bands = parent.restoration.labels(trace)
    drift = abs(rate(trace[-1])/p.BOUNDS).max(axis=-1)
    assert np.isfinite(drift).all() and (bands[0]==2).all()
    marker = circuit.classify(bands[-25:],drift)
    idx = triple.ARMS.index("G_N_R")
    with np.load(triple.OUT/f"{panel}.npz") as z:
        np.testing.assert_array_equal(bands[:,1],z["bands"][:,idx])
        np.testing.assert_array_equal(marker[1],z["marker"][idx])
        error=float(np.max(abs(trace[-1,1]-z["endpoint"][idx])/p.BOUNDS))
    if error >= 1e-5:
        raise ValueError(f"Triple-transfer control discrepancy {error}")
    p.save(OUT/f"{panel}.npz",bands=bands,marker=marker,endpoint=trace[-1],drift=drift,control_error=error)


def run():
    parent.check(PIN)
    OUT.mkdir(parents=True,exist_ok=True)
    token=OUT/"registration.sha256"
    if (OUT/"run.json").exists() or (token.exists() and token.read_text().strip()!=p.digest(PIN)):
        raise FileExistsError("Complete run or conflicting registration")
    token.write_text(p.digest(PIN)+"\n")
    with ProcessPoolExecutor(max_workers=len(triple.PANELS)) as workers:
        list(workers.map(evaluate,triple.PANELS))
    p.write_json(OUT/"run.json",dict(registration=p.digest(PIN),utc=datetime.now(timezone.utc).isoformat(),
                 hashes=circuit.hashes([OUT/f"{panel}.npz" for panel in triple.PANELS])))


def assess(d,r,keep):
    y=r["marker"][:,keep]
    dp=(r["bands"][:,:,keep]==2).all(axis=0)&(y==2)
    result=dict(pairs=int(keep.sum()),arms={},
                NANOG_to_persistent_DP_with_donor_GATA6=int(((y[0]==0)&dp[1]).sum()))
    for i,name in enumerate(ARMS):
        result["arms"][name]=dict(outcomes=triple.frequency(y[i]),persistent_DP=int(dp[i].sum()),
                dp_after_excursion=int(((y[i]==2)&~dp[i]).sum()),
                recipient_histories_with_DP=np.unique(d["recipient_history"][keep][dp[i]]).tolist(),
                donor_histories_with_DP=np.unique(d["donor_history"][keep][dp[i]]).tolist(),
                frozen_forecasts=triple.frequency(d["forecast"][i,keep]))
    return result


def score():
    parent.check(PIN)
    parent.check(OUT/"run.json")
    assert triple.double.single.read(OUT/"run.json")["registration"]==p.digest(PIN)
    panels={k:(triple.load_npz(design(k)),triple.load_npz(OUT/f"{k}.npz")) for k in triple.PANELS}
    fine,result=panels["fine"]
    summary={}
    for panel,(d,r) in panels.items():
        for key in triple.IDS:
            np.testing.assert_array_equal(d[key],fine[key])
        np.testing.assert_array_equal(r["marker"],circuit.classify(r["bands"][-25:],r["drift"]))
        summary[panel]=dict(selected=assess(d,r,np.ones(len(d["pair"]),bool)),
                  both_doubles_recovered=assess(d,r,d["previously_both_N"]),
                  changed_endpoint=(r["marker"]!=result["marker"]).sum(axis=1).tolist(),
                  changed_hourly_bands=np.any(r["bands"]!=result["bands"],axis=0).sum(axis=1).tolist(),
                  control_error=float(r["control_error"]))
    REVIEW.mkdir(parents=True,exist_ok=True)
    with (REVIEW/"pairs.csv").open("x",newline="") as stream:
        writer=csv.writer(stream)
        writer.writerow([*triple.IDS,"NR_fine","NR_first_hour_outside_DP","NR_first_hour_NANOG",
                         "GNR_fine","GNR_first_hour_outside_DP","NR_coarse","both_doubles_recovered_coarse"])
        for j in range(len(fine["pair"])):
            b=result["bands"][:,:,j]
            hits=[np.flatnonzero(mask) for mask in (b[:,0]!=2,b[:,0]==0,b[:,1]!=2)]
            exit_nr,entry_nr,exit_gnr=[int(h[0]) if h.size else -1 for h in hits]
            writer.writerow([*[fine[k][j] for k in triple.IDS],triple.NAMES[result["marker"][0,j]],exit_nr,entry_nr,
                 triple.NAMES[result["marker"][1,j]],exit_gnr,triple.NAMES[panels["coarse"][1]["marker"][0,j]],
                 bool(panels["coarse"][0]["previously_both_N"][j])])
    p.write_json(REVIEW/"assessment.json",summary)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action",choices=("register","run","score"))
    {"register":register,"run":run,"score":score}[parser.parse_args().action]()
