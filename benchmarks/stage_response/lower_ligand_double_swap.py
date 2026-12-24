"""Matched transfers of donor GATA6 with NANOG or receptor into nine recovering cells."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

from benchmarks.stage_response import lower_ligand_component_swap as single

circuit = single.previous
p = single.p
PANELS = single.PANELS
ARMS = ("GATA6", "GATA6_NANOG", "GATA6_receptor")
STUDY = "2026-11-26-lower-ligand-double-swap"
LAUNCH = p.ROOT / "archive/study-launches" / STUDY
REVIEW = p.ROOT / "archive/study-reviews" / STUDY
OUT = single.OUT.parent / "lower-ligand-double-swap-v1"
PIN = LAUNCH / "registration.json"


def design(panel):
    return LAUNCH/f"design_{panel}.npz"


def register():
    single.parent.check(single.PIN)
    single.parent.check(single.OUT/"run.json")
    assert single.read(single.OUT/"run.json")["registration"] == p.digest(single.PIN)
    if PIN.exists():
        raise FileExistsError("Design already registered")
    LAUNCH.mkdir(parents=True, exist_ok=True)
    files = [Path(__file__), p.ROOT/"docs/lower_ligand_double_swap_protocol.md", single.PIN,
             single.OUT/"run.json", Path(circuit.model.__file__), Path(circuit.feedback.__file__),
             Path(circuit.classify.__code__.co_filename), Path(circuit.model.nf.__file__),
             Path(single.parent.__file__), single.parent.FORECAST, single.parent.OUT/"training.npz"]
    for panel in PANELS:
        with np.load(single.path(panel)) as src:
            recovering = src["origin"][src["recipient"]]==0
            take = np.flatnonzero(recovering & (src["arm"]==0))
            r,d = src["recipient"][take],src["donor"][take]
            assert len(take)==len(set(zip(r,d,strict=True)))==171
            assert len(set(r))==9 and len(set(d))==19 and (src["origin"][d]==2).all()
            pair = src["pair"][take]
            np.testing.assert_array_equal(pair,np.arange(171))
            single_rows = []
            for k in range(3):
                rows = np.flatnonzero(recovering & (src["arm"]==k))
                for key in ("recipient","donor","pair"):
                    np.testing.assert_array_equal(src[key][rows], src[key][take])
                single_rows.append(rows)
            recipient_state, donor_state = src["native_x"][r],src["native_x"][d]
            x = np.repeat(src["x"][take][None,:,:], len(ARMS), axis=0)
            x[1,:,1] = donor_state[:,1]
            x[2,:,2] = donor_state[:,2]
            for branch,columns in enumerate(((0,), (0,1), (0,2))):
                for col in range(4):
                    source=donor_state if col in columns else recipient_state
                    np.testing.assert_array_equal(x[branch,:,col],source[:,col])
            assert (single.parent.restoration.labels(x)==2).all()
            f = src["ligand"][take]
            assert (f==single.read(circuit.prior.THRESHOLD)["native_highest_switch"]).all()
            features=np.column_stack((x.reshape(-1,4),np.tile(f,len(ARMS))))
            forecast=single.parent.predict(features,15,True).reshape(len(ARMS),len(f))
            np.testing.assert_array_equal(forecast[0],src["forecast"][take])
            p.save(design(panel),x=x,f=f,pair=pair,recipient_history=src["histories"][r],
                   recipient_cell=src["cells"][r],donor_history=src["histories"][d],
                   donor_cell=src["cells"][d],single_rows=single_rows,forecast=forecast)
        files.extend([single.path(panel),single.OUT/f"{panel}.npz",design(panel)])
    p.write_json(PIN,dict(utc=datetime.now(timezone.utc).isoformat(),arms=ARMS,
                 hashes=circuit.hashes(files)))


def evaluate(panel):
    with np.load(design(panel)) as z:
        starts,f,control_rows=z["x"],z["f"],z["single_rows"][0]
    method = "RK45" if panel=="fine_rk45" else "DOP853"
    def rhs(y):
        if panel=="fine_rk45":
            return circuit.feedback.independent_rates(y,f,1.,0.)
        return circuit.model.target_rhs(y,f)
    times=np.arange(single.parent.END+1)/p.CLOCK
    bands,initial_rate,hour_one,endpoints,drifts=[],[],[],[],[]
    for x in starts:
        trace=circuit.model.solve(x,lambda t,y:rhs(y),method,times)
        if trace[...,3].max()>1+1e-8:
            raise ValueError("ERK out of bounds")
        bands.append(single.parent.restoration.labels(trace))
        initial_rate.append(rhs(x))
        hour_one.append(trace[1])
        endpoints.append(trace[-1])
        drifts.append(abs(rhs(trace[-1])/p.BOUNDS).max(axis=-1))
    band=np.stack(bands,axis=1)  # hour, arm, pair
    endpoint=np.stack(endpoints)
    drift=np.stack(drifts)
    marker=circuit.classify(band[-25:],drift)
    assert np.isfinite(drift).all() and (band[0]==2).all()
    with np.load(single.OUT/f"{panel}.npz") as old:
        np.testing.assert_array_equal(band[:,0],old["bands"][:,control_rows])
        np.testing.assert_array_equal(marker[0],old["marker"][control_rows])
        error=float(np.max(abs(endpoint[0]-old["endpoint"][control_rows])/p.BOUNDS))
    if error>=1e-5:
        raise ValueError(f"GATA6 control failed in {panel}")
    p.save(OUT/f"{panel}.npz",bands=band,marker=marker,drift=drift,endpoint=endpoint,
           initial_rate=initial_rate,hour_one=hour_one,control_error=error)


def run():
    single.parent.check(PIN)
    OUT.mkdir(parents=True,exist_ok=True)
    token=OUT/"registration.sha256"
    if token.exists() and token.read_text().strip()!=p.digest(PIN):
        raise ValueError("Output registration mismatch")
    if (OUT/"run.json").exists():
        raise FileExistsError("Complete run already exists")
    token.write_text(p.digest(PIN)+"\n")
    with ProcessPoolExecutor(max_workers=len(PANELS)) as workers:
        list(workers.map(evaluate,PANELS))
    p.write_json(OUT/"run.json",dict(utc=datetime.now(timezone.utc).isoformat(),registration=p.digest(PIN),
                                     hashes=circuit.hashes([OUT/f"{k}.npz" for k in PANELS])))


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("action",choices=("register","run"))
    {"register":register,"run":run}[ap.parse_args().action]()
