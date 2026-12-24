"""Reciprocal single-coordinate transfers between correct and false NANOG calls."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from benchmarks.stage_response import distant_state_recovery as previous

p, parent, read = previous.p, previous.parent, previous.read
NAME = "2026-11-25-lower-ligand-component-swap"
LAUNCH = p.ROOT / "archive/study-launches" / NAME
REVIEW = p.ROOT / "archive/study-reviews" / NAME
OUT = previous.OUT.parent / "lower-ligand-component-swap-v1"
PIN = LAUNCH / "registration.json"
PROTOCOL = p.ROOT / "docs/lower_ligand_component_swap_protocol.md"
PANELS = previous.PANELS
COMPONENTS = (*parent.LABELS, "entire_state", "native")


def path(panel):
    return LAUNCH / f"design_{panel}.npz"


def cohort(panel):
    with np.load(previous.OUT/f"forecast_{panel}.npz") as z, np.load(previous.OUT/f"outcomes_{panel}.npz") as o:
        chosen = ((z["level"]==0) & (z["route"]==previous.ROUTES.index("GATA6"))
                  & (z["delta"]==.03) & (z["ready"]==2) & (z["d4"]>=previous.FAR))
        assert chosen.sum()==34 and len(np.unique(z["history"][chosen]))==34
        selected = np.flatnonzero(chosen & (z["joint"]==0))
        ligand = z["ligand"][selected]
        assert np.all(ligand==read(previous.prior.THRESHOLD)["native_highest_switch"])
        np.testing.assert_array_equal(np.bincount(o["marker"][selected],minlength=3),[9,0,19])
        return dict(history=z["history"][selected],cell=z["cell"][selected],x=z["x"][selected],
                    ligand=ligand,marker=o["marker"][selected],endpoint=o["endpoint"][selected])


def make_design(panel, keys, native_class):
    src = cohort(panel)
    lookup = dict(zip(zip(src["history"],src["cell"],strict=True), range(len(src["cell"])),strict=True))
    order = np.array([lookup[key] for key in keys])
    src = {name:value[order] for name,value in src.items()}
    assert len(keys)==len(src["x"])==len(lookup)==28
    np.testing.assert_array_equal(src["marker"],native_class)
    correct,false = np.meshgrid(np.flatnonzero(native_class==0),np.flatnonzero(native_class==2),indexing="ij")
    correct,false = correct.ravel(),false.ravel()
    # Within each block, both directions share the same pair IDs.
    rcpt = np.tile(np.r_[false,correct],5)
    donor = np.tile(np.r_[correct,false],5)
    arm = np.repeat(np.arange(5),len(rcpt)//5)
    pair = np.tile(np.arange(len(correct)),10)
    native = np.arange(len(keys))
    rcpt,donor = np.r_[rcpt,native],np.r_[donor,native]
    arm,pair = np.r_[arm,np.full(len(native),5)],np.r_[pair,np.full(len(native),-1)]
    x = src["x"][rcpt].copy()
    for c in range(4):
        take = arm==c
        x[take,c] = src["x"][donor[take],c]
    x[arm==4] = src["x"][donor[arm==4]]
    assert (parent.restoration.labels(x)==2).all()
    f = src["ligand"][rcpt]
    feat = np.column_stack((x,f))
    assert read(parent.FORECAST)["selected"]==15
    joint = parent.predict(feat,15,True)
    with np.load(parent.OUT/"training.npz") as tr:
        features,labels = tr["x"],tr["y"]
        scale = np.ptp(features,axis=0)
        distances = np.column_stack([cKDTree(features[labels==i]/scale).query(feat/scale)[0] for i in (0,2)])
    np.testing.assert_array_equal(joint,np.where(distances[:,0]<distances[:,1],0,2))
    assert (joint[arm>=4]==0).all()
    p.save(path(panel),x=x,ligand=f,arm=arm,pair=pair,recipient=rcpt,donor=donor,
           histories=src["history"],cells=src["cell"],origin=native_class,
           forecast=joint,distance=distances,native_x=src["x"],native_endpoint=src["endpoint"])


def register():
    parent.check(previous.PIN)
    parent.check(previous.FORECAST)
    parent.check(previous.OUT/"run.json")
    if PIN.exists():
        raise FileExistsError("A frozen design already exists")
    src=cohort("fine")
    keys=list(zip(src["history"],src["cell"],strict=True))
    LAUNCH.mkdir(parents=True,exist_ok=True)
    for panel in PANELS:
        make_design(panel,keys,src["marker"])
    inputs=[Path(__file__),PROTOCOL,previous.FORECAST,previous.OUT/"run.json",parent.FORECAST,
            parent.OUT/"training.npz",Path(parent.__file__),Path(previous.model.__file__),
            Path(previous.feedback.__file__),Path(previous.classify.__code__.co_filename),
            Path(previous.model.nf.__file__),previous.prior.THRESHOLD]
    for panel in PANELS:
        inputs.extend([path(panel),previous.OUT/f"forecast_{panel}.npz",previous.OUT/f"outcomes_{panel}.npz"])
    p.write_json(PIN,dict(utc=datetime.now(timezone.utc).isoformat(),
                 pairs=171,single_transfers=1368,components=COMPONENTS,
                 hashes=previous.hashes(inputs)))


def run_panel(panel):
    method = "RK45" if panel=="fine_rk45" else "DOP853"
    with np.load(path(panel)) as z:
        x,f,arm,rec,don = [z[k] for k in ("x","ligand","arm","recipient","donor")]
        origin,archived_end = z["origin"],z["native_endpoint"]
    bands, ends, drifts = [],[],[]
    hours=np.arange(parent.END+1)
    for start in range(0,len(x),256):
        sl=slice(start,start+256)
        def rates(y):
            if panel=="fine_rk45":
                return previous.feedback.independent_rates(y,f[sl],1.,0.)
            return previous.model.target_rhs(y,f[sl])
        trace=previous.model.solve(x[sl],lambda t,y:rates(y),method,hours/p.CLOCK)
        if trace[...,3].max()>1+1e-8:
            raise ValueError("ERK outside its domain")
        bands.append(parent.restoration.labels(trace))
        ends.append(trace[-1])
        drifts.append(np.max(abs(rates(trace[-1])/p.BOUNDS),axis=1))
    band=np.concatenate(bands,axis=1)
    endpoint,drift=np.concatenate(ends),np.concatenate(drifts)
    marker=previous.classify(band[-25:],drift)
    assert np.all(band[0]==2) and np.isfinite(drift).all()
    control=arm>=4
    source=np.where(arm==4,don,rec)
    np.testing.assert_array_equal(marker[control],origin[source[control]])
    error=float(np.max(abs(endpoint[control]-archived_end[source[control]])/p.BOUNDS))
    if error>=1e-5:
        raise ValueError(f"{panel} control discrepancy {error}")
    p.save(OUT/f"{panel}.npz",marker=marker,bands=band,endpoint=endpoint,drift=drift,control_error=error)


def run():
    parent.check(PIN)
    OUT.mkdir(parents=True,exist_ok=True)
    token=OUT/"registration.sha256"
    if token.exists() and token.read_text().strip()!=p.digest(PIN):
        raise ValueError("Conflicting output registration")
    if (OUT/"run.json").exists():
        raise FileExistsError("The registered run is already complete")
    token.write_text(p.digest(PIN)+"\n")
    with ProcessPoolExecutor(max_workers=3) as workers:
        list(workers.map(run_panel,PANELS))
    p.write_json(OUT/"run.json",dict(utc=datetime.now(timezone.utc).isoformat(),
                 registration=p.digest(PIN),hashes=previous.hashes([OUT/f"{panel}.npz" for panel in PANELS])))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action",choices=("register","run"))
    {"register":register,"run":run}[parser.parse_args().action]()
