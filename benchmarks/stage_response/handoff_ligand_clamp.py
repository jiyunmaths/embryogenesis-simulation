"""Hold the target's incoming ligand fixed after a successful post-pulse handoff."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

from benchmarks.stage_response import post_handoff_settling as base
from benchmarks.stage_response.fresh_reverse_pulse_score import classify

p, model = base.p, base.parent
STUDY = "2026-11-25-handoff-ligand-clamp"
PIN = p.ROOT/"archive/study-launches"/STUDY/"registration.json"
REVIEW = p.ROOT/"archive/study-reviews"/STUDY
OUT = base.OUT.parent/"handoff-ligand-clamp-v1"
COMPONENT = {"NANOG":0, "GATA6":3}
THRESHOLDS = (1e-5,1e-6,1e-7)
read = base.previous.read


def register():
    base.verify()
    assert read(base.OUT/"run.json")["registration"]==p.digest(base.PIN)
    files = [Path(__file__),p.ROOT/"docs/handoff_ligand_clamp_protocol.md",base.PIN,
             base.OUT/"run.json",base.REVIEW/"assessment.json",Path(base.__file__)]
    p.write_json(PIN,dict(utc=datetime.now(timezone.utc).isoformat(),panels=base.PANELS,
                          cut=base.CUT,thresholds=THRESHOLDS,
                          hashes={str(f):p.digest(f) for f in files}))


def verify():
    base.verify()
    for name,digest in read(PIN)["hashes"].items():
        if p.digest(Path(name))!=digest:
            raise ValueError(f"Registered input changed: {name}")


def reference(filename):
    path=base.OUT/filename
    base.checked_source(path,read(base.OUT/"run.json")["hashes"])
    return np.load(path)


def simulate(job):
    origin,panel,stem,ids,cells,withdrawal,signals=job
    cut=base.CUT[origin]
    filename=f"{origin}_{panel}_{stem}.npz"
    fixed=signals[cut,:,0].copy()
    with reference(filename) as control:
        assert np.array_equal(ids,control["histories"]) and np.array_equal(cells,control["targets"])
        assert np.array_equal(control["hours"],np.arange(cut,base.LAST+1))
        start=control["state"][0]
        initial_rate=control["normalized_rate"][0]
    if panel=="fine_tissue":
        # Channel zero is read only after handoff. Channel one drives the untouched prefix.
        signals=signals.copy()
        signals[:,:,0]=fixed
        state=base.tissue_trace(withdrawal,cells,signals,cut)
    else:
        state=model.solve(start,lambda t,y:model.target_rhs(y,fixed[:,None]),
                          "DOP853",model.GRID[cut:])
    rate=model.target_rhs(state,fixed[:,None])/p.BOUNDS
    err=float(np.max(abs(state[0]-start)/p.BOUNDS))
    assert err<1e-8 and np.allclose(rate[0],initial_rate,rtol=1e-8,atol=1e-10)
    assert np.isfinite(rate).all() and np.all(fixed>0) and state[...,3].max()<1+1e-8
    p.save(OUT/filename,histories=ids,targets=cells,state=state,normalized_rate=rate,
           hours=np.arange(cut,base.LAST+1),handoff_ligand=fixed,initial_error=err)


def run():
    verify()
    base.previous.segments.verify()
    OUT.mkdir(parents=True,exist_ok=True)
    token=OUT/"registration.sha256"
    if token.exists() and token.read_text().strip()!=p.digest(PIN):
        raise ValueError("Output directory belongs to another protocol")
    token.write_text(p.digest(PIN)+"\n")
    jobs=[]
    for origin in base.CUT:
        for clock in ("fine","coarse"):
            for stem,ids,cells,state,signal,*_ in model.chunks(origin,clock,"DOP853"):
                for panel in base.PANELS:
                    if panel.startswith(clock):
                        jobs.append((origin,panel,stem,ids,cells,state,signal))
    with ProcessPoolExecutor(max_workers=5) as pool:
        list(pool.map(simulate,jobs))
    p.write_json(OUT/"run.json",dict(registration=p.digest(PIN),
                 hashes={path.name:p.digest(path) for path in sorted(OUT.glob("*.npz"))}))


def quiet_after(rate,limit):
    """First hourly sample after the last rate violation, or -1 if still active."""
    last_bad=np.max(np.where(rate>=limit,np.arange(len(rate))[:,None],-1),axis=0)
    return np.where(last_bad+1<len(rate),last_bad+1,-1)


def outcomes(origin,state,rate):
    band=model.nf.activity_bands(state[...,0],state[...,1],p.BOUNDS)
    final=classify(band[-base.WINDOW:],abs(rate[-1]).max(axis=-1))
    paired=np.where(final[:,0]==final[:,1],final[:,0],6)
    var=abs(rate[...,COMPONENT[origin]]).max(axis=2)
    event,_=base.event_offsets(state,rate,base.previous.GOAL[origin])
    return {**{f"variable_{threshold:g}":quiet_after(var,threshold) for threshold in THRESHOLDS},
            "all_rates":quiet_after(abs(rate).max(axis=(2,3)),1e-6),
            "intended":event["settled"],"endpoint":paired}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action",choices=("register","run"))
    {"register":register,"run":run}[parser.parse_args().action]()
