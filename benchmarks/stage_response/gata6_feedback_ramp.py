"""Ramp the production-matched feedback weight back to the original GATA6 equation."""
import argparse
import csv
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

from benchmarks.stage_response import gata6_feedback_restoration as abrupt

p, feedback, model = abrupt.p, abrupt.feedback, abrupt.model
read=abrupt.read
STUDY="2026-11-25-gata6-feedback-ramp"
PIN=p.ROOT/"archive/study-launches"/STUDY/"registration.json"
REVIEW=p.ROOT/"archive/study-reviews"/STUDY
OUT=abrupt.OUT.parent/"gata6-feedback-ramp-v1"
DURATIONS=(0,12,24,48,96,192,384,768,1536)
FOLLOW=int(abrupt.HOURS[-1]-abrupt.SWITCH)
PANELS=abrupt.PANELS


def register():
    abrupt.verify()
    parent_run=abrupt.OUT/"run.json"
    assert read(parent_run)["registration"]==p.digest(abrupt.PIN)
    targets=abrupt.REVIEW/"targets.csv"
    with targets.open() as stream:
        rows=[r for r in csv.DictReader(stream) if r["panel"]=="fine" and r["arm"]=="restore"]
    tagged=sorted((int(r["history"]),int(r["cell"])) for r in rows if r["final_marker"]=="NANOG")
    assert len(rows)==235 and len(set(tagged))==len(tagged)==27 and {h for h,_ in tagged}=={25,26,30,45}
    files=[Path(__file__),p.ROOT/"docs/gata6_feedback_ramp_protocol.md",abrupt.PIN,
           parent_run,targets,abrupt.REVIEW/"assessment.json",Path(abrupt.__file__),Path(feedback.__file__)]
    p.write_json(PIN,dict(utc=datetime.now(timezone.utc).isoformat(),durations=DURATIONS,
              followup=FOLLOW,tagged=tagged,hashes={str(f):p.digest(f) for f in files}))


def verify():
    abrupt.verify()
    for path,digest in read(PIN)["hashes"].items():
        if p.digest(Path(path))!=digest:
            raise ValueError("Changed input: "+path)


def parent_arm(panel,arm):
    path=abrupt.OUT/f"{panel}_{arm}.npz"
    feedback.clamp.base.checked_source(path,read(abrupt.OUT/"run.json")["hashes"])
    return np.load(path)


def source(panel):
    with abrupt.archived(panel,"matched",.25) as z:
        state=z["state"]
        ids,cells,f=(z[k] for k in ("histories","targets","handoff_ligand"))
        x=state[abrupt.HANDOFF_AGE]
        anchor=feedback.activation(state[0,...,0])
        prefix=abrupt.labels(state[abrupt.HANDOFF_AGE-abrupt.WINDOW+1:abrupt.HANDOFF_AGE])
    with parent_arm(panel,"continue") as z:
        for key,val in (("histories",ids),("targets",cells),("handoff_ligand",f),("prior_bands",prefix)):
            assert np.array_equal(z[key],val)
        y,r=z["state"],z["normalized_rate"]
        assert np.array_equal(x,y[0]) and np.all(abrupt.events(y,r,prefix)[0]["dp"]==0)
    tagged={tuple(pair) for pair in read(PIN)["tagged"]}
    chosen=np.array([(int(i),int(j)) in tagged for i,j in zip(ids,cells,strict=True)])
    assert len(ids)==235 and chosen.sum()==27
    return ids,cells,x,f,anchor,prefix,chosen


def gain(hours,duration):
    if duration==0:
        return np.ones_like(hours,dtype=float)
    return .25+.75*np.clip(hours/duration,0.,1.)


def run_arm(job):
    panel,duration,ids,cells,start,ligand,anchor,prefix,chosen=job
    f=ligand[:,None]
    fn,method=(feedback.independent_rates,"RK45") if panel=="rk45" else (feedback.rates,"DOP853")
    hours=np.arange(duration+FOLLOW+1)
    if duration:
        t=hours[:duration+1]/p.CLOCK
        ramp=model.solve(start,lambda t,y:fn(y,f,gain(t*p.CLOCK,duration),anchor),method,t)
        end_ramp=ramp[-1].copy()
    else:
        end_ramp=start
    # Restart the integrator at the exact kink and keep each intracellular state continuous.
    full=model.solve(end_ramp,lambda t,y:fn(y,f,1.,0.),method,np.arange(FOLLOW+1)/p.CLOCK)
    np.testing.assert_array_equal(end_ramp,full[0])
    x=np.concatenate((ramp[:-1],full),axis=0) if duration else full
    assert np.array_equal(x[0],start) and x[...,3].max()<=1+1e-8
    np.testing.assert_allclose(fn(end_ramp,f,1.,anchor),model.target_rhs(end_ramp,f),atol=1e-13,rtol=1e-12)
    if duration:
        np.testing.assert_allclose(fn(x[0],f,.25,anchor),feedback.rates(start,f,.25,anchor),rtol=1e-12,atol=1e-13)
    extras={}
    if duration==0:
        with parent_arm(panel,"restore") as z:
            old=z["state"]
            error=float(np.max(abs(old-x)/p.BOUNDS))
            assert error<1e-5 and np.array_equal(abrupt.labels(x),abrupt.labels(old))
            extras["abrupt_error"]=error
    p.save(OUT/f"{panel}_{duration}.npz",state=x,hours=hours,histories=ids,targets=cells,
           ligand=ligand,anchor=anchor,prior_bands=prefix,tagged=chosen,**extras)


def run():
    verify()
    OUT.mkdir(parents=True,exist_ok=True)
    token=OUT/"registration.sha256"
    if token.exists() and token.read_text().strip()!=p.digest(PIN):
        raise ValueError("Output registration mismatch")
    token.write_text(p.digest(PIN)+"\n")
    jobs=[]
    for panel in PANELS:
        inputs=source(panel)
        jobs.extend((panel,duration,*inputs) for duration in DURATIONS)
    with ProcessPoolExecutor(max_workers=4) as pool:
        list(pool.map(run_arm,jobs))
    p.write_json(OUT/"run.json",dict(registration=p.digest(PIN),
             hashes={f"{pan}_{d}.npz":p.digest(OUT/f"{pan}_{d}.npz") for pan in PANELS for d in DURATIONS}))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action",choices=("register","run"))
    {"register":register,"run":run}[parser.parse_args().action]()
