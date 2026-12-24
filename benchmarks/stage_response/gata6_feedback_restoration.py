"""Restore the original GATA6 loop in matched high-pulse targets after settling."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

from benchmarks.stage_response import clamped_gata6_followup as source
from benchmarks.stage_response import clamped_gata6_self_activation as feedback
from benchmarks.stage_response.fresh_reverse_pulse_score import classify

p, model = feedback.p, feedback.model
read = feedback.read
STUDY = "2026-11-25-gata6-feedback-restoration"
PIN = p.ROOT/"archive/study-launches"/STUDY/"registration.json"
REVIEW = p.ROOT/"archive/study-reviews"/STUDY
OUT = source.OUT.parent/"gata6-feedback-restoration-v1"
HANDOFF_AGE = 169
SWITCH = feedback.CUT+HANDOFF_AGE
HOURS = feedback.HOURS[HANDOFF_AGE:]
WINDOW = feedback.clamp.base.WINDOW
ARMS = ("restore","continue")
PANELS = feedback.PANELS


def register():
    source.verify()
    manifest=source.OUT/"run.json"
    assert read(manifest)["registration"]==p.digest(source.PIN)
    previous=read(source.REVIEW/"assessment.json")
    assert all(previous[panel]["matched_0.25"]["settled_dp"]["last"]==HANDOFF_AGE for panel in PANELS)
    paths=[Path(__file__),p.ROOT/"docs/gata6_feedback_restoration_protocol.md",source.PIN,
           manifest,source.REVIEW/"assessment.json",Path(feedback.__file__)]
    p.write_json(PIN,dict(utc=datetime.now(timezone.utc).isoformat(),handoff_age=HANDOFF_AGE,
                          switch=SWITCH,last=int(HOURS[-1]),panels=PANELS,arms=ARMS,
                          hashes={str(path):p.digest(path) for path in paths}))


def verify():
    source.verify()
    for name,digest in read(PIN)["hashes"].items():
        if p.digest(Path(name))!=digest:
            raise ValueError(f"Changed registered input: {name}")


def labels(x):
    return model.nf.activity_bands(x[...,0],x[...,1],p.BOUNDS)


def archived(panel,arm,gain):
    path=source.OUT/feedback.path_for(panel,arm,gain).name
    feedback.clamp.base.checked_source(path,read(source.OUT/"run.json")["hashes"])
    return np.load(path)


def run_arm(job):
    panel,arm=job
    with archived(panel,"matched",.25) as z:
        x=z["state"]
        ids,cells,ligand=z["histories"],z["targets"],z["handoff_ligand"]
        assert np.array_equal(z["hours"],feedback.HOURS) and HOURS[0]==SWITCH
    assert len(set(zip(ids.tolist(),cells.tolist(),strict=True)))==len(ids)==235 and len(np.unique(ids))==40
    checkpoint=x[HANDOFF_AGE].copy()
    anchor=feedback.activation(x[0,...,0])
    f=ligand[:,None]
    before=feedback.rates(checkpoint,f,.25,anchor)/p.BOUNDS
    prefix=labels(x[HANDOFF_AGE-WINDOW+1:HANDOFF_AGE])
    assert np.all(classify(np.concatenate((prefix,labels(checkpoint)[None])),abs(before).max(axis=-1))==2)
    gain,drive=(1.,0.) if arm=="restore" else (.25,anchor)
    method,fn=("RK45",feedback.independent_rates) if panel=="rk45" else ("DOP853",feedback.rates)
    right=fn(checkpoint,f,gain,drive)/p.BOUNDS
    np.testing.assert_array_equal(before[...,1:],right[...,1:])
    if arm=="restore":
        np.testing.assert_allclose(right,model.target_rhs(checkpoint,f)/p.BOUNDS,atol=1e-13,rtol=1e-12)
    y=model.solve(checkpoint,lambda t,state:fn(state,f,gain,drive),method,model.GRID[SWITCH:])
    rates=fn(y,f,gain,drive)/p.BOUNDS
    assert np.array_equal(y[0],checkpoint) and np.isfinite(rates).all() and y[...,3].max()<=1+1e-8
    if arm=="continue":
        error=float(np.max(abs(y-x[HANDOFF_AGE:])/p.BOUNDS))
        assert error<1e-5 and np.array_equal(labels(y),labels(x[HANDOFF_AGE:]))
    else:
        error=None
    with archived(panel,"intact",1.) as native:
        for key,arr in (("hours",feedback.HOURS),("histories",ids),("targets",cells),("handoff_ligand",ligand)):
            assert np.array_equal(native[key],arr)
        baseline=native["state"][-1]
    extras={"continuation_error":error} if error is not None else {}
    p.save(OUT/f"{panel}_{arm}.npz",state=y,normalized_rate=rates,histories=ids,targets=cells,
           handoff_ligand=ligand,hours=HOURS,prior_bands=prefix,rate_before=before,intact_endpoint=baseline,**extras)


def run():
    verify()
    OUT.mkdir(parents=True,exist_ok=True)
    token=OUT/"registration.sha256"
    if token.exists() and token.read_text().strip()!=p.digest(PIN):
        raise ValueError("Output directory already belongs to a different registration")
    token.write_text(p.digest(PIN)+"\n")
    jobs=[(panel,arm) for panel in PANELS for arm in ARMS]
    with ProcessPoolExecutor(max_workers=4) as pool:
        list(pool.map(run_arm,jobs))
    p.write_json(OUT/"run.json",dict(registration=p.digest(PIN),
                 hashes={f"{panel}_{arm}.npz":p.digest(OUT/f"{panel}_{arm}.npz") for panel,arm in jobs}))


def persistent_hour(mask):
    """First hour that passes continuously through follow-up, or -1 when censored."""
    last_failure=np.max(np.where(mask,-1,np.arange(len(mask))[:,None]),axis=0)
    return np.where(last_failure<len(mask)-1,last_failure+1,-1)


def events(x,rate,prefix,limit=1e-6):
    band=labels(x)
    windows=np.lib.stride_tricks.sliding_window_view(np.concatenate((prefix,band)),WINDOW,axis=0)
    constant=(windows==windows[...,-1,None]).all(axis=-1)
    paired_same=(band[:,:,0]==band[:,:,1])
    slow=(abs(rate)<limit).all(axis=(2,3))
    qualified=constant.all(axis=2)&paired_same&slow
    dp=(band==2).all(axis=2)
    pair_final=classify(np.moveaxis(windows[-1],-1,0),abs(rate[-1]).max(axis=-1))
    final=np.where(pair_final[:,0]==pair_final[:,1],pair_final[:,0],6)
    stable_dp=qualified&dp
    return dict(continuous_dp=dp.all(axis=0),final=final,dp=persistent_hour(stable_dp),
                settled_final=persistent_hour(qualified&(band[:,:,0]==final[None,:])),
                gata6=persistent_hour((abs(rate[...,0])<limit).all(axis=2)),
                first_dp=np.where(stable_dp.any(axis=0),stable_dp.argmax(axis=0),-1)),stable_dp


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action",choices=("register","run"))
    {"register":register,"run":run}[parser.parse_args().action]()
