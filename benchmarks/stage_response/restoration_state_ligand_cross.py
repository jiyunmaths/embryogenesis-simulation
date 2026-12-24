"""Reciprocally cross fixed ligand and the G/N/R/E state at feedback restoration."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

from benchmarks.stage_response import gata6_feedback_restoration as restoration

p,model,read=restoration.p,restoration.model,restoration.read
STUDY="2026-11-25-restoration-state-ligand-cross"
OUT=restoration.OUT.parent/"restoration-state-ligand-cross-v1"
PIN=p.ROOT/"archive/study-launches"/STUDY/"registration.json"
REVIEW=p.ROOT/"archive/study-reviews"/STUDY
SEED=20261125
PANELS=restoration.PANELS
HOURS=restoration.HOURS


def register():
    restoration.verify()
    manifest=restoration.OUT/"run.json"
    assert read(manifest)["registration"]==p.digest(restoration.PIN)
    table=restoration.REVIEW/"targets.csv"
    with table.open() as stream:
        rows=[r for r in csv.DictReader(stream) if r["panel"]=="fine" and r["arm"]=="restore"]
    members={}
    classes={}
    for r in rows:
        h,c=int(r["history"]),int(r["cell"])
        members.setdefault(h,[]).append(c)
        classes.setdefault(h,set()).add(r["final_marker"])
    assert len(rows)==len({(int(r["history"]),int(r["cell"])) for r in rows})==235 and len(members)==40
    switched=sorted(h for h in members if classes[h]=={"NANOG"})
    retained=sorted(h for h in members if classes[h]=={"double_positive"})
    assert switched==[25,26,30,45] and len(retained)==36
    rng=np.random.Generator(np.random.PCG64(SEED))
    pairs={}
    for h in switched:
        eligible=[i for i in retained if len(members[i])==len(members[h]) and i not in pairs.values()]
        pairs[h]=int(rng.choice(eligible))
    files=[Path(__file__),p.ROOT/"docs/restoration_state_ligand_cross_protocol.md",table,
           manifest,restoration.PIN,Path(restoration.__file__),restoration.REVIEW/"assessment.json"]
    p.write_json(PIN,dict(utc=datetime.now(timezone.utc).isoformat(),seed=SEED,primary=pairs,
                           switchers=switched,retainers=retained,cells={h:sorted(cs) for h,cs in members.items()},
                           hashes={str(f):p.digest(f) for f in files}))


def verify():
    restoration.verify()
    for name,digest in read(PIN)["hashes"].items():
        if p.digest(Path(name))!=digest:
            raise ValueError("Registered input changed: "+name)


def load_source(panel):
    path=restoration.OUT/f"{panel}_restore.npz"
    restoration.feedback.clamp.base.checked_source(path,read(restoration.OUT/"run.json")["hashes"])
    with np.load(path) as z:
        ids,cells,f,prefix=[z[k] for k in ("histories","targets","handoff_ligand","prior_bands")]
        assert np.array_equal(z["hours"],HOURS)
        native=z["state"]
        checkpoint=native[0].copy()
    design=read(PIN)
    lookup={(int(h),int(c)):j for j,(h,c) in enumerate(zip(ids,cells,strict=True))}
    assert len(lookup)==len(ids)==235
    assert set(lookup)=={(int(h),c) for h,cs in design["cells"].items() for c in cs}
    groups={int(h):[lookup[int(h),c] for c in cs] for h,cs in design["cells"].items()}
    return ids,cells,f,prefix,native,checkpoint,groups


def indices(groups,switcher,retainers):
    a,b=[],[]
    for h in retainers:
        left,right=groups[switcher],groups[h]
        for j in range(max(len(left),len(right))):
            a.append(left[j%len(left)])
            b.append(right[j%len(right)])
    return np.array(a),np.array(b)


def simulate(job):
    panel,switcher,retainers=job
    ids,cells,ligand,prefix,native,checkpoint,groups=load_source(panel)
    if switcher is None:
        states=donors=np.arange(len(ids))
        name=f"{panel}_native"
    else:
        a,b=indices(groups,switcher,retainers)
        states,donors=np.r_[a,b],np.r_[b,a]
        name=f"{panel}_{switcher}_{retainers[0]}"
    x0=checkpoint[states]
    f=ligand[donors,None]
    history=prefix[:,states]
    assert np.all(restoration.labels(x0)==2) and np.all(history==2)
    method="RK45" if panel=="rk45" else "DOP853"
    def rhs(t,x):
        if panel=="rk45":
            return restoration.feedback.independent_rates(x,f,1.,0.)
        return model.target_rhs(x,f)
    x=model.solve(x0,rhs,method,model.GRID[restoration.SWITCH:])
    assert np.array_equal(x[0],x0) and x[...,3].max()<=1+1e-8
    derivative=rhs(0,x)/p.BOUNDS
    assert np.isfinite(derivative).all()
    band=restoration.labels(x)
    events,_=restoration.events(x,derivative,history)
    extras={}
    if switcher is None:
        err=float(np.max(abs(x-native)/p.BOUNDS))
        assert err<1e-5 and np.array_equal(band,restoration.labels(native))
        extras["native_error"]=err
    # Keep all event data; full trajectories can be regenerated from the frozen inputs.
    p.save(OUT/f"{name}.npz",state_history=ids[states],state_cell=cells[states],
           ligand_history=ids[donors],ligand_cell=cells[donors],ligand=f[:,0],
           checkpoint=x0,endpoint=x[-1],end_rate=derivative[-1],bands=band,
           endpoint_window=band[-restoration.WINDOW:],**events,**extras)


def jobs_for(design):
    jobs=[]
    for panel in PANELS:
        jobs.append((panel,None,[]))
        for h in design["switchers"]:
            controls=design["retainers"]
            # Bound memory in the hourly trajectory solves.
            jobs.extend((panel,h,controls[i:i+12]) for i in range(0,len(controls),12))
    return jobs


def run():
    verify()
    OUT.mkdir(parents=True,exist_ok=True)
    token=OUT/"registration.sha256"
    if token.exists() and token.read_text().strip()!=p.digest(PIN):
        raise ValueError("Output registration mismatch")
    token.write_text(p.digest(PIN)+"\n")
    jobs=jobs_for(read(PIN))
    with ProcessPoolExecutor(max_workers=4) as pool:
        list(pool.map(simulate,jobs))
    names=[f"{panel}_native.npz" if h is None else f"{panel}_{h}_{ctrl[0]}.npz" for panel,h,ctrl in jobs]
    p.write_json(OUT/"run.json",dict(registration=p.digest(PIN),
                       hashes={name:p.digest(OUT/name) for name in names}))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action",choices=("register","run"))
    {"register":register,"run":run}[parser.parse_args().action]()
