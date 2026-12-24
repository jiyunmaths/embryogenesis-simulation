"""Perturb only the GATA6 self-activation term in previously ligand-clamped cells."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

from benchmarks.stage_response import handoff_ligand_clamp as clamp

p,model=clamp.p,clamp.model
read=clamp.read
CUT=clamp.base.CUT["NANOG"]
HOURS=np.arange(CUT,clamp.base.LAST+1)
STUDY="2026-11-25-clamped-gata6-self-activation"
PIN=p.ROOT/"archive/study-launches"/STUDY/"registration.json"
REVIEW=p.ROOT/"archive/study-reviews"/STUDY
OUT=clamp.OUT.parent/"clamped-gata6-self-activation-v1"
GAINS=(1.,.99,.975,.95,.90,.75,.50,0.)
ARMS=[("intact",1.)]+[(kind,w) for kind in ("direct","matched") for w in GAINS[1:]]
PANELS=("fine","rk45","coarse")


def register():
    clamp.verify()
    assert read(clamp.OUT/"run.json")["registration"]==p.digest(clamp.PIN)
    paths=[Path(__file__),p.ROOT/"docs/clamped_gata6_self_activation_protocol.md",clamp.PIN,
           clamp.OUT/"run.json",clamp.REVIEW/"assessment.json",Path(model.__file__),Path(model.nf.__file__)]
    p.write_json(PIN,dict(utc=datetime.now(timezone.utc).isoformat(),arms=ARMS,panels=PANELS,
                          cut=CUT,hashes={str(path):p.digest(path) for path in paths}))


def verify():
    clamp.verify()
    for name,digest in read(PIN)["hashes"].items():
        if p.digest(Path(name))!=digest:
            raise ValueError(f"Changed registered input: {name}")


def source(panel):
    label={"fine":"fine_focal","rk45":"fine_tissue","coarse":"coarse_focal"}[panel]
    hashes=read(clamp.OUT/"run.json")["hashes"]
    ids,cells,states,ligands=[],[],[],[]
    files=sorted(clamp.OUT.glob(f"NANOG_{label}_*.npz"))
    for path in files:
        clamp.base.checked_source(path,hashes)
        with np.load(path) as z:
            assert np.array_equal(HOURS,z["hours"])
            ids.extend(z["histories"].tolist())
            cells.extend(z["targets"].tolist())
            states.append(z["state"][0])
            ligands.append(z["handoff_ligand"])
    assert len(set(zip(ids,cells,strict=True)))==len(ids)==235 and len(set(ids))==40
    return np.array(ids),np.array(cells),np.concatenate(states),np.concatenate(ligands),files


def activation(g):
    return model.nf.hill(g,p.P["Kag2"],p.P["s"])


def permissive(n):
    return 1-model.nf.hill(n,p.P["Kig"],p.P["q"])


def rates(x,f,gain,anchor):
    v=model.target_rhs(x,f)
    v[...,0]+=(1-gain)*p.P["vsg2"]*(anchor-activation(x[...,0]))*permissive(x[...,1])
    return v


def independent_rates(x,f,gain,anchor):
    # Rescale the coefficient directly, then add the G-independent drive if requested.
    parameters=dict(p.P,vsg2=gain*p.P["vsg2"])
    g,n,r,e=np.moveaxis(x,-1,0)
    pg,dg,pn,dn,pr,dr,de=model.nf.cell_terms(parameters,g,n,r,e,f)
    pg+=(1-gain)*p.P["vsg2"]*anchor*permissive(n)
    return np.stack((pg-dg,pn-dn,pr-dr,de),axis=-1)


def path_for(panel,kind,gain):
    return OUT/f"{panel}_{kind}_{round(gain*1000):04d}.npz"


def run_arm(job):
    panel,kind,gain,ids,cells,start,ligand,files=job
    anchor=activation(start[...,0]) if kind=="matched" else 0.
    f=ligand[:,None]
    method,fn=("RK45",independent_rates) if panel=="rk45" else ("DOP853",rates)
    native=model.target_rhs(start,f)
    right=fn(start,f,gain,anchor)
    np.testing.assert_allclose(rates(start,f,gain,anchor),independent_rates(start,f,gain,anchor),rtol=1e-12,atol=1e-13)
    np.testing.assert_array_equal(right[...,1:],native[...,1:])
    if kind!="direct":
        np.testing.assert_allclose(right,native,rtol=1e-12,atol=1e-13)
    x=model.solve(start,lambda t,y:fn(y,f,gain,anchor),method,model.GRID[CUT:])
    assert np.array_equal(x[0],start) and x[...,3].max()<=1+1e-8
    np.testing.assert_allclose(rates(x[::50],f,gain,anchor),independent_rates(x[::50],f,gain,anchor),
                               rtol=1e-11,atol=1e-13)
    anchor_error=0.
    if kind=="intact":
        j=0
        for path in files:
            with np.load(path) as z:
                n=len(z["targets"])
                anchor_error=max(anchor_error,float(np.max(abs(x[:,j:j+n]-z["state"])/p.BOUNDS)))
                j+=n
        assert anchor_error<1e-5 and j==len(cells)
    p.save(path_for(panel,kind,gain),state=x,histories=ids,targets=cells,handoff_ligand=ligand,
           hours=HOURS,intact_trace_error=anchor_error)


def run():
    verify()
    OUT.mkdir(parents=True,exist_ok=True)
    token=OUT/"registration.sha256"
    if token.exists() and token.read_text().strip()!=p.digest(PIN):
        raise ValueError("Output directory belongs to another registration")
    token.write_text(p.digest(PIN)+"\n")
    jobs=[]
    for panel in PANELS:
        inputs=source(panel)
        jobs.extend((panel,kind,gain,*inputs) for kind,gain in ARMS)
    with ProcessPoolExecutor(max_workers=5) as pool:
        list(pool.map(run_arm,jobs))
    p.write_json(OUT/"run.json",dict(registration=p.digest(PIN),
                hashes={fn.name:p.digest(fn) for fn in sorted(OUT.glob("*.npz"))}))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action",choices=("register","run"))
    {"register":register,"run":run}[parser.parse_args().action]()
