"""Measure hourly settlement after the two established whole-to-single handoffs."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline

from benchmarks.stage_response import withdrawal_handoff_hourly as previous
from benchmarks.stage_response.fresh_reverse_pulse_score import classify

parent, p = previous.parent, previous.p
CUT = {"NANOG":160, "GATA6":125}
STUDY = "2026-11-25-post-handoff-settling"
OUT = previous.OUT.parent / "post-handoff-settling-v1"
PIN = p.ROOT / "archive/study-launches" / STUDY / "registration.json"
REVIEW = p.ROOT / "archive/study-reviews" / STUDY
PANELS = ("fine_focal","fine_tissue","coarse_focal")
LAST = previous.HORIZONS[-1]
WINDOW = 25


def register():
    previous.verify()
    assert previous.read(previous.OUT/"run.json")["registration"]==p.digest(previous.PIN)
    assert all(v["passed"] for v in previous.read(previous.REVIEW/"tissue_audit.json").values())
    paths = [Path(__file__),p.ROOT/"docs/post_handoff_settling_protocol.md",
             previous.PIN,previous.OUT/"run.json",parent.OUT/"run.json",
             previous.REVIEW/"assessment.json",previous.REVIEW/"tissue_audit.json"]
    p.write_json(PIN,dict(utc=datetime.now(timezone.utc).isoformat(),handoffs=CUT,panels=PANELS,
                          hours_after_withdrawal_end=LAST,hashes={str(v):p.digest(v) for v in paths}))


def verify():
    previous.verify()
    for filename,digest in previous.read(PIN)["hashes"].items():
        if p.digest(Path(filename))!=digest:
            raise ValueError("Changed registered input "+filename)


def tissue_trace(start, cells, signals, cut):
    # Only the target receptor senses the replay. Its neighbors sense their own tissue pool.
    nt = len(cells)
    interp = CubicSpline(parent.GRID,signals,axis=0,extrapolate=False)
    target = np.repeat(cells,2)
    batch = np.arange(2*nt)
    def rhs(t,state,donor):
        flat = state.reshape(-1,65)
        cue = np.broadcast_to(flat[:,-1,None],(len(flat),p.CELLS)).copy()
        cue[batch,target] = np.repeat(interp(t)[:,donor],2)
        return p.rhs(flat,(1.,1.),cue).reshape(state.shape)
    x = parent.solve(start,lambda t,y:rhs(t,y,1),"RK45",parent.GRID[[0,cut]])[-1]
    result = []
    # Limit peak memory. Only retain the focal trajectory after each block.
    for left in range(cut,LAST,128):
        right = min(left+128,LAST)
        y = parent.solve(x,lambda t,state:rhs(t,state,0),"RK45",parent.GRID[left:right+1])
        focal = y[...,:64].reshape(len(y),nt,2,16,4)[:,np.arange(nt),:,cells,:].swapaxes(0,1)
        result.append((focal if left==cut else focal[1:]).copy())
        x = y[-1].copy()
    return np.concatenate(result)


def checked_source(path,hashes):
    if hashes[path.name]!=p.digest(path):
        raise ValueError("Changed source "+str(path))


def simulate(job):
    origin,panel,stem,ids,cells,start,signals = job
    cut = CUT[origin]
    if panel=="fine_tissue":
        x = tissue_trace(start,cells,signals,cut)
    else:
        path = parent.OUT/f"{origin}_{stem}.npz"
        checked_source(path,previous.read(parent.OUT/"run.json")["hashes"])
        with np.load(path) as z:
            assert np.array_equal(ids,z["histories"]) and np.array_equal(cells,z["targets"])
            prefix = z["trace"][cut,:,:,1,:]
        interp = CubicSpline(parent.GRID,signals[:,:,0],axis=0,extrapolate=False)
        x = parent.solve(prefix,lambda t,y:parent.target_rhs(y,interp(t)[:,None]),"DOP853",parent.GRID[cut:])
    assert x.shape==(LAST-cut+1,len(ids),2,4) and x[...,3].max()<1+1e-8
    rates = parent.target_rhs(x,signals[cut:,:,0,None])/p.BOUNDS
    if not np.isfinite(rates).all():
        raise ValueError("Nonfinite rate")
    band = parent.nf.activity_bands(x[...,0],x[...,1],p.BOUNDS)
    anchor = previous.OUT/f"{origin}_sharp_{stem}.npz"
    checked_source(anchor,previous.read(previous.OUT/"run.json")["hashes"])
    lane = cut-previous.HOURS[0]
    times = np.array(previous.HORIZONS)-cut
    with np.load(anchor) as z:
        assert np.array_equal(ids,z["histories"]) and np.array_equal(cells,z["targets"])
        difference = float(np.max(abs(x[times]-z["ends"][...,lane,:])/p.BOUNDS))
        expected,drift = z["tails"][...,lane],z["drift"][...,lane]
        assert difference<1e-5
        for k,idx in enumerate(times):
            actual = band[idx-WINDOW+1:idx+1]
            assert np.array_equal(actual,expected[k])
            assert np.array_equal(classify(actual,np.max(abs(rates[idx]),axis=-1)),classify(expected[k],drift[k]))
    p.save(OUT/f"{origin}_{panel}_{stem}.npz",histories=ids,targets=cells,state=x,normalized_rate=rates,
           hours=np.arange(cut,LAST+1),anchor_error=difference)


def run():
    verify()
    previous.segments.verify()
    OUT.mkdir(parents=True,exist_ok=True)
    token = OUT/"registration.sha256"
    if token.exists() and token.read_text().strip()!=p.digest(PIN):
        raise ValueError("Existing output belongs to a different registration")
    token.write_text(p.digest(PIN)+"\n")
    jobs=[]
    for origin in CUT:
        for clock in ("fine","coarse"):
            for stem,ids,cells,x,signals,*_ in parent.chunks(origin,clock,"DOP853"):
                for panel in PANELS:
                    if panel.startswith(clock):
                        jobs.append((origin,panel,stem,ids,cells,x,signals))
    with ProcessPoolExecutor(max_workers=5) as pool:
        list(pool.map(simulate,jobs))
    p.write_json(OUT/"run.json",dict(registration=p.digest(PIN),
                hashes={f.name:p.digest(f) for f in sorted(OUT.glob("*.npz"))}))


def event_offsets(state, rates, target_class):
    """Hours from handoff. A value of -1 denotes censoring or an absent event."""
    inside = parent.nf.activity_bands(state[...,0],state[...,1],p.BOUNDS)==target_class
    both_in = inside.all(axis=2)
    last_bad = np.maximum.accumulate(np.where(both_in,-1,np.arange(len(state))[:,None]),axis=0)
    age = np.arange(len(state))[:,None]
    window_ok = age-last_bad>=WINDOW
    small_rate = np.max(abs(rates),axis=(2,3))<1e-6
    qualified = window_ok & small_rate
    def first(mask):
        return np.where(mask.any(axis=0),mask.argmax(axis=0),-1)
    def persistent(mask):
        return first(np.logical_and.accumulate(mask[::-1],axis=0)[::-1])
    return dict(entry=persistent(both_in), first=first(qualified), settled=persistent(qualified)), qualified


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action",choices=("register","run"))
    {"register":register,"run":run}[parser.parse_args().action]()
