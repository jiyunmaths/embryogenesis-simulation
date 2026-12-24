"""Check for transient departures from double positivity at hourly resolution."""
import argparse
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

from benchmarks.stage_response import distant_state_recovery as s

PIN = s.LAUNCH/"hourly_rule.json"


def register():
    s.p.write_json(PIN,dict(utc=datetime.now(timezone.utc).isoformat(),
                    scope="All fine-input preconditioned states qualifying as settled double-positive, including shams.",
                    outcome="Any hourly reading outside the double-positive band, from restoration to the 1111-hour endpoint.",
                    hashes=s.hashes([s.PIN,Path(__file__)])))


def audit():
    s.parent.check(PIN)
    s.parent.check(s.FORECAST)
    s.parent.check(s.OUT/"run.json")
    with np.load(s.OUT/"forecast_fine.npz") as z:
        idx=np.flatnonzero(z["ready"]==2)
        x,f=z["x"][idx],z["ligand"][idx]
    with np.load(s.OUT/"outcomes_fine.npz") as z:
        final=z["marker"][idx]
        reference=z["endpoint"][idx]
    hours=np.arange(s.parent.END+1)
    exits,ends=[],[]
    for begin in range(0,len(idx),256):
        sl=slice(begin,begin+256)
        trace=s.model.solve(x[sl],lambda t,y:s.model.target_rhs(y,f[sl]),"DOP853",hours/s.p.CLOCK)
        bands=s.parent.restoration.labels(trace)
        assert (bands[0]==2).all()
        leave=bands!=2
        exits.append(np.where(leave.any(axis=0),leave.argmax(axis=0),-1))
        ends.append(trace[-1])
        rate=abs(s.model.target_rhs(trace[-1],f[sl])/s.p.BOUNDS).max(axis=1)
        np.testing.assert_array_equal(s.classify(bands[-25:],rate),final[sl])
    error=float(np.max(abs(np.concatenate(ends)-reference)/s.p.BOUNDS))
    if error>=1e-5:
        raise ValueError(f"Hourly endpoint discrepancy {error}")
    path=s.OUT/"hourly_fine.npz"
    s.p.save(path,index=idx,first_exit=np.concatenate(exits),endpoint_error=error)
    s.p.write_json(s.OUT/"hourly.json",dict(rule=s.p.digest(PIN),forecast=s.p.digest(s.FORECAST),
                    hashes=s.hashes([path,s.OUT/"run.json"])))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase",choices=("register","audit"))
    {"register":register,"audit":audit}[parser.parse_args().phase]()
