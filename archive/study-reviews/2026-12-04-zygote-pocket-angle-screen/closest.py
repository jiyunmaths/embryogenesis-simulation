"""Quantify the closest screened pair and the geometric opening deficit."""
from concurrent.futures import ProcessPoolExecutor
import json
from unittest.mock import patch

import numpy as np
from scipy.optimize import brentq

from prepare import HERE, SEEDS, load
import screen


class Approach(screen.SlitLedger):
    def __init__(self, model):
        super().__init__(model)
        self.approach = None

    def step(self, frame, g, v, width, area, slit, t, step):
        before = self.best_gap
        value = super().step(frame,g,v,width,area,slit,t,step)
        if self.best_gap is not None and (before is None or self.best_gap>before):
            wet = (v[g.edge]>=self.model.WET).all(axis=1)
            rad = g.radius(v)[g.edge[wet]]
            offset = g.d[wet]
            half = np.sqrt(np.maximum(0.,rad**2-offset**2))
            hi = np.minimum(g.length[wet],np.min(g.z[wet]+half,axis=1))
            lo = np.maximum(0.,np.max(g.z[wet]-half,axis=1))
            overlap = np.minimum(np.min(rad-offset,axis=1),hi-lo)
            e = np.flatnonzero(wet)[overlap.argmax()]
            i = g.edge[e]
            self.approach = dict(t=t, contacts=[g.pairs[k] for k in i], water=v[i].tolist(),
                                 radius=g.radius(v)[i], z=g.z[e], d=g.d[e], length=float(g.length[e]),
                                 clearance=g.clearance(g.radius(v))[i].tolist(),
                                 signed_margin=float(overlap.max()))
        return value


def required_lift(angle, snapshot):
    # The same tangent continuation outside the cap rim used in history
    # 1311's reduced neck diagnostic. This is a geometrical lower bound.
    theta = np.deg2rad(angle)
    r,z,d,L = (snapshot[k] for k in ("radius","z","d","length"))
    cap = np.tan(theta/2)
    sphere = r*(1+cap**2)/(2*cap)
    shift = sphere-cap*r
    q,w = np.polynomial.legendre.leggauss(64)

    def measure(lift):
        radius = r+lift/(2*np.tan(theta))
        half = np.sqrt(np.maximum(0.,radius**2-d**2))
        lo = max(0.,max(z-half))
        hi = min(L,min(z+half))
        if hi<=lo or np.any(radius<=d):
            return 0.,0.
        x = (lo+hi)/2 + (hi-lo)/2*q
        radial = np.sqrt((x[:,None]-z)**2+d**2)
        h = 2*(np.sqrt(np.maximum(0.,sphere**2-radial**2))-shift)
        signed = np.where(radial<=r,h,2*np.tan(theta)*(r-radial))
        section = np.maximum(0.,np.min(signed+lift,axis=1))
        return hi-lo,float((hi-lo)/2*(w@section))

    def gate(lift):
        width,area = measure(lift)
        return min(width/screen.WIDTH,area/screen.AREA)-1

    if gate(.3)<=0.:
        return None
    lift = brentq(gate,0.,.3,xtol=1e-13) if gate(0.)<0 else 0.
    width,area = measure(lift)
    return dict(uniform_gap_increase=float(lift),width=float(width),area=float(area),
                conservative_pair_clearance=float(min(snapshot["clearance"])-lift/2))


def job(r):
    model, geom = load()
    h,a,w,phase = (r[k] for k in ("seed","angle","slack","phase"))
    screen.params(model,geom,a,w)
    stream = screen.snapshots(geom,h)
    captured = []

    def build(m):
        ledger = Approach(m)
        captured.append(ledger)
        return ledger

    with patch.object(screen,"SlitLedger",build):
        ans = screen.run(model,geom,h,a,w,phase,r["dt"],stream)
    x = captured[0].approach
    np.testing.assert_allclose(ans["best_footprint_margin"],r["best_footprint_margin"],atol=1e-12)
    now = required_lift(a,x)
    for name in ("radius","z","d"):
        x[name] = x[name].tolist()
    return dict(seed=h,angle=a,slack=w,phase=phase,closest=x,threshold_opening=now)


def main():
    all_rows = json.loads((HERE/"screen_refined.json").read_text())
    groups = [[r for r in all_rows if r["seed"]==h and r["phase"]==phase and r["best_footprint_margin"] is not None]
              for h in SEEDS for phase in ("18","24","replay")]
    best = [max(rows,key=lambda r:(r["best_footprint_margin"],-r["slack"])) for rows in groups]
    with ProcessPoolExecutor(max_workers=6) as pool:
        records = list(pool.map(job,best))
    screen.save(HERE/"closest_approaches.json",records)


if __name__=="__main__":
    main()
