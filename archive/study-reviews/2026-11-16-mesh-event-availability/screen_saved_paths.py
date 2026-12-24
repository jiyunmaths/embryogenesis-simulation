"""Assess availability of event enclosures on saved bonded midpoint paths.

This is a sampled-data/availability diagnostic, not a continuous-time audit.
Inputs are read-only; the report is written next to this script.
"""
import hashlib
import json
from pathlib import Path
import numpy as np
from embryo.contact_event_certification import screen_downward_event

ROOT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/deformable-gap-midpoint-v1')
OUT = Path(__file__).with_name('screen_saved_paths.json')


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run():
    cases = []
    chosen = None
    for load in (0, 1):
        for n in (16, 32):
            for clock in (8192, 16384, 32768):
                path = ROOT / f'load{load}_n{n}_dt{clock}.npz'
                with np.load(path, allow_pickle=False) as z:
                    t = z['time']; reaction = z['reaction']; mid = z['mid_reaction']
                    assert len(t) == len(reaction) == len(mid) + 1
                    assert np.all(np.diff(t) > 0)
                    assert np.isfinite(reaction).all() and np.isfinite(mid).all()
                    # With no validated continuous f or enclosure, the helper
                    # must refuse to certify each actual mesh step.
                    result = [screen_downward_event(lambda _: float('nan'), float(a), float(b), None)
                              for a, b in zip(t[:-1], t[1:])]
                    assert all(r.status == 'unresolved' and r.reason == 'no validated interval enclosure' for r in result)
                    cases.append(dict(case=path.stem, sha256=sha(path), steps=len(mid),
                                      endpoint_min=float(reaction.min()), midpoint_min=float(mid.min()),
                                      unresolved=len(result)))
                    if load == 1 and n == 16 and clock == 8192:
                        i = int(np.argmin(mid)); chosen = [float(reaction[i]), float(mid[i]), float(reaction[i+1])]
    # These smooth scalar curves reproduce one actual step's endpoint and
    # midpoint samples. The second has a hidden negative value at u=1/4.
    # They are counterexamples about sampling, NOT solutions of mesh mechanics.
    y0, ym, y1 = chosen
    def quadratic(u):
        return y0*2*(u-.5)*(u-1) - 4*ym*u*(u-1) + y1*2*u*(u-.5)
    def bump(u):
        return u*u*(u-.5)**2*(u-1)**2
    coeff = (quadratic(.25)+1) / bump(.25)
    def hidden(u):
        return quadratic(u)-coeff*bump(u)
    assert all(abs(hidden(u)-v) < 1e-12 for u,v in ((0,y0),(.5,ym),(1,y1)))
    assert hidden(.25) < 0
    out = dict(scope='availability only; no continuous mesh trajectory certification',
               cases=cases, total_steps=sum(c['steps'] for c in cases),
               unresolved=sum(c['unresolved'] for c in cases),
               sampled_minimum=min(min(c['endpoint_min'],c['midpoint_min']) for c in cases),
               sampling_counterexample=dict(samples=chosen, hidden_quarter=hidden(.25),
                   interpretation='alternative smooth scalar interpolant, not a mechanics trajectory'))
    OUT.write_text(json.dumps(out, indent=2)+'\n')
    print(json.dumps(out, indent=2))


if __name__ == '__main__':
    run()
