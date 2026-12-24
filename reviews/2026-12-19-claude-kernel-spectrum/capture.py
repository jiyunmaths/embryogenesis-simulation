"""Capture the live ligand network at target cell counts during a frozen-configuration run.

Reads nothing registered and writes nothing into any study folder: the run goes to the
scratch directory and the captured matrices to this review folder.  Each capture is
written as it happens, so stopping the run early still leaves the earlier cell counts.
"""
import sys
from pathlib import Path

import numpy as np

from benchmarks import coupled_lead_confirmation as clc
from benchmarks import explore_retention as x
from benchmarks import half_dose as hd

HERE = Path(__file__).resolve().parent
SCRATCH = Path('/tmp/claude-1000/s/989902485368/scratchpad/kernel-spectrum')
TARGETS = (8, 16, 32, 48, 64)
SEED, END = 1502, 17.0


def grab(net, t, n):
    """Everything the quasi-steady kernel needs, copied out of the live network."""
    d = dict(t=float(t), n=int(n), kind=type(net).__name__, m=int(net.m),
             capacities=np.asarray(net.capacities, float).copy(),
             bulk_decay=np.asarray(net.bulk_decay, float).copy(),
             uptake=np.asarray(net.uptake, float).copy(),
             secretion=np.asarray(net.secretion, float).copy(),
             volumes=np.asarray(net.volumes, float).copy(),
             laplacian=np.asarray(net.laplacian, float).copy(),
             conductance=np.asarray(net.conductance, float).copy(),
             length_squared=float(net.length_squared),
             sites=np.asarray(net.sites, int).copy(),
             receptor=np.asarray(net.receptor, float).copy(),
             tau_f=float(net.parameters['tau_f']),
             tau_g=float(net.parameters['tau_g']),
             gene_rate_scale=float(getattr(net, 'gene_rate_scale', 1.)),
             gain=np.asarray(getattr(net, 'gain', 1.), float))
    for name in ('sense', 'route'):                 # RoutedNetwork only
        if hasattr(net, name):
            d[name] = np.asarray(getattr(net, name), float).copy()
    return d


Base = x.ExploreCavity                              # bound before the swap, so super() cannot recurse


class CaptureCavity(Base):
    seen = set()

    def grn_step(self, vols, rates, g, capacity, amounts, reaction, t, dt, clock):
        out = super().grn_step(vols, rates, g, capacity, amounts, reaction, t, dt, clock)
        n = len(vols)
        if n in TARGETS and n not in CaptureCavity.seen:
            CaptureCavity.seen.add(n)
            d = grab(out[0], t, n)
            np.savez(HERE / f'net-{n:03d}.npz', **d)
            print(f'captured n={n} at t={t:.4f}  kind={d["kind"]} m={d["m"]} '
                  f'sense={"yes" if "sense" in d else "no"}', flush=True)
        return out


if __name__ == '__main__':
    end = float(sys.argv[1]) if len(sys.argv) > 1 else END
    x.ExploreCavity, x.OUT = CaptureCavity, SCRATCH
    opt = dict(clc.options('control'), dt=hd.STEP)
    print(f'frozen control, seed {SEED}, dt {opt["dt"]}, end {end}, targets {TARGETS}', flush=True)
    x.run_one(dict(batch='runs', arm='capture', seed=SEED, end=end, opt=opt, max_wall=None))
    print('run finished; captured:', sorted(CaptureCavity.seen), flush=True)
