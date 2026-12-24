"""Exploratory (not registered): how often the body is nudged to the centre, and its depth per step."""
import json, sys
import numpy as np
from benchmarks import inner_cluster as icl
from benchmarks import control_split as cs
from embryo import reference_model as rm
from embryo import pocket_body as pb

seed, out = int(sys.argv[1]), sys.argv[2]


class Traced(icl.ClusterCavity):
    def __init__(self, *a, **k):
        super().__init__(*a, **k)
        self.trace = []

    def move(self, sites, volume, fit, current_affine, strain, contact, fluid, rho, pol, dt, dry_volume):
        before = self.surface_nudges
        rej = self.rejected_steps
        res = super().move(sites, volume, fit, current_affine, strain, contact, fluid, rho, pol, dt, dry_volume)
        if self.nb:
            n = len(sites)
            ff = self.full_fit
            b = int(np.argmax(self.body_water))
            depth = float(np.linalg.norm(ff["vol_ctrs"][n + b]) / ff["r_env"])
            self.trace.append(dict(t=float(self.lens_age), nudges=self.surface_nudges - before, rejected=self.rejected_steps - rej,
                                   depth=depth, water=float(self.body_water.sum()), inner=int((ff["walls"][:n] <= 1e-7).sum())))
        return res


import torch
torch.set_num_threads(1)
settings = dict(icl.CLOCKS['early'])
m = Traced(rm.params(seed, dt=icl.DT, end=icl.END, gradient_device=cs.device(), **settings), **icl.ARMS['base'])
r = m.run()
json.dump(dict(trace=m.trace, nudges=m.surface_nudges, rejected=m.rejected_steps), open(out, 'w'))
print('done', seed, m.surface_nudges, m.rejected_steps)
