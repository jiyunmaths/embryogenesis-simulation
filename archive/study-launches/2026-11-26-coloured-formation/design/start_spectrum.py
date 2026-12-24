"""Design analysis (deterministic, no noise, no outcome): relaxation rates at the start state.

For each kinetics, the homogeneous fixed point near the published start, and the eigenvalues of
(a) the homogeneous (cell + pool) Jacobian and (b) the one-cell Jacobian at fixed pool (the
antisymmetric directions in a large shared pool). The slowest decay rate against 1/tau_c
(tau_c = 2.248 units) says whether a cell sees the slow (low-frequency) part of coloured noise.
"""
import json
import numpy as np
from benchmarks.stage_response import commitment_speed as M
from benchmarks.stage_response import high_both_progenitor as H

TAU_C = 4.72/2.1
out = {}
for k in ('none', 'kin2x0.5', 'vsn1x2'):
    p, l = M.modify(M.factors(k))
    z = H.homogeneous_point(p, l, 0., np.r_[.96, 1.50, 3., .5, .0585])
    f = lambda y, z=z: H.drift(p, l, y[None, :], z['F'], 0., 1.)[0][0]
    J = H.numjac(f, z['state']); ev = np.linalg.eigvals(J)
    start = M.start_point()
    out[k] = dict(state=z['state'].tolist(), F=z['F'], residual=z['residual'],
                  same_as_published_start=bool(np.allclose(z['state'], start['state'], atol=1e-6)),
                  homogeneous_max_real=z['homogeneous_max_real'], cell_max_real=z['antisymmetric_max_real'],
                  cell_eigenvalues=sorted([[float(e.real), float(e.imag)] for e in ev]),
                  slowest_rate_times_tau_c=float(-max(ev.real)*TAU_C))
print(json.dumps(out, indent=1))
