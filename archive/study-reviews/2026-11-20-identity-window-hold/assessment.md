# Independent saved-trajectory audit: identity-window-hold-v1

20 November 2026. `recount.py` reads the 72 saved trajectories and the
original case summary without changing either. It recomputes the registered
readouts and source-inclusive ligand balance, evaluates full finite-difference
Jacobians, and records per-file SHA-256 hashes in `recount.json`.

**Provenance limit:** all nine *listed* launch hashes match the current files,
but the registration omitted the transitive model dependency
`embryo/tristable.py`, Python and numerical-library versions, and hashes of
the produced trajectory files. Therefore these matching pins cannot establish
that every dependency at launch was the same as the current one, nor that the
saved outputs have been immutable since launch. The hashes recorded here
establish a reference only from the time of this audit.

## Completeness and conserved amount

- All 72 expected combinations of three holds, two contexts, six profiles
  and two solvers occur once; each recorded solver success. Each saved array
  contains t=0,5,...,500 before the perturbation, t=500 after it, and
  t=505,510,...,3000. The starting arrays and the declared receptor-only
  perturbation reconstruct exactly. Saved arrays are finite; sampled cell
  and ligand concentrations are nonnegative, and cells satisfy their declared
  upper bounds. These are sampled checks, not checks of solver-internal steps.
- For saved samples, the residual is
  `M(t)-M(0)-P(t)+D(t)-16*integral_0^t u(s)ds`, where `M=16F` in the
  shared pool and `M=sum_i F_i` in the ring; P and D are saved cumulative
  production and degradation. The external source integral is reconstructed
  analytically from the ramp and hold. The maximum absolute residual across
  all paths and times is **7.14e-10**; the maximum of its absolute value
  divided at each time by `max(abs(M),abs(P),abs(D),16*integral(u),1)` is
  **2.63e-10**. This uses the solver's saved P and D channels and is not an
  independently reintegrated production/loss quadrature. No acceptance
  threshold for this residual was preregistered.
- Summary counts and fitted rates were reproduced from arrays for all 72
  cases. The sampled fit risk set is the registered time interval and
  contrast range; the resulting points per case are saved in `recount.json`.

## Outcome and solver dependence

The preregistered rule detects a G-versus-N mixture in **0/72** cases. At
the shared-pool hold 0.00516, the deliberately spatial alternating and long
seeds each yield nonzero endpoint contrasts with both solvers: approximately
0.7855 and 0.7369, respectively. For these four signed profiles the final
physical-state discrepancy between BDF and Radau is at most 5.4e-15.

The `common` perturbation moves every receptor by the same amount and is not
a spatial seed. Both `uniform` and `common` runs at this shared-pool hold
have final contrast 0 in Radau and 0.7085 in BDF. Their maximum individual
physical-state endpoint discrepancy is 1.3568, although both give the same
registered G/N counts. Agreement of that coarse classifier does not imply
agreement of the spatial outcomes. Thus the earlier phrase “every seeded
case splits” must exclude the common profile, and the exactly uniform
preparation is not solver-independent evidence of spontaneous patterning.
The study used one prescribed perturbation amplitude (1e-4 of receptor)
and signed spatial profiles, not a distribution of biological noise;
its sensitivity to realistic noise amplitudes has not been established.

The split is a post-hoc G-high versus coexpressing description under a
continuously held, externally selected source; it is not a demonstrated
N-dominant fate, identity memory, or autonomy from the shared ligand.

## Independently differenced local stability

At the fixed hold 0.00516, central finite differences of the complete
physical-state equations agree with the supplied analytic Jacobian to
2.33e-10 in maximum entrywise absolute error or better. The largest real
parts of their eigenvalues are:

| Sampled state | Time | Largest real part | Max physical RHS |
| --- | ---: | ---: | ---: |
| Shared, alternating-plus, Radau | 3000 | -0.06379 | 1.39e-17 |
| Shared, uniform, Radau | 3000 | +0.02385 | 6.08e-18 |
| Ring, alternating-plus, Radau | 3000 | -0.01329 | 5.21e-18 |
| Shared, uniform, Radau, before seed | 500 | +0.02441 | 2.58e-5 |

The near-zero endpoint residuals and full Jacobians support the reported
local stability of these particular held-source endpoint states. The t=500
state is not exactly stationary; its instantaneous eigenvalue alone is not
a finite-time amplification guarantee. These checks do not establish global
basins, the stability of every endpoint, finite-amplitude robustness, or
what happens when the source is removed.

## Reproduction

From the repository root, using the same accessible drive:

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=. \
  /home/sji/miniforge3/envs/deeplearning/bin/python \
  archive/study-reviews/2026-11-20-identity-window-hold/recount.py
```

This uses the *current* scientific dependencies, subject to the provenance
limitation above. It prints fresh JSON to stdout and does not modify study
data. The archived `recount.json` is the audit's first completed result.
