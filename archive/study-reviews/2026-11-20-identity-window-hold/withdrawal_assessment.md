# Independent audit: window-withdrawal-v1

20 November 2026. `withdrawal_recount.py` independently reads all saved
arrays, case summaries and provenance, reconstructs parent transfers,
applied perturbations, ligand balance, endpoint labels and solver-paired
paths, and compares each source-removal case with its matched held-source
sham. The machine-readable output is `withdrawal_recount.json`.

## Completeness and numerical checks

- All 72 prescribed paths have the correct complete 241-sample time grid,
  finite arrays, valid recorded case hashes and exactly reconstructed
  initial states, including retained ligand and reset counters. All inputs
  and source files match the before/after pins recorded for this run, and
  match their current hashes. The original parent study's missing
  `tristable.py`, library-version and output pins still limit retrospective
  provenance, as described in `assessment.md`.
- The maximum BDF/Radau normalized physical path difference is **5.741e-9**
  against the registered 1e-6 limit. Endpoint marker labels agree at both
  requested times for every matched solver pair. Recomputed labels, per-cell
  values and original-group retention counts agree with saved readouts.
- The largest normalized source-inclusive ligand-budget residual is
  **8.220e-10**, below but close to the 1e-9 registered limit. The recount
  independently reconstructs the analytical source integral and balances
  the saved cumulative production/loss channels. It does not independently
  reintegrate those channels. A stronger claim about precision would require
  a dedicated tighter-tolerance/budget audit rather than extra digits.
- All saved physical states are nonnegative and inside the explicitly
  source-adjusted box. Positivity, behavior between samples and exact
  continuous-time event crossings are not independently certified.

## What survived source removal

At both t=600 and t=1200, across abrupt and 100-unit ramped source removal,
both solvers and all sham/1% perturbation conditions, every original
G-high cell retains that descriptive label. Every initially coexpressing
cell leaves the original coexpressing box and becomes N-dominant by the
previously declared `N-G>0.5` rule. The held-source sham instead retains
both original descriptive groups. Thus **the initial G-high/coexpressing
division does not persist unchanged**, but a G-versus-N chemical contrast
persists after external-source removal.

The alternating profiles finish with 8 G and 8 N by the original rule;
the long profiles finish with 5 G and 11 N. For the Radau sham, alternating
cells end at approximately `(G,N)=(1.965,0.085)` or `(0.00445,1.843)`,
with shared ligand 0.06586; long-profile cells end near `(2.082,0.0376)`
or `(0.01426,1.831)`, with ligand 0.08826. These four signed profiles are
constructed on one fixed network, not four independently developed embryos.
The imposed perturbations are small, uniform 1% state changes; they do not
establish response to a stronger opposing developmental instruction.

## Endpoint local stability

Central differences of the full coupled physical RHS, evaluated at source
zero and t=1200, give maximum real eigenvalues **-0.08644** for the
alternating mixed endpoint and **-0.10316** for the long mixed endpoint.
Maximum RHS residuals are 2.22e-16 and 4.44e-16; finite-difference and
analytic Jacobians agree within 4.19e-10 in maximum entrywise difference.
These are local stability checks for two specific source-free endpoints.
They support stable *network-supported* chemical contrast under the modeled
endogenous shared-pool dynamics. They do not establish that isolated cells
retain their states without ligand, that biological cell identity has
emerged, or that the outcome would hold after division or motion.

`withdrawal_endpoint_stability.py` reproduces these checks, including the
held-source alternating control. It verifies all follow-up launch pins and
the selected trajectory hashes, then saves the selected 65-variable states,
full 65-by-65 finite-difference and analytic matrices, and eigenvalues in
`withdrawal_endpoint_matrices.npz`. The companion
`withdrawal_endpoint_stability.json` records paths, input/source hashes,
the exact arms and sample time, finite-difference step (1e-6), RHS residuals,
eigenvalues and the matrix-file hash. The saved states exclude the two budget
counters, whose auxiliary zero modes are not physical perturbations. These
are local, current-code checks; they cannot repair the original parent
study's incomplete launch provenance.

## Reproduction

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=. \
  /home/sji/miniforge3/envs/deeplearning/bin/python \
  archive/study-reviews/2026-11-20-identity-window-hold/withdrawal_recount.py \
  /mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/identity-window-withdrawal-v1
```

This command prints JSON and does not mutate the study data.
