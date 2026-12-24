# Memory-bounded recovery of the tiny-input experiment

Execution amendment, 30 October 2026. The [scientific design](fresh_regulatory_tiny_input.md)
and its 219 pinned files remain unchanged. The [interim review](fresh_regulatory_tiny_input_interim_review.md)
documents the global OOM kill, four completed integrations, and six missing cases.
This amendment changes output storage and scheduling only. It introduces no new
history, intervention, solver tolerance, maximum step, geometry sampling, or
acceptance threshold.

The first streaming validation also exposed a separate allocation problem in
the installed NumPy 2.4.0 build: repeated `np.diag(vector)` retained about 26 MB
per 10,000 calls in a standalone reproduction, even after garbage collection.
The reference constructs a Laplacian diagonal on every RHS/Jacobian call.
The [allocation probe](../archive/study-runs/2026-10-30-fresh-regulatory-tiny-input-recovery/memory-probe.json) records both constructions.
That validation was stopped and preserved as `validation-before-diagonal-fix`;
it was not accepted or used for science.

## Equivalent integration with bounded storage

The archived reference uses SciPy Radau or BDF with dense output for an entire
interdivision interval. It retains all accepted internal states and all step
interpolants. The new adapter uses the same SciPy solver classes, initial states,
right-hand side, Jacobian, scaled absolute tolerances and adaptive step settings.
It samples every native geometry time from the current step interpolant and
discards that interpolant afterwards. There is no integration restart at native
geometry knots and no geometry thinning.

The reference equation function is copied with its original bytecode and a
local NumPy namespace. Only zero-offset vector `diag` is substituted by a
zero-filled matrix with indexed diagonal assignment. The row sums and resulting
matrix are identical. This avoids the reproduced allocation retention without
changing equations, modifying pinned source, upgrading dependencies or replacing
NumPy globally. Tests compare RHS and Jacobian values exactly and check bounded
allocation across 10,000 substituted diagonal constructions. The full trajectory
validation includes this substitution as well as streaming output.

At an exact internal breakpoint, Radau uses the preceding interpolation interval
and BDF the following one, matching the original `OdeSolution` convention. The
last endpoint uses the last interval. Every initial and accepted internal state
is checked for finite positive chemical amounts. The ligand-budget residual is
reduced online using the original initial ligand amount and original denominator.
One worst-residual state is retained per epoch, preserving the maximum used by
the archived worker. Every native output is still checked by that worker.

Each epoch records the number of checked states, minimum amount, worst budget
residual and its state/time, solver counters, and an ordered SHA-256 digest of
the internal time/state sequence. Thus internal auditing is preserved without
retaining its entire time series. The code is in
[reference_streaming.py](../embryo/reference_streaming.py); the
[execution adapter](../archive/study-runs/2026-10-30-fresh-regulatory-tiny-input-recovery/worker.py)
calls the original scientific worker without modifying its source.

Storage is bounded with respect to the number of adaptive steps. It still scales
with the prescribed native geometry and output arrays. This is an output-memory
optimization, not a different solver or a GPU-backend qualification.

## Validation required before launch

Focused tests compare the full accepted internal trace, exact breakpoint output,
budget maximum, and solver counters with the archived dense-output implementation
for both Radau and BDF. An internal-negative-state test ensures that positive
native endpoints cannot hide a failed internal positivity check. A 31-division
synthetic test compares all native arrays, one-time impulse, samples and errors.
Recovery selection must preserve completed data and reject changed results or
an unexpected missing case.

Two full fine-geometry tighter tiny-input paths, one per solver, are rerun in
separate validation folders and compared with their already completed originals.
All native arrays, samples, impulse, counters and numerical checks must be
identical; peak resident memory must be below 8 GiB per validation worker. These
are execution checks on the same history, not additional scientific replicates.
The validation result and hashes are recorded in
[`validation.json`](../archive/study-runs/2026-10-30-fresh-regulatory-tiny-input-recovery/validation.json).
Neither old result is replaced.

## Exact recovery scope

Preserve the four completed new records and six reused baseline references.
Restart these six missing records from their original zygote initial states:

- Fine tiny-input Radau and BDF at rtol=1e-12.
- Refined tiny-input Radau and BDF at rtol=1e-12 and rtol=1e-13.

The four partial worker folders and stale status are archived, with hashes,
under data4 `fresh-regulatory-tiny-input/memory-recovery-20261030`. Their progress
is not a restartable chemical checkpoint. The original study protocol is retained
byte for byte. A separate recovery protocol pins the new adapter, validation,
tests, preserved results and interrupted records.

Use two single-thread CPU workers, each in a fresh process. The service has a
24 GiB aggregate RAM limit and no swap allowance; each worker has a 12 GiB virtual
address-space limit. Reaching a limit fails execution; it does not relax accuracy
or fall back to another numerical method. Workers report intra-epoch progress
and resident-memory peaks every approximately 30 seconds during long epochs.
This is a CPU reference replay of recorded moving feedback-off geometry; the
existing GPU simulator is unchanged.

## Completion and interpretation

After all six missing cases finish, verify the recovery provenance and internal
audit summaries, then run the original independent saved-array audit over all
sixteen records. Its 24 within-arm comparisons, aggregate geometry-clock checks,
event/budget/impulse reconstruction and registered sensitivity criteria remain
authoritative. A completed worker or successful execution amendment is not
scientific acceptance. The original baseline's cell-specific trajectory limitation
also remains in force. No next scientific study is automatically queued.
