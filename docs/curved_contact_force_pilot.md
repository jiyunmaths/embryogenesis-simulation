# Exploratory force-driven bonded-doublet pilot

This pilot asks whether the existing free-vertex mechanics can substantially
reduce a bonded interface under a deliberately large contact tension, and
where its present quality guards stop the trajectory. It is a diagnostic of a
fixed-topology model, not a test of contact loss or creation. No outcome is
required or assumed, and a partial path remains a valid recorded outcome.

Use the same initial cap mesh for four paths: pre-scaling contact radius
`a = 0.6`, six polar rings and 24 azimuth segments. The existing initializer
uniformly rescales the mesh so each cell's discrete volume is `4π/3`; thus the
actual mesh contact radius is not exactly 0.6. The two conditions set free
surface tension to 1, contact tension to 1.2 (control) or 2.4 (high), and
mobility to 0.05. The high condition exceeds twice the free-surface tension;
this is an intentionally extreme diagnostic, not an experimentally calibrated
value. Each condition uses maximum timesteps 0.02 and 0.01, duration 20 and
sample interval 0.25. No physical time or force units are assigned.

The budgeted existing free-vertex solver uses its unchanged volume constraint,
line search and energy accounting. Triangle-quality, scaled-area, scaled-edge
minimum guards are 0.05, 1e-10, 1e-8. Store every accepted internal vertex
state and every accepted or rejected attempt, with a 5,000-step limit and at
most two single-thread workers. Each case appends the initial state and every
accepted state, diagnostic and preceding attempts to a checksummed journal,
flushing after each record. A graceful stop adds a final record with the
remaining attempts; a truncated final record after external termination is
detectable, and earlier complete journal records can be recovered. Flushing
protects against ordinary process termination, not an operating-system or
hardware failure; an accepted step is recoverable only after its journal write.
The final compressed NPZ retains the full in-memory path on normal or handled
failure. The
pilot also stops after recording an accepted step below 1e-8; that is reported
as a partial trajectory, not completion. The solver's existing integration
clock and endpoint behavior are retained; this
pilot does not qualify the exact-clock integrator. A failed integration saves
the exception's complete partial payload, including last valid vertices,
internal states, samples, and attempt diagnostics. Samples are observations,
not independent histories. Source and protocol hashes are recorded before
and after; outputs require a previously nonexistent directory.

Before the full pilot, a 0.5-unit smoke run completed at both tensions and
both timestep ceilings. This checks startup only; it is not a blind pilot.

There is no remeshing, attachment, detachment, topology surgery, collision
check, or separation law. The bond cannot disappear in this representation.
Reported interface reduction, guard failure, energy and volume diagnostics
are exploratory findings, not numerical qualification, an embryo prediction,
or evidence of successful contact creation/loss.

Example (two single-thread CPU workers):

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 PYTHONPATH=. \
  python benchmarks/curved_contact_force_pilot.py \
  --output /mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/curved-contact-force-pilot-v1 \
  --workers 2
```
