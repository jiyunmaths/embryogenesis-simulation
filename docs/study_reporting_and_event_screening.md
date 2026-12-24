# Reporting and contact-event screening for new studies

New study runners can use `embryo.reporting.write_json(path, value)` and
`dumps_json(value)`. The helper recursively converts NumPy boolean, integer,
floating and array values into JSON values, including nested values. All object
keys must be strings. Non-finite numbers and unsupported types raise an error;
they are not silently converted to `null` or non-standard `NaN`/`Infinity`.
If a result is undefined, report an explicit `null` together with a reason and
a failed or unresolved gate. The writer validates the complete payload before
using a temporary file and atomic replacement, preserving an existing report
if encoding fails. Large trajectories belong in numerical arrays, with JSON
restricted to compact metadata and assessments. Pinned earlier producers and
their original reports remain unchanged.

## Empirical screening and continuous-time certification

For a bonded contact the signed reaction is the relevant release diagnostic;
for an open phase, inspect the gap and its direction of motion. In a new
relaxation study, save the time, load, phase, reaction, gap, and solver state at
each observed sample and predeclare the threshold used to flag *near-release*
intervals. Far-from-zero positive samples are an empirical screen only. They do
not prove that no reaction zero, multiple crossings, or grazing event occurred
between the samples. Report the number and span of sampled and near-zero
intervals, step sizes, minimum observed reaction, nonmonotonic segments, and any
observed sign-change brackets. A near-zero sample alone is not a release.

If samples bracket a possible transition, record the bracket and refine the
time step or rerun that interval with an event-aware method, while checking
phase admissibility and work and mass bookkeeping. A sign-change bracket for
the discrete trajectory is evidence of a crossing in the chosen numerical
interpolation; it is not, by itself, a certified crossing in the continuous
mechanical system. Matched finer clocks provide a numerical sensitivity check,
not a proof that no unobserved event exists. If a sign is ambiguous, or a root
cannot be uniquely classified, retain an `unresolved` result rather than
switching phase silently. Do not extrapolate chemistry or topology changes
from a bonded path with no resolved transition.

Use the word *certified* only when the bounds cover the entire interval,
including constrained-solve residual and time integration error, and establish
the relevant sign or an isolating root bracket. Target such stronger analysis
to potentially relevant intervals rather than treating a sampled smoothness
estimate as a bound. The existing manufactured controls show why positive
endpoint/midpoint values do not generally exclude hidden crossings or grazing.
Fixed-geometry intersection and containment checks are likewise sampled
diagnostics unless a continuous collision bound is established.

## Physical interpretation

The line-friction length and event law are uncalibrated model parameters.
Equilibrium shape and tension measurements alone do not identify a kinetic
drag coefficient. Calibrated, time-resolved contact-radius/shape trajectories
under known loading, together with independent validation and identification
of possible surface-drag confounding, are needed before quantitative rate
predictions are justified. A passing numerical gate is not experimental
calibration or evidence of an embryo-scale contact rearrangement.
