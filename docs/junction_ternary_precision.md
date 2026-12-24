# Additive local-precision audit of the ternary candidate

This audit is registered after the main saved-state screen. It does not change
its protocol, report or gates. Inspection found that all twelve weakest local
probes at selected alpha=1 have a positive analytic slope but a negative
second-order one-sided estimate at eta=1e-5. The discrepancy fits inside the
previous absolute tolerance of 1e-6 because the one-voxel energy derivative is
small. Those states have minor fractions near 1e-6, smaller than the perturbation.
Do not confirm eligibility for moving registration until this sign is resolved.

Independently implement the affected local energy in 70-digit arithmetic:
the perturbed voxel's local potential plus cubic penalty, and each incident
face's original midpoint gradient energy. All other contributions cancel.
Use original double-precision inputs converted exactly to high-precision values.
No force routine is called by this independent energy evaluator.

For all twelve alpha=1 worst points already selected in the main report, evaluate
positive proportional insertions at eta=10^-5 through 10^-11. Record energy
changes, the same second-order one-sided derivative, relative error against
the original analytic derivative times voxel volume, and consecutive derivative
changes. Use no adaptive amplitude selection after seeing results.

A case passes if the last two derivative estimates and their energy changes
are positive, each derivative agrees with the original analytic value within
relative error 1e-4, and their mutual relative difference is <=1e-4. Also record
an independent high-precision derivative via mpmath.diff as a cross-check; require
relative agreement <=1e-8 with the analytic double-precision derivative. These
are new supplementary verification criteria, not replacements for the main
screen. Every case must pass before confirming the selected candidate.

Tests must independently check local versus full-field energy differences on a
mixed small grid, including edge and corner stencils, and check derivative
agreement with the original NumPy force. This audit is local numerical
verification, not another coefficient sweep, new trajectory or stability proof.

Save under the new `local-precision` subdirectory of the data4 ternary-study
root, without modifying its original artifacts. Pin the main protocol/report,
source pins, this addendum, audit code and tests before the audit. Recompute the
audit read-only and require exact report equality. If it fails, record unresolved
qualification and do not launch a moving test.
