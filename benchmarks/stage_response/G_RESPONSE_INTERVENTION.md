# Controlled G-response-time intervention

Compare tau_G=0.1 (cached, qualified full-fit references) with tau_G=1 (new
integrations). Only tau_G changes. Keep alpha=10, K=0.9, tau_F=0.1, the dynamic
shared ligand, initial states, clock, remaining reception, mapping widths,
readout thresholds and exposure durations exactly as in the selected all-litter
fit of `transient-feasibility-v1-completion`. Copy initial states directly from
that fit's saved reference arrays; do not refit or reopen experimental tables.
Use its frozen early targets. Late outcomes stay unopened.

This is a mechanistic sensitivity test on nine starting embryos, two arms and
four early experimental litters, not new calibration or held-out prediction.
The fixed clock intentionally isolates slowing G; it does not give the altered
system extra physical/model time to compensate. Changing tau_G leaves the
steady-state equations unchanged, but changes trajectories and potentially
stability. No claim of unchanged attractor stability is assumed.

Register code, input and protocol hashes before running. Use the existing
LSODA/Radau/BDF integrators at rtol=1e-11, atol=1e-13; 13 time samples matching
the original reference window. Do not clip states. Keep the invariant-box check.
Require maximum state discrepancy /alpha <=1e-7 and fraction spread <=1e-8.
Retain rank gates: n>=5, both channel ranges/alpha>1e-5, raw versus near-tie
collapsed rho difference <=0.05 at block span 1e-6, and cross-solver rho spread
<=0.02. Report endpoint and whole-sampled-trajectory qualification separately.
Do not average away an unqualified embryo.

For each litter/arm report endpoint EPI fraction and raw rho, observed early
targets, signed intervention changes and absolute error changes. Aggregate by
embryo equally within litter. Include the treated-minus-control fraction effect
and its error. Report largest normalized fraction error (initial/arm/effect
errors divided by 0.10), rank error (divided by 0.20), and their maximum. Passing
requires all constraints, not a better average. Record both means of absolute
errors and worst errors. A reduction in the maximum joint discrepancy is
improvement of the registered joint score; call it improvement of both observable
classes only if both their worst errors decrease. Preserve mixed/worsening cases.
All comparisons are descriptive paired effects across four litters, not p-values
or a new estimate of biological response time.

Use all 13 sampled times as secondary trajectories, without selecting a new
clock or interpolating onset times. Record RMS(G-rF/(1+N²))/alpha and relative
to within-embryo G range, and the initial-memory multiplier exp(-t/tau_G).
These are descriptive, not proof of equilibration or a causal decomposition.
Reconstruct the cached baseline endpoint readouts exactly and perform an
independent saved-array review of both branches before interpretation.

Stop after this one intervention. If rank and fraction effects trade off or
both worsen, do not launch a tau_G sweep or refit the clock to manufacture a
success. If both improve, that only motivates a separately constrained kinetic
calibration, not opening the late evaluation set. Observation mapping, shared
ligand structure and uncalibrated measurement noise remain alternative causes
of mismatch.
