# Cohesive rigid contact serialization-only rerun

The preregistered v1 panel generated its saved numerical arrays, then failed before producing a result report because a NumPy boolean was not JSON serializable. The incomplete v1 output is preserved. The exact v1 producer is archived in `archive/study-launches/2026-11-16-cohesive-rigid-contact/producer-v1-aborted.py`.

The only code correction is to pass a JSON default converting NumPy scalar values using `.item()`. Rerun the same protocol, model, inputs, cases, clocks, physics and gates into a new v2 directory. Pin this amendment and the archived v1 producer as provenance inputs, and independently compare all saved arrays from v1 and v2. V1 remains incomplete even if arrays match. No acceptance threshold or clock changes are authorized by this amendment.
