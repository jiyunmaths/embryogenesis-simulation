# Retained target states in matched current surroundings

Registered 19 October 2026, before execution. Two independent histories (1101, 1103), not 24 independent replicates.

Question: after the previous 24-unit moving wait, do the low and high target states still give different chemical-dose responses when their **current starting surroundings** are matched? Earlier waiting paths allowed their surroundings to co-evolve separately.

For each history and source clock, use the accepted optimized low-context/low-state wait endpoint at t=354 as the common recipient. The low preparation is an exact sham. In the high preparation, copy only the target activator, inhibitor and chemical correction from the corresponding high-state wait endpoint. All neighbor chemistry, geometry, polarity, phase carry, lineage and RNG remain those of the common recipient. This is intentionally asymmetric: only one recipient environment is tested, not a full reciprocal-context factorial. Transferred chemical amounts are recorded separately from challenge doses.

Apply no pulse or the same positive/negative absolute activator amount used in the parent assay, immediately after transfer. Continue chemistry and mechanics together to t=378. Both dt=0.001875 and 0.0009375 give 24 paths total. No extra waiting interval or adaptive dose selection. Subsequent surroundings may diverge; a response difference here is evidence of state-dependent behavior under matched initial conditions, not autonomous memory, commitment, or a biological lineage.

Use `SinglePassOptimizedGpu` with level-1 lossless compression: the numerical backend remains `optimized-mature-withdrawal-v1`. Prior qualification does not automatically qualify the new transplanted preparations. Each path retains actual-start CPU/GPU prefix comparison, exact checkpoint replay at elapsed 6 and 12, positivity, volume, boundary, connectivity and conservative transport gates. Paired clocks must satisfy inherited full-history thresholds. Frozen chemical controls use DOP853 and Radau independently, including dose-normalized waveform agreement within 1e-5.

Primary readout: target amount response relative to its own unpulsed control, divided by absolute dose. Compare high minus low response over elapsed 0–6 and 0–24 for each sign and history. Maximum waveform clock discrepancy must be <=0.01. A resolved effect requires RMS greater than max(0.01, five times the RMS clock discrepancy of the effect); both clocks must agree on classification. An unresolved effect is a valid scientific result. Completed runs remain pending independent review.

Outputs: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/current-context-response`. The immutable protocol pins inputs, source and tests. Run one serial coordinator on the production GTX1080Ti. Initial runtime estimate 6–8 hours, to be revised using measured progress.
