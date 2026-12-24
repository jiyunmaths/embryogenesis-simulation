# Contact recovery: numerical acceptance, partial mechanical restoration

All **14 paths and ten timestep comparisons pass the corrected saved-data
audit**. The original failed audit remains preserved. The physical conclusion
is **partial restoration after displacement, without registered full recovery
or a stationary bound-pair result by t=21**.

Sources: [original protocol](contact_recovery.md),
[audit correction](contact_recovery_audit_recovery.md),
[complete corrected audit](../archive/study-reviews/2026-11-07-contact-recovery-audit-recovery/review.json),
[89-test record](../archive/study-reviews/2026-11-07-contact-recovery-audit-recovery/tests.json),
[four publication tests](../archive/study-reviews/2026-11-07-contact-recovery-audit-recovery/publication-tests.json).

Data root:
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/contact-recovery-20261107`.
There are seven paired-clock trajectories and ten epoch comparisons: baseline
pairs are compared at t=15 and t=21; perturbed pairs at t=21. These are synthetic
passive preparations on one grid, with **zero new developmental histories**.
Chemistry, division, polarity and material feedback are disabled.

## Numerical qualification and the radius correction

Every original worker completed successfully. The original independent audit
rejected the fine tangent baseline because its recorded minimum radius was
5.154e-9 voxels above the minimum effective-observation radius. The accumulator
uses native float32 occupancy after its effective initial seed, while observed
radii use float64 occupancy on phase plus precision carry. They are different
quantities, even though both are approximately 14.2 voxels and far above the
four-voxel safety limit.

The additive correction compares the accumulated minimum with native radii
reconstructed from every available post-start checkpoint and with the effective
initial seed. It retains the original 1e-12 consistency allowance, every
effective-observation safety check and all scientific limits. It does not infer
unsaved per-step fields. The failed path's native checkpoint minimum is
14.205576878726788, consistent with its recorded minimum 14.205576876443933.

The complete corrected audit independently reconstructs all registered fields,
checks the source and output hashes, verifies the imposed translations, and
repeats the unchanged paired and physical assessments. It takes 850.4 seconds.
The 89 audit/state/workflow tests and four publication tests pass. A first
adapter attempt used the wrong metadata location for domain extent; its failed
report and source snapshot remain in
`archive/study-reviews/2026-11-07-contact-recovery-audit-recovery/attempt1-metadata-lookup`.
Neither attempt integrates or modifies a trajectory.

| Numerical check | Result |
| --- | ---: |
| Completed numerical paths | 14/14 |
| Paired timestep/epoch comparisons | 10/10 |
| Largest paired effective-field difference | 4.6695e-6, limit 0.01 |
| Largest worker volume deviation | 1.827%, limit 5% |
| Clipping | Zero |
| High-phase interiors | Intact throughout all paths; no high-core overlap |

The original `review.json` remains failed and unchanged. The corrected result is
published separately as `review-radius-recovery.json`; the prior status is kept
byte-for-byte as `status-before-radius-recovery.json`. The updated `status.json`
names the corrected report and records numerical and physical outcomes
separately. `audit-radius-recovery.json` links their hashes. Source protocols,
simulation code, histories and checkpoints remain unchanged.

## Undisturbed pairs approach a common configuration

At t=15 the tangent and overlapping preparations fail the common-state screen
at both clocks. The largest late-window separation difference is 0.012354R and
the field difference is 0.013724, exceeding their respective 0.01 limits.
By t=21 both common-state comparisons pass: maximum separation difference is
0.003625R and field difference 0.004029, with gap and energy checks also passing.
No field alignment or cell-label permutation is used.

Passing the common-state tolerances does not imply equilibrium. The overlapping
baselines pass the full force/drift/core screen at both t=15 and t=21. The
tangent baselines fail at both times; their largest late rates at t=21 are
8.03e-4 to 8.07e-4, versus the fixed 1e-4 limit. The measured quantity is the
phase-field rate including mobility, not a force in newtons.

## Both displacement directions partly recover

Each t=15 pair receives a separation change of plus or minus 0.14R, followed
by six units of evolution. Comparison is with its own undisturbed continuation.
The table gives endpoint separation-error contraction; the two clocks agree
to the displayed precision.

| Source preparation | Perturbation | Error removed by t=21 | Registered recovery |
| --- | --- | ---: | --- |
| Tangent | Compression | 79.1% | Fail |
| Tangent | Separation | 74.2% | Fail |
| Overlapping | Compression | 79.4% | Fail |
| Overlapping | Separation | 74.6% | Fail |

All eight paths miss the required 90% contraction. Their maximum late-window
separation errors are 0.03267R–0.04074R, above 0.01R; their field discrepancies
are 0.03672–0.04493, above 0.01. Gap and normalized energy differences pass,
but recovery requires every criterion. All perturbed endpoints also fail the
force screen: late rates are approximately 0.0070–0.0096. Categorical recovery
outcomes agree across timesteps because both clocks fail, not because recovery
has been demonstrated.

All eight paired energy groups retain negative excess energy resolved against
the registered five-times-clock-discrepancy screen. Endpoint doublet energies
are 1.494%–1.502% below the isolated-pair reference. Favorable energy and partial
return support a restoring tendency over this displacement and time window;
they do not supply a stationary-bound-pair classification or global stability.

## Decision and scope

Close this bounded assay with numerical acceptance and failed full-recovery
and stationary-bound-pair screens. Failure to recover by t=21 is not proof of
instability or absence of a bound state. The tangent sources were still moving
when perturbed, so their comparison is restoration toward a moving reference.

No endpoint contact angle is resolved by the registered phi=0.5 proxy, and this
one-grid passive test does not establish spatial convergence, experimentally
calibrated compaction, sorting, a tissue axis or cell identity. The next
mechanical question is whether separately controlled free-surface and contact
tensions can reproduce interpretable compaction observables while retaining
distinct cells. No horizon extension, parameter sweep or new simulation is
launched by this assessment.
