# Full-3D doublet audit: the 2x tension candidate passes the bounded screen

All **eight paths, four timestep pairs, four axisymmetric-reference comparisons
and eight saved-endpoint CPU/GPU checks pass** the
[registered full-3D audit](surface_contact_3d.md). The 2x free-surface-tension
candidate retains compact, distinct cells, satisfies late-window stationarity
and returns after the supplied transverse elliptic deformation. The effect
does not require the axisymmetric solver to impose rotational symmetry.

This is acceptance for a supplied two-cell preparation, one finite deformation
and one Cartesian mesh. It is not experimental calibration, general 3D
stability, full-3D spatial convergence or developmental-backend acceptance.

## Main result and matched baseline

Values below are at $t=30$ on the finer timestep. Paired entries are the
unperturbed / elliptically distorted preparations. Contact tension is fixed.

| Readout | 1x free-surface tension | 2x free-surface tension |
| --- | ---: | ---: |
| Measured mean cap-angle proxy | 88.856 / 88.866 degrees | 137.751 / 137.751 degrees |
| Centre separation / target radius | 1.53843 / 1.53836 | 1.22795 / 1.22795 |
| Maximum projected rate over t=27–30 | 7.508e-4 / 7.375e-4 | 1.786e-5 / 1.774e-5 |
| Stationarity, limit 1e-4 | Fail / fail | Pass / pass |
| Return toward matched unperturbed path | Pass | Pass |
| Distinct high-phase cell interiors | Retained | Retained |

Doubling free-surface tension increases the independently measured angle by
approximately **48.9 degrees** and reduces centre separation by approximately
**20.2%**. Both effects agree across preparations and timesteps. All four 2x
paths pass the full registered stationarity window. All four baseline paths
remain nonstationary, preserving the earlier axisymmetric result.

The angle is measured from eight meridional cap fits; it is not calculated from
the input tension ratio. The reference sharp-interface prediction for 2x is
135.95 degrees. The approximately 1.8-degree offset remains a finite-interface,
finite-grid and estimator discrepancy; it is not evidence of an experimentally
measured cortical angle.

## The elliptic deformation decays in both branches

Each distorted cell starts with transverse covariance anisotropy $Q=0.15272$.
For the candidate, the maximum $Q$ over the full late window is 2.7313e-8;
the final value is about 5.16e-9. The late-window contraction exceeds 99.99998%,
well beyond the registered 90% threshold. Its perturbed and unperturbed fields
differ by at most 3.55e-7 during that window; separation / R differs by at most
2.18e-7 and mean angle by at most 4.21e-5 degrees.

**The baseline also restores the imposed ellipticity.** Its late maximum $Q$
is 2.5901e-5, with over 99.98% contraction, and it passes the time-matched
return screen. Therefore this assay does not show that doubling surface
tension is necessary for recovery. The candidate's distinguishing outcomes
are stronger compaction and stationarity within the fixed horizon. Baseline
return is return toward a reference that is still moving.

At the candidate endpoint, angle estimates still vary by approximately 0.170
degrees among azimuths; baseline variation is about 0.354 degrees. These are
below the one-degree return threshold. Vanishing transverse quadrupole does
not establish perfect rotational symmetry or exclude other shape modes.
The perturbation retains reflection symmetries and probes only one selected
elliptic mode. No global stability theorem or exhaustive basin test follows.

## Numerical verification

| Check | Largest measured discrepancy or outcome | Registered limit |
| --- | ---: | ---: |
| Paired late-window phase field | 4.668e-7 | 0.01 |
| Paired relative volume | 1.078e-10 | 0.005 |
| Paired separation / R | 3.694e-7 | 0.01 |
| Paired mean angle | 6.318e-5 degrees | 1 degree |
| Cartesian versus revolved axisymmetric field | 0.003414 | 0.03 |
| Cartesian versus axisymmetric separation / R | 0.0006460 | 0.03 |
| Cartesian versus axisymmetric mean angle | 0.16431 degrees | 3 degrees |
| Eight-step endpoint CUDA versus NumPy field | 3.33e-16 | 1e-10 |
| Restarted versus uninterrupted short GPU continuation | Exactly equal | Exactly equal |
| Sampled volume error | 0.7554% | 5% |
| Sampled boundary occupancy | 1.293e-10 | 1e-8 |
| Simplex discrepancy | 3.33e-16 | 1e-12 |

All paths retain one connected $u_i\geq0.9$ core per cell, with no core overlap.
The smallest core occupies 18.866% of the target volume, above the 5% gate.
This thresholded pure-interior fraction is not total cell volume. Sampled
energy, volume and boundary checks pass; their sampling interval is 0.3 time
units. No continuous-time extrema or full-window CPU replay is claimed.

The independent review reloaded the saved fields and reproduced the published
assessment exactly except for its review timestamp, taking 37.15 seconds.
All 33 pinned inputs and saved output hashes checked by the original audit
remain intact. The initial 23 focused tests and four actual-grid CUDA
qualification probes had passed before production. No equation, gate, source
file or horizon was altered during the study, and no simulation was rerun.

## Execution and evidence

Production and its automatic audit completed on **7 November 2026 at 22:37:34
EST**, after **636.16 seconds (10 minutes 36 seconds)**. All eight paths
completed without a failure file or report-recovery adapter. The study uses
approximately 956 MB under
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/surface-contact-3d-20261108`.
There are **zero new developmental histories**; paths and clocks are nested
technical comparisons of deterministic synthetic doublets.

Evidence: [complete audit](../archive/study-reviews/2026-11-08-surface-contact-3d/review.json),
[completed status](../archive/study-reviews/2026-11-08-surface-contact-3d/status.json),
[source manifest](../archive/study-reviews/2026-11-08-surface-contact-3d/source_manifest.json),
[fresh reproduction record](../archive/study-reviews/2026-11-08-surface-contact-3d/verification.json),
[preflight qualification](../archive/study-runs/2026-11-08-surface-contact-3d/qualification.json).

## Decision

Close this bounded audit as a pass for the 2x candidate. A compact configuration
with intact interiors and recovery of the tested distortion survives release
of the axisymmetry constraint. This is a mechanical capability the prototype
can reproduce; it does not demonstrate the emergence of a new tissue axis.
Both the pair axis and the deformation are supplied, and the tissue relaxes
toward a more symmetric configuration. Chemistry, cell identity, polarity,
division and fluid-pressure mechanisms remain absent.

The next priority is **a full-3D mesh-refinement check of the 2x candidate**:
retain the same physical domain, interface width and material coefficients,
and compare unperturbed and elliptic preparations at spacing 0.0105 with the
accepted 0.014 paths, retaining paired timesteps. The axisymmetric grid study
does not substitute for this Cartesian check. Afterwards, compare the model's
tension ratios and geometry with experimental measurements and recalibrate
transport before any developmental integration. Do not lengthen the baseline
or sweep stronger tensions automatically. No new run is launched by this review.
