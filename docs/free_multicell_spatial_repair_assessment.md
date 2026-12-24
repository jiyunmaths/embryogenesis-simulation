# Free-surface ALE candidate rejected before a moving run

**Decision:** preserve this bounded negative result. The numerical spatial
diagnostic completes, but the proposed representation repair fails its fixed
admissibility and efficacy gates. No time-170→180 physical panel, mechanical
division or fresh-zygote run is admitted. The old free multicell mechanics
failures remain unchanged.

The [registered static test](free_multicell_spatial_repair_protocol.json)
evaluates 33 zero-time maps on five analytic meshes and six saved geometries
(times 170 and 180 on meshes 6, 9 and 12). It uses one existing engineered
fixed-topology preparation and zero new physical trajectories or chemical
integrations. Nine manufactured source tests pass. The panel takes 12.62 s
and peaks at 782.46 MiB RSS.

## A more precise spatial diagnosis

The strong facet Young-force residual is nonzero on a triangulated exact
continuum stationary clipped-sphere reference. However, those analytic values
are below the old acceptance limits, whereas the relaxed saved shapes fail:

| Mesh subdivisions | Analytic reference raw RMS | Saved time-180 raw RMS | Original limit |
| --- | ---: | ---: | ---: |
| 6 | 0.31107 | 0.51762 | 0.40 |
| 9 | 0.16349 | 0.33933 | 0.25 |
| 12 | 0.10829 | 0.23807 | 0.18 |

These analytic controls do not retroactively pass the old raw-facet gate.
The raw line conormals are also a different quantity from the full discrete
variational residual: internal crease loads and volume-pressure loads must be
included in the energy derivative. At time 180, the rim's pressure-constrained
dual residual is 0.00131/0.00448/0.00524, while the corresponding boundary-load
dual norms are 2.036/1.656/1.363 (free tension equals one). Large boundary loads
are largely balanced by the surrounding surface and pressure contributions.
These observations do not replace the old strong-force or full-speed gates.

### Distinction from the concurrent rim-measurement study

The separate [rim force-balance assessment](rim_force_balance_assessment.md)
evaluates quadratic rim geometry and speed after removing mesh sliding on the
unchanged saved trajectories. Its corrected measurements pass their registered
diagnostic rules; it identifies the old raw-facet and full-speed failures as
measurement artifacts. That is a different question from whether the actual
nearest-facet centroid map tested here is admissible or improves the registered
physical velocity residuals. These findings are compatible: a better observable
can distinguish shape relaxation from mesh motion even when this particular
zero-time mesh map worsens its own efficacy measures. Neither study relabels
the old panels as passed.

The [unseen-preparation panel](free_four_cell_unseen.md), with contact ratio
q = 0.5, is a separate prospective mechanics test using the corrected
observables and retaining the other required gates. Its result is not supplied
or qualified by this static study. This candidate's rejection does not refute
that prospective protocol or establish that a new remeshing algorithm is
required before its trajectories can be assessed.

Independent triangle arithmetic reproduces the source gradient exactly and
velocity to 2.30e-17. The complete edge-load decomposition closes to 4.44e-16.
Directional finite differences have maximum energy/volume derivative errors
6.19e-9/3.70e-10, within the fixed 2e-8/2e-9 limits. No new physical force law
is inferred from the diagnostic.

## Why the candidate is not accepted

The map relocates only free-patch interiors onto their actual old facets,
then restores the original volumes using only those same interior coordinates.
Every contact surface, rim, triple curve and junction remains bitwise fixed.
The original physical tangential velocity is retained; the finite map energy
change is accounted as a numerical representation defect.

Only **13/33 maps** satisfy every registered static geometry/energy bound.
Several coarse reference and saved-state maps exceed projection-displacement,
energy-defect, normal-displacement or Hausdorff limits. Geometry defects decrease
with both smaller map strength and finer analytic meshes; every registered
consistency trend passes. Consistency alone does not make the map useful.

At the fixed strongest map, all four saved finer-mesh efficacy tests fail:

| Saved state | Free tangential squared-speed ratio, after/before | Free normal squared-speed ratio, after/before |
| --- | ---: | ---: |
| Mesh 9, time 170 | 1.0795 | 318.96 |
| Mesh 9, time 180 | 1.0913 | 389.88 |
| Mesh 12, time 170 | 1.0160 | 242.25 |
| Mesh 12, time 180 | 1.0176 | 288.54 |

The baseline normal motion is very small, which explains the large relative
normal ratios; the registered non-amplification gate still fails. Even at mesh
12, where all three strengths meet every geometry/energy bound, tangential
and normal residuals worsen. Smaller strengths approach identity from the same
unhelpful direction. Thus the failure is not merely a coarse-map budget issue.
Nearest-facet centroid redistribution is not a demonstrated cure for the
relaxed finite-element residual. No strength, threshold, horizon or force
formula was adjusted after observing this result.

## Preserved bookkeeping and reader failures

The frozen producer accidentally shadows its index list with a loop counter,
so its original `index.json` contains integer `2`. All eleven raw array files
and all result records are present. The first reader stops at this malformed
metadata before reconstructing arrays. The original source, index bytes and
tool-returned error are preserved.

A separately authorized **metadata-only** recovery copies the registration,
result, frozen sources and all eleven NPZ files byte-for-byte into a bounded
view. It reconstructs exactly the registered eleven file identities and
hashes, with no missing, extra or selected cases. All 36 consumed original
files and ten live/frozen source pairs remain unchanged. No map is rerun.

The original frozen reader then performs **1,695 checks**. All reported
physical metrics, candidate decisions and refinement outcomes reconstruct,
and a private inversion of the candidate-qualification flag is rejected at
the exact altered field. Nevertheless, this original audit is **failed**:
15 assertions demand identical coordinates from two nearest-point algorithms
on symmetric analytic triangle fans.

Nearest Euclidean projection onto a union of facets can have multiple minima.
An explicit saved witness has projected coordinates separated by 0.001278,
yet both are 0.00210597 from the same proposal. A supplementary reader checks
the actual registered condition—surface membership and globally minimal
distance—at the unchanged 1e-10 tolerance. All **5,784** affected free-vertex
projections satisfy it; maximum membership residual and optimum-distance gap
are 5.80e-16 and 1.59e-16. A manufactured three-facet corner confirms multiple
minimizers, and off-surface and nonoptimal on-surface controls are rejected.

This addendum certifies the intended projection contract; it does not relabel
the original reader as passed. All fifteen original failed uniqueness
assertions remain available. The original candidate remains rejected on its
separate geometry and efficacy gates regardless of this reader correction.

## Readiness for the later objectives

- **Mechanical division is not ready.** General free multicell mechanics,
  topology change and physical cytokinesis have not passed their gates.
  The next prerequisite is prospective qualification of free multicell
  mechanics with justified observables, followed by conservative contact
  creation/loss and a force-driven cytokinesis test across mesh sizes and
  timesteps. An unchanged fixed-topology doublet or four-cell gate is only
  a component of that sequence.
- **Fresh zygote development is not ready.** A qualified mechanics/contact
  method through actual division is a prerequisite. Prescribed graph splits
  and the confined bridge cannot be relabeled as such development.
  Only after that prerequisite should a fixed protocol test independent
  zygotes with matched chemistry, feedback and polarity controls, ongoing
  division, conserved amounts and prospectively defined identity readouts.
- **Experimental identity prediction is not ready.** The readout/error law,
  starting ensemble, physical clock and drug-to-signaling intervention remain
  missing. No reserved experimental outcomes or new fitting are accessed.
- **The confined contact/medium model remains available** for its distinct,
  bounded coupled-identity bridge. This failed ALE candidate does not revoke
  or expand that separate qualification.

Close this candidate. A different spatial representation or remeshing method
would need a new independent proposal and unchanged physical validation gates;
it is not an automatic rescue or another timestep-only run of this panel.

Evidence root:
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/free-multicell-spatial-repair-v1/`.
Original evidence is `registration.json`, `sources.json`, `result.json` and the
eleven state NPZs. Preserved review evidence is
`analysis/index-recovery-v1/recovery.json`,
`analysis/index-recovery-v1/view/independent_audit.json` and
`analysis/projection-certificate-v1/certificate.json`.
The [source freeze and recovery helpers](../archive/study-launches/2026-11-14-free-multicell-spatial-repair/)
retain the exact consumed hashes. [Method](free_multicell_spatial_repair.md).
