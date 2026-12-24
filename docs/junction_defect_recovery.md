# Does continued mechanics recreate the localized interface weakness?

## Question

The [frozen comparison](junction_profile_refinement_assessment.md) found that
smoothing the field changes the selected single-voxel energy slope from negative
to positive. Test whether this change lasts for a short moving continuation or
whether the selected site's negative slope and positive growth coefficient return.
This is a bounded test of a local smoothing intervention, not a new energy,
global stability qualification or a replacement for failed parent convergence.

## Matched full-domain preparation

Use both saved t=6 fine-grid unseeded source states and their previously selected
minimum-slope indices. Retain the entire original 100x100 domain, original fixed
exterior and original mechanics. Do not replace it with a cropped fixed box.

The smoothed profile uses the same non-interpolating cardinal cubic B-spline
reconstruction as the frozen test, evaluated on the original physical nodes.
At these nodes the reconstruction is the separable stencil (1/6,2/3,1/6).
Blend it with the original field with weight one within radius 0.06 of the
selected site, weight zero outside radius 0.12, and weight
1-10*t^3+15*t^4-6*t^5 in the intervening shell, where t is the normalized radius.
This C2 taper preserves the distant field and the fixed exterior exactly. The
weighted average preserves positivity and inherited partition error; no clipping
or renormalization is allowed. Require the selected site's reconstructed fraction
to agree with the frozen-test center within 1e-12. Record changes to the core,
transition shell and full evolving domain separately. The taper is an explicit
intervention; it is not a constitutive change or a globally smooth reconstruction.

Each source has original and smoothed versions, each with a sham and the same
single-voxel insertions 1e-8 and 1e-7. Continue each at dt=2.5e-5 and 1.25e-5 for
0.1 model time, recording fields every 0.005: 24 paths. No coefficient change,
adaptive timestep, automatic extension or new history.

## Readouts and recurrence definition

On unseeded shams, compute the absent-phase slope S=mu3-sum(ui*mui) and the
instantaneous growth coefficient L=sum[ui/(1-ui)*(mui-mu3)] throughout the
unfixed domain at every saved time. Report selected-site S/L, full-domain and
core minima/maxima, counts of negative S and positive L, and transition-shell
counts. If a fraction reaches one, record L as unresolved there; report the
singular count and do not use clipped denominators. No singular voxel is
silently dropped from a claimed resolved regional maximum.

The primary outcome is recurrence **at the prespecified selected site** in the
smoothed sham: it must initially have S>=+1e-6 and L<=-1e-6, and subsequently
have S<-1e-6 and resolved L>+1e-6 at two consecutive saved observations.
Record the first and confirmation times. A single crossing is reported separately.
If the initial site does not clear these conditions, recurrence is not evaluable.
The complete core map may already contain other negative directions; record
those and do not call them newly generated. Report new core defects only if the
whole core initially clears the same slope/growth conditions. This primary site
is a fixed spatial location, not a tracked material point or cell.

Seeded paths report selected fraction, peak, integral, initial and final gains,
maximum recorded gain, and maximum discrepancy from the matched sham. The
absent-phase map is not evaluated on seeded states. Exact zero remains invariant
in shams; seed decay alone does not establish future perturbation stability.

## Qualification

Before launch, pin all parent sources/artifacts and verify original anchors.
Check initial smoothed center agreement, reference energy/force and eight-step
trajectory errors <=1e-10 for all 24 paths, with exact split restarts. Repeat
reference/restart probes at endpoints. Keep the existing per-step finite/bound,
energy-descent and partition guards, exact fixed exterior, and partition error
<=1e-10. No tolerance changes after observing outcomes.

For each of twelve paired-clock comparisons require maximum full-field error
<=0.002. Seeded normalized peak/local/integral gain disagreement must be <=2%
relative (1e-12 denominator floor). For each of eight amplitude comparisons,
require normalized-gain agreement <=5%. Report both failures and successes.
On shams also require selected S and resolved L trajectories to differ by at
most 0.05 and 0.1 respectively; unresolved L blocks this gate. These absolute
limits qualify diagnostic trajectories only, not signs near zero. A recurrent
outcome requires agreement of classification at both clocks and first/confirmation
times within one observation interval. No-recurrence means only that the selected
condition was not observed within this 0.1 window. Report numerical, recurrence
and seed-response outcomes separately; a seed amplitude failure must not erase
an otherwise qualified sham recurrence observation.

Recompute saved readouts, artifact hashes and all paired comparisons at completion.
Retain original local-amplification and frozen-refinement reports unchanged. This
assay cannot qualify material stability, equilibrium angles, a global numerical
repair, full-window spatial convergence, boundary independence, multicell packing
or developmental integration. Histories added=0.
