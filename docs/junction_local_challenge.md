# Local extra-phase challenge on evolved junction interfaces

## Question and scope

Does the negative insertion slope on the evolved alpha=1 fine-grid interfaces
produce growth of a newly introduced extra phase, and does that response agree
under a further timestep refinement? Which baseline energy term competes with
the ternary correction? This is a short saved-state diagnostic following the
[failed moving qualification](moving_ternary_stable_assessment.md), not a material
acceptance panel or a new developmental history.

Use the unseeded t=6 endpoints from both fine-grid parent clocks and the smaller-
clock coarse-grid endpoint. The coarse state is a previously passing contextual
control, not a mesh-convergence comparison of identical initial fields. Select
the minimum insertion-slope voxel over the entire evolving disk in each source,
using the previously registered local readout, before starting any challenge.
Record the growth coefficient at that same voxel; do not substitute the maximum-
growth voxel. Every continuation begins from exactly the same saved field within
its source group, so clock comparisons isolate continuation error. They do not
repair errors accumulated in the parent trajectory.

## Energy diagnosis

Split the unchanged discrete energy into local potential, midpoint-face gradient,
and ternary-overlap correction. Split gradient force into coefficient-derivative
and flux contributions for interpretation; these two force pieces are not
independent energy functionals. For each actual source, verify summed energy and
force against the pinned stable implementation. Record the local proportional-
insertion slope of each component. An independent high-precision local-energy
calculation verifies the total derivative and finite insertion energy changes
at both amplitudes. Use a private 100-digit context and direct differentiation;
require derivative agreement within 1e-14 + 1e-8 times its magnitude. Existing
negative signs remain failures of suppression, not failures of arithmetic.

## Interventions

At the selected voxel only, set u3=eta and multiply the three present fractions
by (1-eta), for eta=1e-8 and 1e-7. Leave every other voxel unchanged. Include an
exact unmodified sham. This preserves the inherited simplex error rather than
renormalizing the field. Fixed exterior values are unchanged. A single-voxel
perturbation tests the registered local direction; it is not a resolved physical
nucleus or a spatially converged perturbation. With the current mobility, initially
zero fourth-phase values outside this support remain zero.

Run each arm at dt=2.5e-5 and 1.25e-5 for 0.1 additional model time, with records
and fields every 0.005. There are 3 source states x 3 arms x 2 clocks = 18 paths.
Alpha, tensions, width, mobility and boundary remain unchanged. No clipping,
renormalization, adaptive timestep, coefficient search or automatic extension.
Record energy, local fraction, peak, integral, local instantaneous rate, initial
linear-growth coefficient, and maximum field difference from the matched sham.

## Numerical and interpretation gates

Before launch, verify all parent pins and selected history/field hashes; verify
all 18 initial states against the independent NumPy force and eight-step field
reference at 1e-10, with exact split restarts. Check decomposition reconstruction
at the same tolerance. Require high-precision derivative agreement, without a
nonnegative-sign requirement. Archive the new protocol and qualification; do not
edit any parent source or result.

During every path retain the existing per-step bounds and energy-descent guards,
require simplex error <=1e-10 and an exactly fixed exterior, and repeat the
reference/restart probe at the endpoint. Failures are retained with partial
history and last completed field; do not silently retry.

Compare all 21 matching records at the two clocks. Require whole-field maximum
difference <=0.002 (unchanged from the parent), and for seeded paths require
peak, local and integral gain differences <=2% relative to the larger gain,
with a 1e-12 denominator floor. Sham fourth-phase values must remain exactly zero.
Compare the two insertion amplitudes by normalized gains with a 5% relative
tolerance. Treat this as a linear-response check, not a reason to drop a path.

Report maximum recorded and final gains separately. Classify a recorded increase
above 1.01 as growth, final gain below 0.99 as decay, otherwise unresolved within
this assay's 1% response floor. Agreement of response classes at both clocks and
amplitudes plus numerical gates is required for a qualified source-level response.
A transient maximum is not persistence. No effect, finite-time growth, decay and
numerical failure are all valid assay outcomes. A failing source may not be
replaced by another voxel or history. Report the two fine-grid sources as two
numerical realizations of one setup, not biological replication.

After completion, verify artifact hashes, recompute saved-field readouts and all
clock/amplitude/sham comparisons. Report decomposition, energy derivative,
initial instantaneous response, later response and numerical qualification
separately. This assay cannot qualify equilibrium angles, long-time stability,
width/boundary convergence, multicell packing or developmental integration.
