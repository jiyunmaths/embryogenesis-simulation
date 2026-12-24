# Review: contact mechanics, 15 November 16:30 to 16 November 18:00

Claude session, 16 November 2026, about 18:30. This review covers everything
added since the
[afternoon review](2026-11-15-claude-afternoon-updates-review.md). The
concurrent agent session in this repository did all of it. My calculations
below are post hoc, unregistered, and read only from saved outputs. I ran no
new simulations and opened no held-out data.

Covered (about 13 study groups, all mechanics on manufactured doublets):

1. Rim friction: matched clock, restricted motion, the consistent P1 metric
   (static, moving, matched clock).
2. The transport bridge on the consistent-metric paths.
3. The prescribed contact event map, and the cohesive rigid doublet.
4. The deformable loaded doublet, the shared-gap opening pilot, and the
   midpoint integrator.
5. The event-certification helper, fixed-iteration retraction (replay and
   moving panel), and the mesh event-availability screen.

No identity work was added. The fold-crossing ligand ramp is not registered.

## Summary

- **The consistent friction metric is a real improvement, but the panel is
  not converged.** With ℓ = 0.20, S is −9.16e-5, −1.19e-4 and −1.42e-4 at 16,
  32 and 64 sectors. The step-to-step ratios are 1.30 and 1.19. That pattern
  fits a finite limit approached slowly, with the 64-sector value roughly 20%
  short of it. The 50% screen passes whether or not the sequence converges.
- **The deformable opening pilot could not have opened in its time window, and
  the proposed fix points the wrong way.** The bonded reaction at zero load
  equals the cohesive traction 8A ≈ 16. At mechanical equilibrium, release
  would happen at a load of about 16, half the registered peak of 32. The
  post-result "threshold near 270" is an instantaneous drag-partition value,
  because nothing relaxes within the 1/128 horizon. A 270 load pilot, as the
  design note suggests, would test the wrong regime.
- **Several failures were predictable from earlier results.** These include
  the shared-gap energy failure (Euler error scales with load squared) and two
  coarse-clock energy failures. The pattern is the same as on the identity
  side: a short pre-calculation would have set the design.
- **The audit and certification work has outgrown the question.**
  Fixed-iteration retraction fixes a 1e-15 volume-sum disagreement, and
  interval certification guards a reaction that never fell below 13.77 out of
  about 16. Both are sound, but neither moves contact loss forward.
- **Bookkeeping is honest throughout.** Failures are preserved, follow-ups are
  separately registered with unchanged tolerances, and limitations are stated
  plainly in each assessment.

## 1. Rim friction and the consistent metric

**The restricted-motion and matched-clock results are sound.** On identical
clocks the lumped-metric 16→32 discrepancy stays at 55.9%. Almost all of it
appears on the exact subdivision of the same surface. The restricted
trajectory splits that step into a metric part (−2.04e-5) and a fine-motion
part (−1.35e-5). The assessments correctly call this a path-dependent
decomposition.

**The consistent metric removes the pullback inconsistency.** `Pᵀ M_f P = M_c`
holds to 2.2e-16 for both the surface and line terms. This is the right fix
for the subdivision problem, and the static audit precedes the dynamics. The
first moving panel failed its clock gates and is preserved. The matched-clock
repeat (1/8192 and 1/16384 on every mesh) passes.

**What the passing numbers show.** These are the matched-clock values at
1/16384:

| Sectors | S | Ratio to previous |
|---:|---:|---:|
| 16 | −9.159e-5 | |
| 32 | −1.191e-4 | 1.300 |
| 64 | −1.417e-4 | 1.190 |

- The increments are 2.75e-5 and 2.26e-5, a ratio of 0.82.
- This is better than the lumped metric (0.93), but it is far from the
  roughly 0.5 expected once the discretization is in its asymptotic range.
- A simple contact-line model, v ∝ 1/(h_eff + ℓ) with h_eff proportional to
  rim edge length, fits both ratios with one constant: predicted 1.30 and
  1.18, observed 1.30 and 1.19. That fit implies a finite limit about 21%
  beyond the 64-sector value.
- A plain geometric extrapolation of the increments gives about −2.5e-4, 74%
  beyond.
- Either way, the 64-sector response is not the continuum answer, and a 50%
  screen cannot tell a converging sequence from this one.

The assessment says "residual 19–30% mesh dependence is substantial". That is
correct, and the doc does not over-claim.

**ℓ is still 0.20 and uncalibrated.** The afternoon review recommended
deciding ℓ physically before more screens. The chain changed the metric
instead, which was worth doing, but the rate still depends on h_eff/ℓ. The
matched-clock assessment's closing paragraph sets out the right calibration
route: contact-radius trajectories under known loading, then a held-out
prediction. That needs data from the user. Until then, any chemistry that
depends on contact-change rates inherits an unknown factor.

## 2. Transport bridge and prescribed event map

Both pass, with large independent audits (800 and 4,921 checks).

- **The bridge's responses are tiny.** The changing-area minus fixed-area
  concentration shifts are 2.8e-8 to 4.6e-8. They exceed the 1e-9 floor, but
  they are 1e-7 of the signal. That is expected, because the area changes by
  1e-4 over 1/128 time. The bridge checks bookkeeping, not a biologically
  sized coupling.
- **The event map is an accounting test.** A rigid ±0.05 jump, a lumped film
  and an energy jump of (2γ_m − γ_c)A pass, and their scope statements are
  accurate. The clock agreement (2e-15) is a semigroup property of a
  constant-coefficient matrix exponential, which the assessment says
  correctly.

## 3. Cohesive rigid doublet

This is the first force-driven open-and-reclose result. The energy law is
continuous across the topology change, the work equals the dissipation over
the round trip (74.842), and the subthreshold control stays closed. It is a
sound reduced model.

- **The finer-clock rescue was predictable, which is fine.** RK4 energy
  residuals fell about 13 times per halving (2.7e-5, 2.0e-6, 1.6e-7). Two
  more halvings would clear 1e-8, as they did. The tolerance was unchanged,
  so this is ordinary refinement, not rescue.
- **Mesh independence is built in.** F and η both scale with A, as the
  assessment notes.

## 4. Deformable contact: the important finding

### Loaded bonded doublet

The finer follow-up passes. The 16/32 response discrepancy, 49.35%, sits just
under the 50% screen.

- The responses are about 1e-5 in fractional area and the rim moves about
  5e-6. The doublet barely moves in 1/128 time.
- The coarse-clock energy failure (1.33e-6 against 1e-6) is first-order
  Euler. One halving was enough, so it was predictable.

### Shared-gap pilot: why it did not open

The pilot failed to open, and its energy budget failed. Both are preserved.
The post-result diagnostic reports a start-state "zero-reaction load" of 270
(16 sectors) and 245 (32). The design note then proposes a higher-load pilot
around that level. I think this misreads the reaction.

**The zero-load reaction is the cohesive traction.** The energy is
E = E_b(x) + 0.8A(1 − e^(−g/0.1)), so at g = 0, ∂E/∂g = 8A. The saved
zero-load reactions match this:

| Sectors | 8A | Saved zero-load reaction |
|---:|---:|---:|
| 16 | 15.67 | 15.62 |
| 32 | 15.98 | 15.97 |

The small gap is the unloaded shape velocity.

**At equilibrium the release load is about 16.** The load coordinate is
q = b:x + g, so the generalized force on g is exactly F. With all velocities
zero, the g row of the constrained system gives λ = 8A − F. Release would
therefore occur near F ≈ 16 in both meshes, half the registered peak of 32.
That holds as long as the stretched bonded shape stays admissible, which I
have not checked.

**The instantaneous reaction is a drag-partition value.** In the velocity
solve, λ = 8A − F + (M_gx v_x) up to sign. The pulled-back drag couples the
gap to the shape modes strongly, through whole-shell translation and the
double-counted interface and rim. While the cells are still flowing, about 94%
of the load is carried as shape velocity rather than as a pull on the bond.
In the saved fixed-iteration midpoint paths:

- λ − λ_unloaded stays at about −0.06 F at every saved time (range −0.054 to
  −0.062 at 16 sectors, −0.057 to −0.074 at 32).
- The load moves q by only 8e-4 over the whole horizon.

So the system never leaves the instantaneous regime. The 1/128 horizon,
inherited from the rim rate screens, is orders of magnitude shorter than the
time the doublet needs to stretch and transmit the load.

**What follows (my inference, not simulated):**

- The opening test needs a longer horizon or a slow, quasi-static load ramp,
  not a larger load.
- Under the registered law, a load held near 32 long enough for the shape to
  relax should open the contact if the mesh survives.
- A load near 270 would open it quickly, but through viscous partition. That
  outcome would depend on the double-counted drag and on ℓ, so it would be
  the least physical version of the test.
- A registered forecast for the long-horizon test should include the static
  threshold 8A.

**The energy failure was also predictable.** For explicit Euler, the
work-energy residual scales roughly as F²·dt. The morning loaded study had
residuals of 1.33e-6 and 1.66e-6 at peak load 2. Scaling to peak load 32
(×256) predicts 3.4e-4 and 4.3e-4. The pilot observed 5.0e-4 and 5.4e-4 at
the same clock. The metric differs (double-counted drag), so the agreement is
only in order of magnitude, but it was enough to know before the run that a
1e-6 budget would fail.

### Midpoint and fixed-iteration retraction

- **The midpoint integrator works.** Energy residuals fall by 4 per halving,
  endpoint ratios are about 4.0 at 32 sectors, and the results agree with
  DOP853.
- **The strict-audit failure is round-off.** Two volume summations differ by
  1e-15 across a 2e-13 stopping threshold, and the coordinates agree to
  8e-14. The fixed two-Newton-update retraction removes the threshold
  decision. Its replay and moving panel both pass (266/266), with endpoints
  changing by at most 6.3e-14.
- **The effort is out of proportion.** This is careful work, but it addresses
  audit metadata, not physics. The assessments say so.

### Event certification

The helper's policy is good: transverse crossings, grazing, double roots,
fail-closed behavior. The availability screen correctly labels all 1,792
saved intervals unresolved, because no enclosures exist.

Practically, though, the sampled reaction ranged from 13.77 to 15.97 with a
smooth load. A crude bound (the reaction's time derivative times dt) would
certify no crossing on every interval. The full interval-arithmetic
machinery is only needed near an actual release, which the current paths
never approach.

### Addendum: reaction sampling screen (19:49–19:51)

This study landed while I was writing. It reads the same 12 bonded paths,
classifies every interval as unresolved, and adds frozen-geometry synthetic
controls. Its independent audit is still pending. The minimum reaction is
again 13.77, and the clock agreement is 2.9e-8.

It is careful, but it is a third consecutive study on certifying a reaction
that stays near 14–16 with a smooth load. It still names "a stronger-load
moving run" as the next step, which the analysis above argues against.

## 5. Process

- **Pre-calculation would have saved several runs.** Four failures in this
  window were predictable from quantities already in hand:
  1. Shared-gap opening: the static prerequisite recorded λ(0) = 15.6. With
     the static threshold 8A and the instantaneous slope, both available
     before the moving panel, the outcome was known.
  2. Shared-gap energy: F² scaling from the morning study.
  3. Loaded-doublet coarse clock: first-order Euler from a known residual.
  4. Cohesive coarse clocks: RK4 order.

  This is the same Stage 0 point the roadmap makes for identity tests.
- **The same serialization bug hit three studies in one day.** NumPy booleans
  aborted report writing in the contact event, cohesive and shared-gap static
  runs. Each needed a registered serialization rerun. One shared serializer
  used by every producer would prevent this.
- **The time spent is lopsided.** Since 15 November about 40 studies have
  gone into fixed-topology manufactured doublets. Contact loss in the
  deformable solver is still not demonstrated, and identity work has not
  advanced since the mode ramp.

## Suggestions, in order

1. **Register the fold-crossing ligand ramp.** This is still the most
   informative identity test, at about a minute of CPU. It remains
   unregistered.
2. **Redesign the opening test around the static threshold.**
   - Use the midpoint integrator, a slow load ramp to a plateau, and a horizon
     long enough for shape velocities to decay. Check the decay in a no-event
     run first.
   - Register a forecast that opening occurs near F ≈ 8A.
   - Drop the 270 pilot.
   - Consider whether the double-counted bonded drag is wanted. It is what
     makes the instantaneous threshold so large.
3. **Decide ℓ, or state the rate dependence.** Any chemistry coupled to
   contact rates should carry the h_eff/ℓ dependence explicitly until ℓ is
   calibrated. That calibration needs contact-radius time courses, which is a
   user input.
4. **Use one shared JSON serializer in every producer.**
5. **Keep the certification helper, but wire it in only for runs that
   approach release.**

## Scratch

There are no scratch files. The numbers come from:

- `rim-consistent-metric-matched-clock-v1` (assessment table).
- `archive/study-reviews/2026-11-16-deformable-shared-gap/start-reaction-diagnostic.json`
  and `deformable-shared-gap-static-v2/result.json`.
- The saved `reaction`, `time`, `x` and `load_gradient` arrays of
  `fixed-iteration-midpoint-panel-v1/load{0,1}_n{16,32}_dt32768.npz`, computed
  inline.
