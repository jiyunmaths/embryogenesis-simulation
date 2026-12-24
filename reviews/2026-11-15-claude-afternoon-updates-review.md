# Review: updates of 15 November (08:30–16:30)

Claude session, 15 November 2026, about 16:45. This review covers the work
done since the
[integration battery review](2026-11-15-claude-identity-integration-battery-review.md).
A concurrent agent session in this repository did the work: about 30 output
folders and 60 documents. My calculations below are post hoc and
unregistered. I did not open held-out data.

Covered:

1. `free-four-cell-unseen-v1`, the panel I registered, which was run at 08:24.
2. Two identity studies: `identity-mode-ramp-v1` (with its refinement) and
   `identity-noise-independent-robustness-v1`, plus the formation
   reconciliation note.
3. The rim and contact mechanics chain, read through its key assessments
   (force metric, moving balanced cap, line friction, nested finer time,
   matched-clock protocol) and the summaries in `docs/current_state.md`. I did
   not audit each of its roughly 25 studies separately.

## Summary

- **The unseen four-cell panel qualifies cleanly.** It was run exactly as
  registered. Every forecast item came true, including the angle-trend gate
  that failed last time. My forecast of 0.30 for qualification was too
  pessimistic.
- **The mode-ramp study (roadmap step 1a) could not have failed.** Its source
  ramp peaks at 0.0015, which holds the population at ligand 0.0603, well
  inside the stable coexpressing branch (0.0575–0.0663). Its own branch data
  show the edge needs a source of about 0.005.
- **The noise-seed replication is sound.** The direction of its responses
  follows from the circuit's built-in N→ligand feedback, though, so only the
  size of the effect is informative.
- **The rim chain has diagnosed its problem well but keeps screening one
  fixture.** The underlying issue is that rim motion is ill-posed without line
  dissipation. With the friction length fixed at 0.20, the response
  increments barely shrink (3.28e-5, then 3.04e-5). The 32→64 "pass" is
  therefore not evidence of convergence.
- **Correction to my roadmap:** formation is not confined to Ω = 100 (details
  in section 2).

## 1. Unseen four-cell panel (`free-four-cell-unseen-v1`)

**Provenance.** The run went 08:24–08:31, one attempt. The protocol SHA-256 is
unchanged (`c6fad2c5…89d3`), and all four pinned sources hash-match the
registration. The receipt records `qualified: true` and
`original_gates_would_qualify: false`.

**Forecast check.** Every item came true.

| Item | Forecast | Observed |
|---|---:|---|
| All six paths complete | 0.85 | yes |
| Step ratio ≥ 1.5 | 0.75 | 2.00 / 1.97 / 2.00 |
| Quadratic rim gates | 0.75 | 0.319 / 0.090 / 0.038, decreasing |
| Remaining speed | 0.90 | 3.4–4.7e-6 L |
| Raw facet would fail | 0.85 | fails on all paths |
| Full speed fails at mesh 9 or 12 | 0.70 | fails at both |
| Angle trend passes | 0.50 | passes (error 0.0271 → 0.00896 rad) |
| Exact embedding and clock | 0.90 | pass |
| **Qualified** | **0.30** | **yes** |

The numbers are close to the q = 0.6 rim study (0.300/0.079/0.031), which
supports the conclusion that the raw-facet and full-speed failures are
properties of the measurements, now on an unseen preparation.

**Supplementary work is appropriately separated.** This covers the paired
surface comparison, the literal mechanics audit, and the exact certificate for
the 18 pairs the floating-point reader flagged. My runner's exact predicate
also reported zero nonlocal intersections. The assessment correctly says that
the shape-speed proxy does not prove that tangential mesh motion leaves the
represented surface unchanged.

**Scope.** This is endpoint and late-window equilibrium on one fixed-topology
preparation. It says nothing about the convergence of transient rates, which
is exactly where the rim chain finds trouble (section 3). For coupling
chemistry to moving contacts, rates matter.

## 2. Identity

### Mode ramp

The study and its numerical repeat are carefully executed. The original
budget failure is preserved, the refinement passes, and the independent audit
passes. The problem is the design.

From `equilibrium_branch.json` in the refinement output:

| Ligand F on the coexpressing branch | Source needed to hold it | Largest eigenvalue, uniform | Largest eigenvalue, shared transverse |
|---:|---:|---:|---:|
| 0.05855 (start) | 0 | −0.093 | −0.089 |
| 0.06030 | 0.00147 (≈ ramp peak) | −0.090 | −0.099 |
| 0.06555 | 0.00474 | −0.076 | −0.078 |
| 0.06605 (last root) | 0.00496 | −0.064 | **−0.053** |

The branch is lost just above 0.0663, matching the coexpressing fold from the
state map (0.066281). The registered ramp stops at about one third of the
source needed to reach that region. Every sampled eigenvalue was strongly
negative, and the protocol says this was inspected before registration. The
outcome (all perturbations decay) was therefore known in advance.

**What would discriminate.** In the shared pool, the transverse block is the
clamped one-cell Jacobian. Its eigenvalue must reach zero at the one-cell fold
(0.06628). Along the branch, the source still rises with F, so the uniform
block, which includes ligand feedback, need not become singular there.

My inference, not checked by simulation: a ramp that carries the population
past a source of about 0.005 should hit a transverse (symmetry-breaking)
instability before any uniform jump. Cells that go G would then reduce shared
ligand and hold the rest back. That is a deterministic, Ω-independent route to
a mixed population, with built-in proportion feedback. The trend is visible in
the table: the transverse eigenvalue rises faster than the uniform one near
the end.

This is the test roadmap step 1a intended. It should be registered with a
probability forecast before anyone runs it. I deliberately did not simulate
it, so as not to spoil a prospective test.

### Noise-seed replication (Ω = 300)

The design is clean: 32 new seeds, both clocks, the eligibility disagreement
reported, and an independent recount. Removing the N cells recruits +2.6 new
N cells per preparation. Adding four N copies yields +4.25 more G hosts than
adding four coactive copies.

The direction of both responses is what the N→ligand feedback produces.
Removing N lowers shared ligand, which favours N and the loss of
coexpression. Adding N raises it, which favours G. The informative content is
the size and completeness of the compensation. The older removal study gave a
recovery ratio of 1.02 at Ω = 300, close to full restoration of the
proportion. A registered proportion-restoration endpoint, such as the final
N fraction relative to before removal, would make this a direct test of
roadmap step 1d.

### Reconciliation note: correction to my roadmap

The roadmap said formation "appears only at one uncalibrated noise level
(Ω = 100)". That is too strong. In the older zero-G/N sweep, the weak
criterion (at least 5% non-coactive cells) is met in the shared pool at
Ω = 1000, and in both shared and ring contexts at 300 and 100. Cells of both
types in substantial numbers still need strong noise:

- G-dominant is 0% at Ω = 1000, 4.5% (shared) or 0.6% (ring) at 300, and 46%
  (shared) at 100.
- The strict retained-opposition criterion has only been tested at Ω = 100.

The accurate statement is that two-type formation depends steeply on an
uncalibrated noise scale. I have added a correction to the roadmap file.

## 3. Rim and contact mechanics chain

**What it established:**

- **Moving-rim response rates do not converge** with an area-only nodal
  metric. Exact subdivision raises instantaneous dissipation from 0.26 to 2.46
  (force-metric study). The baseline shape response roughly doubles at each
  refinement: −8.55e-5, −1.76e-4, −3.40e-4 at 16, 32 and 64 sectors.
- **The method note derives the cause correctly.** A finite line force gives a
  nodal load of order h against a lumped area of order h², so rim velocity
  scales as 1/h. In other words, the continuum problem with only areal drag
  has no finite contact-line speed whenever the rim is unbalanced. Some line
  dissipation is required for the problem to be well-posed. It is a modelling
  necessity, not an optional repair.
- **The original doublet fixture has no Young balance at all** (γ_contact 2.4
  > 2γ_medium). Its contact shrinks until the quality guard stops it at a
  98% area reduction. Rate tests on that fixture could not converge.

**The friction screen is not converging yet.** With ℓ = 0.20, S is −5.87e-5,
−9.15e-5 and −1.22e-4 at 16, 32 and 64 sectors.

- The increments are 3.28e-5 and 3.04e-5, a ratio of 0.93.
- A convergent sequence would show shrinking increments (about 0.5 for first
  order). The simple model v ~ f/(h + ℓ) predicts about 0.8 here.
- The 32→64 pair passes the 50% relative screen only because S has grown.
- The rim edge length is roughly 0.2, 0.1 and 0.05, so h ≈ ℓ at 16 sectors.
  Only the finest mesh is in the friction-dominated regime.
- Before any more same-fixture screens, a fourth mesh, or a larger ℓ (for
  example 0.5–1), is needed to show the increments shrinking.

**Process concerns:**

- The chain has run about 25 studies on one or two manufactured fixtures in
  about four hours.
- Several follow-ups were registered after a failure, with tolerances
  "designed following the previous outcome". The new matched-clock protocol
  (16:30) says so explicitly. Each such follow-up is labelled honestly, but
  together they risk working the screen rather than the model.
- File times can't confirm registration order for some pairs (for example,
  the rim-localization protocol and output both at 10:43). Hash pins inside
  each registration are the real evidence.

**The decision the chain needs is a physical one, not another screen:**

1. Accept line dissipation (or an equivalent normal-velocity or ALE metric)
   as part of the model.
2. Fix ℓ from a physical argument or a calibration target, for example a
   doublet compaction time scale.
3. Run one convergence study at that ℓ on a balanced fixture, with enough
   meshes to show shrinking increments.

**Contact loss is still blocked by mesh quality.** The prescribed
contact–gap–contact benchmark passes. Both force-driven contact loss and the
high-tension pilot stop at the triangle-quality guard. The strip remeshing
extends the run by only 0.125 time units. Contact loss still lacks a
topology-change method.

## Suggestions, in order

1. **Register the fold-crossing ramp.** Peak source above about 0.005
   (beyond F = 0.0663), with a probability forecast for transverse versus
   uniform loss of stability. This is the single most informative identity
   test available, and it costs about a minute of CPU.
2. **Pause the rim screens until the line-dissipation decision is made.**
   Then run one convergence study at a fixed, justified ℓ.
3. **Add a proportion-restoration endpoint** to the next removal/addition
   study.
4. The unseen four-cell result can be cited as qualifying the corrected
   equilibrium observables on two preparations. It does not qualify moving
   contacts.

## Scratch

There are no new scratch scripts. All numbers above come from
`equilibrium_branch.json`, `result.json` and the assessments' tables.
