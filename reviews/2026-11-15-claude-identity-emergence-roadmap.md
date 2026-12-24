# Roadmap: cell identity emergence by simulation

Claude session, 15 November 2026. This roadmap is based on the reviews from
11–15 November, in particular the
[integration battery review](2026-11-15-claude-identity-integration-battery-review.md),
the [memory and fresh identity review](2026-11-14-claude-memory-and-fresh-identity-review.md),
the [formation-to-division review](2026-11-14-claude-formation-to-division-review.md)
and the [state map and progenitor formation review](2026-11-13-state-map-and-progenitor-formation-review.md).
It is a proposal, not a registered protocol.

> **Correction (15 November, afternoon).** Finding 1 below overstates the
> noise dependence. In the older sweep, weak formation (at least 5%
> non-coactive cells) is met at Ω = 1000 (shared) and at Ω = 300 (shared and
> ring). Cells of both types in substantial numbers still need strong noise:
> G-dominant cells are 0% at 1000, at most 4.5% at 300 and 46% at 100. See the
> [afternoon review](2026-11-15-claude-afternoon-updates-review.md). Step 1a
> was tried as `identity-mode-ramp-v1`, but its ramp stopped well short of the
> fold. The fold-crossing version is still open.

## Where things stand

**What is shown:**

- The published four-variable G/N circuit can hold two opposing regulatory
  states. Those states persist, regrow after a split, and pass through
  prescribed divisions under shared signalling.
- Instruction can store them, carry them forward and rewrite them.
- 13/24 fresh preparations form opposing profiles from identical progenitors.
- The physics is clean throughout: independent audits, clock and solver
  agreement.

**What the reviews found underneath:**

1. **Formation is a near-threshold effect.** The coexpressing progenitor sits
   only 1.8% above the input where it disappears. Formation appears only at
   one uncalibrated noise level (Ω = 100), and which cells end up G or N comes
   from random per-cell differences.
2. **Most memory, inheritance and robustness results were settled before the
   runs.** Every cell stayed in the input range where both states are stable
   (0.0533–0.1032). The perturbations stayed far from the basin edge: the
   unequal split is 3.7 times or more inside it.
3. **Local signalling largely fails.** Retained opposition is 2/24 local
   versus 13/24 shared. Resolution is also incomplete: about half the cells
   stay coexpressing (180/384).
4. **The physical embryo isn't there yet.** Free multicell mechanics, contact
   creation and loss, and division are all unqualified. No zygote has
   developed under the integrated model.
5. **No data comparison is possible yet.** Four mapping inputs are missing.

So the simulations currently show that the circuit can hold an identity. They
don't yet show that identity emerges from development.

## Roadmap

### Stage 0: Make every test able to fail (now, cheap)

- Before each study, compute the stability thresholds and how far each cell
  is from losing its state.
- Register probability forecasts.
- Only run designs whose input or perturbation actually crosses a threshold
  or approaches the basin edge.

This would have prevented most of the forced results above.

### Stage 1: Turn formation into an explained mechanism (chemistry only, fixed graph, fast)

This is the main scientific gap and the most important stage.

- **1a. Deterministic symmetry breaking.** Map the coupled population's
  stability as communication and signalling gain vary. Then test a slowly
  rising FGF4 level that carries the progenitor through its threshold. This
  is biologically motivated, since FGF4 rises with NANOG, and it doesn't
  depend on Ω.
- **1b. Noise scale.** Either justify Ω from molecule numbers, or require
  formation to work across a registered range (for example 30–1000). An
  outcome that only appears at one arbitrary Ω is not emergence.
- **1c. Communication range.** Make signalling range a registered axis:
  shared, local and intermediate. The goal is to find whether a physically
  plausible range resolves cells. This is a planned axis, not a rescue scan.
- **1d. Proportion regulation.** Require at least about 90% of cells
  resolved, with a G:N ratio that stays stable as cell number changes and
  after cells are removed or added. Saiz ablation experiments make this a
  strong test whose outcome isn't settled in advance.

### Stage 2: Identity beyond two stable states

- **Commitment window:** test when instruction can no longer reverse a
  choice, using challenges whose input crosses the threshold.
- **Inheritance of an established N state:** division after formal
  verification. The current birth at 125 comes before N is verified at 150.
- **Optional downstream markers** (Sox17- or Gata4-like) to separate
  commitment from a transient profile.

### Stage 3: A physical embryo (the long engineering path; it can run alongside Stages 1–2)

1. Run the registered unseen four-cell panel (`free-four-cell-unseen-v1`),
   and settle the Young-angle trend gate.
2. Contact creation and loss, with conservative transport.
3. Force-driven cytokinesis across mesh sizes and time steps, with volume,
   energy, lineage and amount checks.
4. Chemistry on moving contacts, designed so that contact changes push inputs
   across a threshold. The current bridge never did.
5. Optional: PrE cells sorting to the surface. That links identity to shape.

### Stage 4: A fresh zygote cohort

Run from one cell with real divisions and independent seeds. Fixed criteria
would cover formation, resolution, proportion, memory and spatial
arrangement, with matched controls. This is the actual claim of emergence.

### Stage 5: Prediction excluded from fitting

- This needs four inputs from the user: the observation/error law, the
  starting ensemble, the physical time conversion and the drug-to-signal
  mapping.
- Then predict MEK inhibition and proportion responses, and score them
  against held-out Saiz data.

## Critical path

Stage 1 decides whether the chemistry produces emergence at all. Stage 3
decides whether that can happen in a real embryo. Stage 4 needs both, and
Stage 5 needs the user's inputs.

Recommended order:

1. The Stage 1a stability map, plus the slow FGF4 ramp.
2. The Stage 1b noise-range requirement.
3. Running the registered unseen mechanics panel in parallel.
4. Stage 1d, proportion regulation.
