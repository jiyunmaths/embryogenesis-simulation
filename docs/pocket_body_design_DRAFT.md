# Pocket as its own body: design draft

Claude session, 6 December 2026, at the user's choice ("Go with the first, pocket as its own body"). This is a design for review. Nothing here is built.

## Problem

In the live model's lens mode a pocket is a number stored on one cell–cell contact. Three things follow, all seen in the [live lens study](blastocyst_live_lens_nucleation_assessment.md):

- When the contact disappears as cells move, the pocket's water is spread over neighbouring contacts and the pocket breaks up (history 1312).
- A pocket cannot grow beyond its contact. At about 1.5 pL the lens is as wide as the contact, and nothing lets it reach other cells.
- The pocket's water has no volume of its own in the mechanics. The envelope grows by the water, and the cells are swollen to fill it.

## Proposal in one paragraph

Keep the lens model for small pockets. When a pocket reaches a set size, or its contact is lost, promote it to a **body**: an extra compartment in the same power-diagram geometry that represents the cells, with its own position, its own volume equal to its water, and interfaces with whichever cells surround it. A body then persists and moves with the tissue, can touch any number of cells, and merges with another body when they share a face. The reference mechanics already carries one such compartment (the `has_lumen` path, used from 1.5% of embryo volume); this generalizes it to several and wires it to the gap network.

## Design

### 1. Two stages

| Stage | Size | Representation |
|---|---|---|
| Seed | unopened | as now: no water, quasi-static gap pressure |
| Lens | from seed size to the promotion size | as now: a volume on one contact |
| Body | above the promotion size | a power-diagram compartment |

- **Promotion** happens when the lens radius reaches a set fraction of its contact's size (proposed: 0.8 of the radius of a circle with the contact's area), or when its contact is about to be lost in a contact update. The second rule replaces the redistribution that broke up the 1312 pocket.
- **At promotion** a site is added at the contact's centre with a volume share equal to the pocket's water. The geometry is re-solved. Water, envelope volume and the cells' own volumes are unchanged by the event.
- **Demotion** is not planned. A body that shrinks below half the promotion size closes into the gap, with its water returned to the budget and logged.

### 2. Geometry and mechanics

- **Volumes.** Each body's share of the envelope is its water. Cells' shares are their dry volumes plus the remaining lens-stage water, as now. Total volume is checked each step as it is today.
- **Interfacial tension.** Body–cell faces carry the reference lumen tension (0.85 against 0.70 for cell–cell faces) with the reference identity factor. This is what rounds the body and makes it prefer some neighbours.
- **The embryo surface.** A mechanics step that would put a body on the outer surface is rejected, as the reference does for its lumen. Each rejection is counted. This stands in for the outer epithelium keeping the cavity enclosed; see open choice C.
- **Merging.** Two bodies sharing a face above a small area merge: volumes add, the site moves to the volume-weighted centre, and the event is logged.

### 3. Hydraulics

The gap network gains one node per body.

- **Membrane exchange.** A body exchanges water across each face with a cell, with the same per-membrane permeability the contacts use, and the pump on a face set by the cell's polarity (the polar gate, applied per membrane).
- **Gap links.** Along each edge where a body meets two cells, it links to the contact between those two cells, with the same slit conductance law as contact-to-contact links.
- **Pressure.** A body's pressure is the same power law in volume as the lens, plus the envelope term. This keeps pressure continuous at promotion. See open choice B.
- **Integration.** Bodies are extra unknowns in the existing integrator; nothing else changes.

### 4. Signalling and read-outs

- A body's water adds to the signalling capacity of the cells it touches, by face area (today: split between the two cells of the contact).
- New read-outs per body: volume centre and depth, the cells it touches with their identity and inner or outer status, the fraction of its surface facing inner cells, and a roundness measure.

## Open choices

**A. Promotion size.** Proposed: lens radius at 0.8 of the contact's radius, roughly 0.5–1 pL. The reference inserts its lumen at 1.5% of embryo volume, about 4 pL, so this asks the geometry solver for compartments four to eight times smaller than it has been used for. If the solver struggles, the fallback is a larger promotion size with the lens law stretched over the gap, which is the weaker option physically.

**B. Body pressure law.** Proposed: keep the lens coefficient. A sphere of the same volume has a coefficient 2.8 times larger. The true value depends on the body's curvature, which flat-faced power cells cannot give. Keeping the lens value makes promotion smooth and is the conservative choice; it likely understates the pressure of a rounded body.

**C. Bodies at the embryo surface.** Proposed: forbid, as the reference does. The alternative is to allow contact and add a leak to the outside. The static studies put the first opening between two outer cells unless outer contacts are sealed, so with the default settings many bodies will press against this rule. I would run with the sealed configuration as the main case.

**D. Scope.** Proposed: lens mode only. The archived water-and-salt mode is left as it is.

## How it will be checked

1. **No promotion reproduces today's lens mode exactly** (promotion size set to infinity).
2. **Water and volume budgets** close at promotion, merge and closure.
3. **Pressure is continuous** at promotion.
4. **The 1312 case** no longer breaks up: the pocket survives the loss of its contact as one body.
5. **Two bodies placed on neighbouring contacts merge** in a constructed test.
6. **Timestep agreement** at 0.25 and 0.125 on the body's cells and volume, in the seed-spread configuration.
7. **Solver robustness:** a scan of promotion sizes on the five histories, counting geometry-solve failures and rejected steps.

Checks 1–5 are build tests. Checks 6 and 7 are a registered study.

## Risks

- **Small compartments in the geometry solver.** Unknown until tried; check 7 measures it.
- **Flat faces.** A power diagram cannot represent a curved cavity wall, so body shape and pressure are approximate. This is the main physical limit of the design.
- **Cost.** Each body adds a compartment to every geometry solve. A handful of bodies should be cheap; the six-pocket 20 nm case less so.
- **The envelope term** still sets the final volume and is still the archived one.

## Order of work

1. Geometry: several bodies in the power solve, promotion, surface rule (checks 2, 3).
2. Hydraulics: body nodes in the gap network (check 1).
3. Contact-loss promotion and merging (checks 4, 5).
4. Registered study (checks 6, 7).

## Build checks, 6 December (development runs, step 0.25; not a registered study)

| Check | Result |
|---|---|
| No promotion → identical to the lens model (1314) | pass, every recorded quantity equal |
| 1312 `sealed`, the break-up case | pass: one opening, one enclosed body, 3.2 pL, 14 cells |
| Promotion by contact loss (size promotion disabled) | pass: body at t = 21.5 with 1.6 pL; in this artificial setting a second lens later held a third of the water |
| Merging | exercised 89 times in a 5 nm stress case without failure; the 20 nm cases gave three bodies that never touched |
| Water ledger (independent) | closes to 10⁻⁶ pL or better in every run |
| Enclosure rule | **flaw found and fixed**: tissue motion carried surface-born bodies onto the surface and all relaxation steps were then rejected (80 rejections). The model now moves such a body inward first; exposed area zero afterwards, reference case unchanged |
| Pressure–mechanics work | **fails on the coefficient** (below) |

**Work check.** On captured live states I changed a body's volume by ±1% at fixed sites and measured the change in interfacial energy (±3% gives the same numbers).

- The mechanical dE/dV of a body equals the Laplace pressure of a sphere of its volume with the cavity tension, 2 × 0.85 / R, to 1–3% for the single body (11.74 against 11.58 at 1.5 pL; 9.03 against 9.05 at 3.2 pL) and within about 20% for small bodies in the three-body case. The body's face area is 1.2–1.7 times a sphere's.
- The hydraulic law has the same dependence on volume (v^(−1/3)) but the coefficient of a 35° lens. At equal tension a sphere's coefficient is 2.8 times the lens's (116 Pa against 41.6 Pa at one water unit). So choice B (keep the lens coefficient) gives a body a pressure 2.8 times lower than the shape the mechanics gives it would have, if the cavity tension is the 0.5 mN/m used in the hydraulics.
- The envelope part does not correspond either: mechanically, expanding the envelope costs a constant dE/dV (5.8 model units at every volume); the hydraulic envelope term is a spring rising from 0 to about 590 Pa by 3.2 pL. This is the archived envelope term, already listed as not re-derived.

Consequence: with the lens coefficient a body is too easy to fill and too weak a competitor for water against lenses, by up to 2.8 times in pressure. Choice B needs revisiting before a registered study.

## Choice B revised, 6 December: lens-to-sphere blend (user: "Yes, blend to sphere")

A body's pressure coefficient is the lens coefficient at its promotion volume v_b and rises to the sphere coefficient (2.79 times larger at equal tension) as it grows: factor 1 + 1.79 × (1 − v_b / v). Parameters `body_pressure_law` ("blend" default, "lens" for the old law) and `body_blend_power`. The blend is on growth, not on roundness as first proposed: the work check showed the mechanics is sphere-like from promotion on whatever the shape, so the blend only removes a pressure jump at promotion. Pressure is continuous at promotion; the factor is half-way at twice the promotion volume. Merged bodies carry the sum of their promotion volumes.

Development runs (step 0.25, not registered):

| Case | Lens law | Blend |
|---|---|---|
| 1312 `sealed` | one body, 3.20 pL, 622 Pa at t = 22 | one body, 3.10 pL, 622 Pa |
| 1314 `base` | — | one body, 3.11 pL, 622 Pa |
| 1312, 20 nm gap | three bodies 1.14, 1.02, 0.70 pL | four bodies 0.77, 0.79, 0.80, 0.24 pL |
| 1312 `sealed`, contact-loss promotion only | body 2.13 pL, share 0.67 | body 2.02 pL, share 0.64 |

- The `lens` setting reproduces the earlier run exactly. The water ledger closes in every run; no body reaches the surface.
- At 3.1 pL the body's local pressure is now 92% of the sphere value its mechanics implies (36% under the lens law).
- The final size barely changes (3%) because the end state is set by the envelope spring: both laws end at 622 Pa. The law matters for competition: under the blend several bodies grow more evenly (bigger bodies no longer have the lower pressure advantage to the same degree).
- Still open: the envelope term (mechanics: constant cost; hydraulics: spring) and whether small bodies, whose mechanical cost ran up to 20% above the sphere value, need a shape correction.
