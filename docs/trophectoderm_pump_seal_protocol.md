# Trophectoderm/ICM layer, stage 2: TE pumping and a TE–TE seal (trophectoderm-pump-seal-v1)

Drafted on 12 December 2026, after the user chose "Stage 2: TE pumping". It was registered before any run, and the
registration time is in `registration.json`. This is stage 2 of `docs/trophectoderm_layer_design.md`.

- Runner: `benchmarks/trophectoderm_pump_seal.py`.
- Tests: `tests/test_trophectoderm_pump_seal_study.py`.
- Verifier: `reviews/2026-12-12-claude-trophectoderm-pump-seal-verify.py`.

## Question

Stage 1 gave every cell a TE/ICM identity that follows its position. In stage 2 that identity is made to act on
shape: two of the model's water rules are keyed on the TE class instead of on position.

- **Pump.** TE cells pump; in the embryo the Na/K-ATPase sits in the trophectoderm.
- **Seal.** TE–TE junctions are sealed by tight junctions, so they need a higher pressure to open.

The design asks two things:

1. Does the lumen then open at contacts with ICM cells?
2. Does it keep the ICM on one side?

Rules keyed on position or polarity never kept an inner mass or moved the cavity off-centre (inner-cluster-v1,
seal-contractility-v1, outer-thinning-v1). An identity-keyed rule can only differ from a position-keyed one where
identity lags position.

## The model's water rules, and the stage-2 keys

These are the lens-law water model and the pocket bodies of the frozen reference, unchanged. An outer cell is a cell on
any rim contact, as in the model.

**Pump.** In the model, the pump is keyed on position:

- Each cell–cell contact pumps with gate 0.5 × (the number of outer cells in the pair). This is the `polar` gate.
- A cavity body pumps through its faces with outer cells, weighted by face area.

**Opening.** A contact's seed opens when its gap pressure reaches θ c / ∛(seed). Here θ = 1 + 0.22ρ, where ρ is the
contact's NANOG–GATA6 contrast. The seed radius varies by 3% between contacts. The model's own `junction_barrier`
multiplies the opening pressure of outer–outer contacts.

**What decides the site.** At a 50 nm gap the gap pressure is uniform to 0.3% (junction-threshold-site-v1). So the
site where the cavity opens is decided by the opening thresholds, not by the pump gate.

**Pump capacity.** The pump capacity (4.813 µm³/s) caps total inflow at 17.3 pL/h.

**The stage-2 keys:**

| key | rule |
|---|---|
| pump `te` | gate 0.5 × (the number of TE-class cells in the pair); a body pumps through its faces with TE-class cells, area-weighted |
| seal `te` | the opening pressure of TE–TE contacts (both cells TE class) × 2 |

**Classes.**
- They are stage 1's, unchanged: TE if u > 0.4 and u > v; ICM if v > 0.4 and v > u; unresolved otherwise.
- Unresolved cells neither pump nor seal.
- A water step uses the classes at the step start. A cell born at that step takes its mother's class, just as
  position keys use the step-start geometry.

**How the keys are applied.**
- The subclass takes the network the model builds and re-keys it.
- At every water step it first checks that it reproduces the model's position gate (to 1e-12); a mismatch stops the
  run.
- No model file is edited.

## Where identity and position differ

These counts come from trophectoderm-layer-v2's rad runs, read before this protocol was drafted. Those runs are
identical to both clocks here up to t = 9.125.

**At 32 cells (t = 9.125, the early pump onset):**
- Outer cells: TE 11–15, ICM 0–2, unresolved 7–9.
- Inner cells: TE 0–4, ICM 1–3, unresolved 5–7.
- About a third of the cells are unresolved. The identity pump therefore silences 7–10 outer cells.

**At t = 18 (the late onset):**
- Outer cells: TE 38–45, non-TE 0–4.
- Inner cells: ICM 19–22, no TE.
- Identity is close to position.

**At the end, late clock:** 7–14 ICM-class cells sit on the surface. They were pushed out and did not convert.

## Control behaviour

From oriented-division-v1 radial_polar, read before drafting.

**Early clock (pump on at t = 9.125):**
- The first opening is at 9.26–9.31. The first body is promoted at 9.375, at depth 0.46–0.56.
- Inner cells: 8–12 at 32 cells, 3–7 at 64 cells, 0–1 at the end.
- The cavity recentres: depth is about 0.2 by t 12–14 and 0.01–0.04 at the end. It ends at 694 pL.

**Supply clock (pump on at t = 18):**
- The first opening is at 18.15–18.16. The first body is promoted at 18.25, at depth 0.54–0.65.
- Inner cells: 19–22 at 64 cells, 9–13 at t = 28.125, 2–5 at the end.
- Depth is 0.12–0.15 at t = 28.125 and 0.06–0.09 at the end. The inner cells are opposite the cavity (cos −0.88 to
  −1.0). The cavity ends at 448 pL.

So the model has a one-sided arrangement while the cavity is small. It loses it as the cavity grows, recentres and
pushes the inner cells out.

## Design

| arm | pump | seal |
|---|---|---|
| `pos` | position | none (the chassis, run again) |
| `te_pump` | TE class | none |
| `te_seal` | position | TE–TE × 2 |
| `te_both` | TE class | TE–TE × 2 (stage 2 as designed) |
| `pos_seal` | position | outer–outer × 2 (the model's `junction_barrier`) |

**Chassis.** Radial divisions, unequal polarity inheritance and embryo sign k = 0.725, as in stage 1 (rad).

**Clocks.** Each arm runs on both clocks:
- `early`: the pump comes on at 32 cells (t = 9.125).
- `supply`: the pump comes on at t = 18.

**Runs.** Histories 1311–1315, 64 cells, end at t = 34.5, step 0.125, GPU energy gradient: 50 runs.

**FGF4.** Unchanged: every cell secretes, as in the frozen reference.

**Comparisons.** Each stage-2 arm is compared with `pos` in the same history and clock. `pos` is also compared with
the archived oriented-division-v1 run.

## Records

Every run keeps stage 1's records:
- per step: classes and inner flags;
- at the marks 9.125, 12.125, 18.625, 28.125 and 34.5: u, v, y, labels and inner flags;
- the history and the cavity trace.

It also keeps:

- **Key trace, one row per water step.**
  - Class counts, the outer count, TE-class inner cells and non-TE outer cells.
  - The conductance-weighted pump under each key, and how far the two differ.
  - Sealed contacts under each key.
- **Water events.** Each opening or closing, with the pair's classes at the step start and the model's position kind.
- **Promotions.** The pair, its classes, how many of the pair are outer, the body's depth at promotion, and whether
  the geometry accepted it.
- **Lining, per water step and body.**
  - The body's water and depth.
  - The classes of the lining cells and their area shares, and how many ICM-class lining cells are inner.
  - The cosine between the body's direction and the mean position of the ICM-class cells (all of them, and the inner
    ones only), taken from the embryo centre.

## Measurements

- **Origin.** The contact where the first body is promoted (accepted). It "includes ICM" if one of its two cells is
  ICM class. A run with no body has no origin; it counts as not including ICM and not the same contact.
- **First opening.** The first `open` event.
- **Label changes.** At a mark, the number of cells, matched by address, whose label differs from the same
  history's `pos` run.
- **Inner cells.** Cells with no free surface, from the history.
- **Inner cells at equal volume.** The inner-cell count at the first step at which the cavity water reaches 150 pL
  and 270 pL. Retention is compared at equal volume, so that an arm that fills more slowly gains nothing from that
  (Codex's comment, 12 December). A run that never reaches the volume has no value, which counts against a claim.
- **Water.** The cavity water at the end, in pL.
- **Replay.** `pos` equals the archived run in addresses, labels and inner flags at every mark, and in end water
  within 0.01 pL.

## Forecasts

"In ≥4/5" means in at least four of the five histories.

| item | claim | P |
|---|---|---|
| M1 | all 50 runs finish with a clean solver, a closed water ledger, one keyed network and one lining record per water step | .80 |
| M2 | both clocks' `pos` runs replay oriented-division-v1 radial_polar (all 10) | .80 |
| M3 | supply, `te_both`: the origin includes an ICM-class cell in ≥4/5 | .85 |
| M4 | early, `te_both`: the origin includes an ICM-class cell in ≥3/5 | .20 |
| M5 | early: `te_seal` and `pos_seal` have the same origin contact in ≥3/5 | .55 |
| M6 | supply, `te_pump`: same origin as `pos` and identical end labels in ≥4/5 | .75 |
| M7 | early, `te_pump`: the first opening is at least 0.02 units later than in `pos` in ≥4/5 | .80 |
| M8 | supply, `te_both`: the first body is promoted deeper (smaller depth) than in `pos` in ≥4/5 | .30 |
| M9 | some stage-2 arm, on some clock, keeps ≥8 inner cells at the end in ≥4/5 | .07 |
| M10 | supply, `te_both`: at least 3 more inner cells than `pos` at equal cavity volume (270 pL) in ≥4/5 | .15 |
| M11 | supply: every stage-2 arm has end labels identical to `pos` in ≥4/5 | .55 |
| M12 | early, `te_both`: at least one end label differs from `pos` in ≥3/5 | .30 |
| M13 | every stage-2 arm, on both clocks, ends within 1% of `pos`'s water in ≥4/5 | .75 |

**The surface flag.** M1 leaves out whether a body ever touched the embryo surface: two of the archived early-clock
control runs (1311, 1312) did, so a faithful replay has it. It is reported per run, not scored.

**Undefined values.**
- An item is unscored if a run it needs did not finish.
- A missing origin or opening counts against the claim.
- M9 and M13 need every arm they name.

## Reasoning

These forecasts are not blind: the control numbers above were read first.

**The site.**
- The gap pressure is uniform, so the opening thresholds decide the site. The TE pump alone should barely move it. It
  should change the timing where it silences unresolved outer cells, at the early onset.
- A barrier of 2 dwarfs the 3% seed spread. So sealed contacts cannot open first while unsealed ones exist, and the
  origin is set by the remaining candidates.
  - On the supply clock, those candidates are mostly contacts with ICM cells (M3).
  - On the early clock there are 1–4 ICM-class cells against 12–16 unresolved ones (M4).
- **M5.** The two seals' candidate sets share most contacts with inner cells. The identity seal adds the outer
  contacts of unresolved cells, so this is about even.
- **M7.** Silencing 7–10 outer cells lowers the conductance-weighted gate by a quarter to a half. The pump then has to
  ramp higher before the first seed opens, by about 0.05–0.1 units.
- **M8.** In seed-spread-site-v1 only about 30% of sites were outer–inner, so the control's origin is mostly
  outer–outer. Where it is already at an inner contact, the seal keeps it, and the depth does not change.

**What happens next.**
- **M9, M10.** The pump and the seal act only on where water enters and where pockets open. The body's position is
  set by the cell mechanics. In every earlier study the cavity recentred as it grew and pushed the inner cells out.
- **M11.** Fates settle before the late cavity. pump-capacity-v1 found labels identical cell for cell despite a 48%
  larger cavity.
- **M12.** The early cavity opens while labels form. one-clock-v1 found it fate-neutral in 4/5 histories.
- **M13.** The capacity cap sets the growth rate, so a delay of 0.1 units costs under 1% of the end water.

## Interpretation fixed in advance

- **M3 holds and M9 and M10 fail.** Identity keys move where the cavity starts, but not where it ends or what happens
  to the inner cells. Stage 2 as designed does not give a one-sided ICM.
  - Retention then needs a mechanical identity rule or an anchoring route.
  - The position versions of the mechanical rules (cohesion, cavity-face tension) already failed.
- **M9 or M10 holds.** The identity keys matter for retention. The next step is to vary the barrier and the pump rule.
- **M7 holds and M6 holds.** Identity keys matter only at the early onset, where a third of the cells are
  unresolved.
- **M11 and M12.** These show whether the stage-2 shape changes reach the NANOG/GATA6 identities.

## Rules

- **Registration and runs.**
  - The study is registered before any outcome.
  - Each run happens once. Failures are kept and none is rescued.
- **The build check** runs history 1316 at step 0.5, every arm on both clocks, through summary and scoring.
  - It prints no outcome.
  - Only bookkeeping was read from it: network counts per water step and body counts.
  - No label, count, site, depth or water was read.
- **The verifier** was written before outcomes and is pinned.
- **Pinned files:**
  - this protocol, the runner, the verifier and the tests;
  - stage 1's runner and the design;
  - the chassis runners and every model file the runs import;
  - the ten archived oriented-division-v1 radial_polar runs.
