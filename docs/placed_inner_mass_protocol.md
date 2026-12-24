# Can the model hold an inner mass under a thin outer layer once the cells are put there by hand? (placed-inner-mass-v1)

**DROPPED on 13 December 2026 at the user's decision. This study was never registered and never run.** Its build
check was stopped without a result and no output folder exists. The text below is the unregistered draft, kept for
the record; the sentence about registration does not apply. The runner, tests and verifier are likewise unused.

Drafted on 13 December 2026, after my review of Codex's engulfment replays
(`reviews/2026-12-13-claude-codex-engulfment-replays-review.md`) and the user's go-ahead ("Yes, test it"). It was
registered before any run, and the registration time is in `registration.json`.

- Runner: `benchmarks/placed_inner_mass.py`.
- Tests: `tests/test_placed_inner_mass_study.py`.
- Verifier: `reviews/2026-12-13-claude-placed-inner-mass-verify.py`.

## Question

At the embryo's fill rate no tested rule keeps cells under the outer layer. With the polarity lock the right cells
exist (40–59 apolar ICM-class cells, on one side, making half the cavity lining), but each keeps a face on the
outside. Two readings are open:

1. **The covered arrangement is not a resting state of this model.** Either the cell representation cannot hold a
   thin outer layer over a second layer at 450 pL, or the model's energy is higher there.
2. **It is a resting state that the runs never reach.** Cells are exposed on the way up and nothing brings them back.

This study puts the cells under the outer layer by hand at a fixed cavity volume, lets go, and watches.

## What was known before drafting

All of this is post hoc reading.

- **Codex's lock run of history 1313** (k = 0.725, to t = 27): 40 ICM-class cells at 128 cells, all with an outside
  face, 22% of the outside surface, 35% of the cavity lining, side cosine −0.98. The first step with at least
  450 pL is t = 25.75 in every full-pump run so far (451.5–451.9 pL).
- **The other lock arms** (k = 1.0 and 1.5, histories 1313 and 1314): 50–59 ICM-class cells, 0–5 with no outside
  face. An exposed ICM-class cell's outside face is 0.4–0.7 of another cell's, whatever k is.
- **Hand placement has worked before at 64 cells.** In sealed-outer-layer-v1 a centre move of exposed sealed cells
  (3% per move, up to 30 per step) kept 18–25 cells covered to the end, lining a 234–360 pL cavity as a second
  layer. Two of 20 such runs in outer-thinning-v1 failed on a geometry check under heavy moving, and every finished
  one had the cavity touching the surface at some step. Those placements were never released.
- **My rough energy count** (sphere geometry, not the model's energy): the covered arrangement is higher in energy
  at k = 0.725, about level at k = 1.5 and lower at k = 3.
- **My engulfment screen** (engulfment-threshold-v1) was still running when this was drafted, with 8 of 25 runs
  finished. I had read its five `k15` runs and Codex's seven replays. Its `lock` arm, the first part of every run
  here, had not finished in my screen.

## Design

**First part, common to every run.** engulfment-threshold-v1's `lock` arm unchanged: the radial chassis, early
clock, full pump, 128 cells, k = 0.725, ICM-class cells unable to gain polarity. Histories 1311–1315, step 0.125,
GPU energy gradient, end at t = 34.5.

**At t = 25.75** (the placement):

- **Pump off.** The pump capacity is cut to zero, so the cavity stays at about 452 pL.
- **Tension.** k is set to the arm's value.
- **Placed cells.** The cells that are ICM-class at that step. No cell divides after t = 24.625, so the set is fixed.
- **Placement.** Before each descent step, any placed cell with an outside face has its site moved 3% towards the
  embryo centre, up to 30 times per step. A move is undone if the geometry cannot be fitted or if it would put the
  cavity on the embryo surface. The descent step that follows may not enlarge any placed cell's outside face.

**At t = 26.75** (the release, after 8 steps): the placement stops and the model's own step takes over. The run
continues for 7.75 units (12.4 hours) with the pump still off.

| arm | k from t = 25.75 | released |
|---|---|---|
| `held` | 0.725 | no |
| `r_k07` | 0.725 | yes |
| `r_k15` | 1.5 | yes |
| `r_k30` | 3.0 | yes |

That is 20 runs. `held` and `r_k07` are the same run up to the release, which gives five built-in repeats.

**Energy comparison.** At every step from the placement on, the run records the model's interfacial energy of the
current geometry under k = 0.725, 1.5 and 3.0, with the contact tensions and polarity of the first placement step
used throughout. The single-layer geometry is the one at the start of the placement and the covered geometry is the
one at the release. In `held` both were made at k = 0.725, so comparing them at the three tensions is a like-for-like
test of which arrangement the model's energy prefers.

**The lock stays on in every arm**, so a placed cell that comes back out stays apolar and ICM-class.

## Measurements

- **Covered.** A placed cell with no face on the embryo's outside surface.
- **Share kept.** Placed cells covered at the end over placed cells covered at the release. It is undefined when
  fewer than 8 were covered at the release.
- **Energy change.** Energy of the covered geometry over energy of the single-layer geometry, minus one.
- **Label changes.** Cells whose end label differs from the same cell in `held`.

## Forecasts

"In ≥4/5" means in at least four of the five histories.

| item | claim | P |
|---|---|---|
| P1 | all 20 runs finish with a clean solver, a closed water ledger and complete records | .40 |
| P2 | `held`: at least 90% of the placed cells are covered at the release, in ≥4/5 | .50 |
| P3 | `held`: at least 90% of the placed cells are covered at the end, in ≥4/5 | .40 |
| P4 | `r_k07`: less than half of the cells covered at the release are covered at the end, in ≥4/5 | .75 |
| P5 | `r_k15`: at least half are still covered at the end, in ≥4/5 | .35 |
| P6 | `r_k30`: at least half are still covered at the end, in ≥4/5 | .55 |
| P7 | `r_k30`: at least 16 placed cells are covered at the end, in ≥4/5 | .45 |
| P8 | `held`: the covered geometry has lower energy than the single layer at k = 3.0, in ≥4/5 | .65 |
| P9 | `held`: the covered geometry does not have lower energy at k = 0.725, in ≥4/5 | .70 |
| P10 | `held`: the covered geometry has lower energy at k = 1.5, in ≥4/5 | .45 |
| P11 | `r_k30` keeps a larger share than `r_k07`, in ≥4/5 | .70 |
| P12 | `r_k30`: at most 2 of 128 end labels differ from `held`, in all five histories | .80 |
| P13 | no run of `held` or `r_k30` has the cavity touching the embryo surface | .45 |

**Not blind.** The forecasts were set after reading the runs listed above. No run of this chassis with a placement,
a pump cut at 450 pL or k = 3 existed when they were written.

**Undefined values.** An item is unscored if a run it needs did not finish. An undefined share or energy counts
against the claim, in either direction.

## Reasoning

- **P1, P13.** The placement is the kind of forcing that broke two earlier runs and put cavities on the surface. The
  new guard undoes a move that would expose the cavity, which may also stop the placement short.
- **P2, P3.** Covering 40 cells needs the other 88 to span the whole surface, about 4.8 µm thick. Nothing like that
  has been fitted at 128 cells. The earlier placements worked at 64 cells with a smaller cavity.
- **P4–P7, P11.** Below the working threshold the cells should come back out, as they do on the way up. At k = 3 an
  exposed apolar face costs 4.0 against 1.15 plus 0.70 for a covered one. The descent takes 62 steps after the
  release; whether that is enough to see a slow exit is uncertain.
- **P8–P10.** From the rough count in my review. The count ignores how the cavity and the mass reshape.
- **P12.** Labels have not moved after 64 cells in any earlier study, and the pump cut is shared with `held`.

## Interpretation fixed in advance

- **P2 fails.** The placement did not produce the covered arrangement. Either the representation cannot hold it at
  this volume or this way of placing cells cannot reach it; the placement counts (moves with no fit, moves blocked
  by the cavity) say which. The release arms are then uninformative.
- **P2 holds and P6 fails.** The arrangement can be built but is not a resting state even at k = 3. Outside tension
  is then not what holds an inner mass in this model, and the next candidates are the tension of the contact between
  the two layers and attachment of the mass.
- **P6 holds and P5 fails.** The arrangement rests at a strong asymmetry only. The engulfment screen failed for lack
  of strength, and the next run is the lock with k = 3 from pump onset.
- **P5 holds.** The arrangement rests at k = 1.5, where the screen lost the cells on the way up. The failure is then
  one of path, and the next step is to protect the inner cells while the cavity grows, not to raise tension.
- **P4 fails.** Covered cells stay covered even at the chassis tension. The loss on the way up is then entirely a
  matter of path.
- **P8–P10 against P4–P6.** If the energy prefers the covered geometry but the cells still come out (or the
  reverse), the two geometries compared are not the resting states and the energy comparison is set aside.
- **P12 fails.** The mechanical change moves fates, and identity has to be re-read on any chassis that adopts it.

## Limits known in advance

- **The placement is not a mechanism.** It moves cells by hand. Nothing here says how an embryo would do it.
- **The pump is off after the placement.** A covered mass that rests here is not shown to survive further filling.
- **The lock is an assumption**, as in the screen.
- **Coarse step only.**
- **One way of placing.** Sites are moved towards the embryo centre. A different placement might reach arrangements
  this one cannot.
- **The covered geometry is not relaxed under k = 1.5 or 3** when its energy is read at those tensions.
- **No cell divides after the placement.** The last division is at t = 24.625. Codex's stage replay
  (inner-surface-stage-v1, read on 13 Dec after this design was built and before registration) places most first
  losses of cover at cleavage steps, and my recount of the no-cavity archive shows that cleavage also exposes inner
  cells without water. A mass that rests here is therefore not shown to survive a cleavage round. Nothing in the
  design, the forecasts or the code was changed after reading that result; only this limit was added.

## Rules

- **Registration and runs.** Registered before any outcome. Each run happens once. Failures are kept and none is
  rescued.
- **The build check** runs history 1316 at step 0.5, every arm, through summary and scoring.
  - It asserts only the mechanism's bookkeeping: 128 cells, the lock, k after the placement, the placed set, the
    cavity volume fixed after the pump cut, the placement acting only while it holds, the energy at the arm's own k
    equal to the model's, and the arms agreeing until they should differ.
  - It prints no outcome, and no count was read from it.
  - It was run on the CPU with the batched gradient, because the GPU was full with the screen's runs. The study's
    runs use the GPU, as declared.
- **The verifier** was written before outcomes and is pinned.
- **Pinned files:** this protocol, the runner, the verifier and the tests; engulfment-threshold-v1's runner and
  everything it pins except the archived control runs.
