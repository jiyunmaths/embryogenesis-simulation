# Review of the main findings of 1 and 2 December 2026

Claude session, 2 December 2026, about 23:30 EST, at the user's request ("review the main findings in today and yesterday").

**Scope.** Everything produced on 1 and 2 December for the shape objective (the blastocyst cavity line). No identity or signalling study was run in these two days.

**New since my last review file (16:50 today):**
- `archive/study-reviews/2026-12-02-conductance-ladder/` (21:33–21:37): a replay of my registered ladder and an equal-volume control.
- `archive/study-reviews/2026-12-02-intermediate-conductance/` (22:33–23:13): a 37-point conductance grid.
- `docs/blastocyst_dividing_zygote_cavitation_protocol.md` (Stage 6). Its run started about 23:22 and is still going.
- `archive/study-reviews/2026-12-02-matched-pocket-sizes/` (23:24). Its run is still going.
- My own two studies: resolved conductance and noise (21:31), contact opening and pressure limit (23:24).

**Covered in earlier files and only summarized here:** the 1 December network, mechanics and moving-lumen studies, Stage 5, the full-depth movie, the expansion comparison, the e2 tracking, and the e2 hydraulics studies.

**My checks for this review** were read-only arithmetic on saved outputs. I opened no images, launched nothing and read no outcome of the two running studies.

## Summary

- **The two days moved the cavity line from "one cavity forms and is steered" to "the cavity is conditional on an unmeasured conductance".** The published single cavity needs at least 0.40–0.53 of the assumed conductance within the published horizon. The project's own resolved slit calculation gives about two millionths of it.
- **No model variant tested so far produces a cavity position of its own.** The winner is the largest starting pocket, or wherever an imposed tension law puts it. At exactly equal starts, solver roundoff picks the winner.
- **The real-embryo comparisons hold up as observations and mostly fail as tests.** The Stage 5 lock was honest, but its passes follow from geometry or from September-derived windows. The one event with discriminating power, the e2 overtaking, contradicts the frozen model.
- **Two findings are new and solid.** The e2 rank exchange (a pocket about four times smaller overtook the leader), and the conductance threshold (a sharp, reproducible transition between 0.1 and 0.5 of the assumed value).
- **Stage 6 is running on the assumed conductance.** Its protocol now says so and carries a null arm. Several of its other readouts are fixed by construction, and it uses no noise seeds.

## 1. What each main finding rests on

| Finding | Date | Status after these two days |
|---|---|---|
| Hydraulic two-pocket results reproduce | 1 Dec | Holds. |
| 64-cell phase-field topology screen | 1 Dec | Artifact of resolution (peak phase value 0.73). |
| Power network gives one cavity in 6 of 7 histories | 1 Dec | Reproduces exactly, twice. Conditional on conductance (section 2). |
| N/G tension steers the cavity | 1 Dec | Forced by the sign of the law. Reversing it moves the cavity 1.46 envelope radii, to N-high cells, in 3 of 3 branches. |
| Moving lumen reaches the inner cells | 1 Dec | Inward motion is imposed by growth against a nearly fixed outer edge. |
| Stage 5 lock before unblinding | 1 Dec, 23:16 | Honest. The scorer was edited after opening. |
| Stage 5 Tier A (chimera) | 2 Dec | Post hoc proxy, and the winner follows from pressure ∝ tension. |
| Stage 5 Tier C (inward shift, eccentricity band) | 2 Dec | Near-automatic once a cavity is enclosed and grows (bound 1 − r/R). Windows came from September. |
| Clipping control | 2 Dec | Sound. |
| Full-depth movie | 2 Dec | Direction only. No frame fully imaged; the envelope swings 224–618 pL. |
| e2 "inward migration" | 2 Dec | Rank exchange between two pockets. Same-pocket shift is −0.026. |
| Frozen two-pocket model against e2 | 2 Dec | Fails in 216 of 216 settings. Observed gain of at least 25.8 pL against a bound of 18.3 pL. |
| Fitted narrowing-channel variant for e2 | 2 Dec | A fit with three freed quantities to one event. Not a test. |
| No cavity at the resolved slit conductance | 2 Dec | Holds, registered. Share stays at an equal split for ten horizons. |
| Cavity site is set by starting noise | 2 Dec | Holds, registered. 26–30 distinct winners in 32 draws. |
| Opening plus a pressure limit | 2 Dec | No cavity at the measured exponent. A dominant pocket only with a cubic law, late, with all other pockets still open. |

## 2. The conductance results taken together

Four studies now bear on this, two of mine and two from the other session. They agree.

**Replay of my ladder.** The other session rebuilt the junction matrix at each conductance and reran the original solver. It reproduced every dominance time and winning cell pair in all 98 rows, with a largest share difference of 9.3 × 10⁻⁷. I did not rerun their replay. Its numbers match my saved outputs.

**The 37-point grid.** I checked its endpoints against my ladder.
- At 0.1 and 1.0 of the assumed conductance, its shares match mine to 9.2 × 10⁻⁷ and its onsets match in all 28 comparisons.
- Dominance is monotone in conductance in every history at both horizons.
- First pass within the published horizon: 0.400–0.525 in six histories. History 1303 never passes.
- First pass within ten horizons: 0.175–0.200 in six histories, 0.425 in 1303.
- The protocol was frozen before the new outcomes, and it says so. My ladder's endpoints were known to its author, which the protocol also states.

**What follows.**
- The assumed conductance sits about a factor of two above the threshold for the published horizon. The published result is close to the edge of its own parameter.
- The gap to the resolved slit value is about five orders of magnitude at ten horizons (0.175 against 2.15 × 10⁻⁶).
- The threshold depends on the deadline. Model time has no calibration to hours, so "by 36" has no biological meaning yet. This is now the largest uncalibrated quantity after conductance itself.

**The equal-start control is the most informative new item.**
- With exactly equal volumes and uniform tension, the equations keep every pocket equal. The slit rows confirm this to 4 × 10⁻¹⁸.
- At the assumed conductance, fine BDF broke the symmetry in history 1301 and produced a 99% winner by time 36. Coarse BDF and LSODA stayed symmetric.
- The assessment treats this correctly as a solver artifact and does not count it.
- It also explains a result of mine. In my noise ensemble at one part in a million, 12 of 224 runs failed the clock-agreement gate. Growth from roundoff to dominance in about 23 time units means the uniform state is strongly unstable. Any perturbation, physical or numerical, selects the winner.
- **Consequence for every network result:** a winner's identity is only meaningful when the seed that selected it is stated and is much larger than solver error. The area seed (1%) meets that. Equal-volume starts do not.

**One caution on my own second study.** The condition that produced a dominant pocket (cubic opening, 16-fold water limit) was not the one I forecast. My explanation, that a lower limit stalls the losing pockets' pumps sooner, is post hoc and untested.

## 3. The real-embryo line

Nothing changed here since my 16:50 review, and the other session acted on several points at 16:53 (the Stage 5, clipping, expansion and test-plan documents were edited). I have not re-read those edits in full, so I do not restate the status of each earlier comment.

The standing conclusions:
- **Peripheral onset is the one robust observation** (onset eccentricities 0.68–0.75 in the November embryos).
- **The e2 overtaking is the one event that discriminates between models.** A smaller pocket gained far more than the larger one lost.
- **Neither is explained by any variant run so far.**
  - The network amplifies the larger pocket.
  - My noise ensemble at the assumed conductance favoured buried contacts (median 0.52–0.61 against 0.69–0.70).
  - The pump-stall variant produces inequality through inflow, which is the right kind of mechanism for e2, but it also favours the larger pocket.

## 4. The two studies still running

I read their protocols only. These are comments on design, made before outcomes.

### Stage 6 (dividing zygote, 1 → 64 cells, eight arms, three histories)

**Good:**
- The conditional labelling is explicit. `G_cond = 120` is declared assumed, the readouts that depend on it are listed, and a null arm at the slit value carries three frozen forecasts.
- Pockets are tracked by overlap, not by largest volume. That addresses the e2 lesson.
- A sealing knockout arm and a shuffled-feedback arm are included.

**Concerns:**
1. **Cavity position is bounded by construction.** The 3D lumen seed is initialized inside 0.60 of the envelope radius and guarded to 0.66. Any eccentricity or "inward" readout from the 3D compartment is capped by that guard. Combined with the containment bound, the position readouts cannot fail in the outward direction.
2. **Final cavity size is an input.** The pump is capped at a cavity fraction of 0.256 (0.129 in the reduced arm). The final fraction should not be reported as an outcome, and "reduced inflation" is a parameter change, not a prediction.
3. **A biological ordering is listed as a gate.** Gate (vi) requires sealing before inflation before commitment, and a resolved dominance time. Those are results. If one fails, it should be reported as a finding against the model, not as a failed qualification.
4. **No noise.** The run uses zero chemical noise and the deterministic area seed with a reversed-sign check. My ensemble shows the winner is seed-determined. Two seed signs cannot show how much of any steering effect is seed and how much is feedback. A small noise ensemble on `hydraulics_only` and `two_way_coupled` would.
5. **The two-way arm uses the archived tension sign only.** The sign-reversed control moved the cavity to the opposite pole. Without a reversed arm, steering toward G-enriched contacts restates the sign of the law.
6. **New parameter values.** `J = 2.15` and `G_cond = 120` differ from the Stage 4a values (0.015 and 320π), and the pocket reference volume is new. The protocol says the conductance was chosen so the network coarsens on the developmental time scale. The pump value needs the same disclosure.
7. **Power calculation from three histories.** A between-history standard deviation from n = 3 is too uncertain for a sample-size statement.
8. **Record.** The output folder held only `protocol.md` when I looked (identical to the docs copy). The runner was last modified at 23:22, the minute the run began. I found no hash record of the runner at launch. If one exists elsewhere, it should be linked.

### Matched pocket sizes (why is history 1303 slow?)

- The design is sensible: one reference size distribution built from inputs alone, with each network's contacts and rank placement kept.
- It correctly notes that a residual difference could come from the network or from where the size ranks sit.
- **A data point from my ladder that bears on it.** In 1303 the winner is the largest starting pocket but ranks 103rd of 333 by network self-conductance, and it is an exposed contact. In the other six histories the winner ranks 1st to 17th. Poor connection of the leading pocket is a candidate explanation. This is post hoc, from one history.
- Its five workers run at normal priority (nice 0). Every other study in the project runs at nice 19.

## 5. Where the shape objective stands

- **Tissue shape:** no model-generated symmetry breaking. The axis is first-cleavage memory. Nothing in these two days touched this line.
- **Cavity formation:** conditional on a conductance about 10⁵ times the resolved value, or on an opening law steeper than the one measurement supports.
- **Cavity position:** not predicted. It is seed, imposed tension sign, or a construction guard.
- **Agreement with embryos:** direction of growth only, which is geometric. The discriminating event (e2) is against the model.

## Suggestions

1. **Resolve an opening contact.** One Stokes solve of a slit whose gap grows with pocket volume would give the conductance law directly. Every network result, Stage 6 included, depends on it. This is the highest-value single calculation available.
2. **Calibrate model time.** State what one time unit is in hours, from the pump rate and an observed inflation rate. Until then, "dominance by 36" and the threshold of 0.40–0.53 cannot be compared with embryos.
3. **For Stage 6, report conductance-dependent and construction-bounded readouts separately,** and move gate (vi) to the results. Add a reversed-sign tension arm and a small noise ensemble before interpreting any steering.
4. **State the seed with every winner.** Treat equal-volume starts as invalid for winner identity, following the equal-start control.
5. **Register a rule that could make the smaller pocket win.** The pump-stall result shows inflow can drive inequality. A test needs a rule fixed in advance that favours the smaller pocket under stated conditions, scored on an event other than e2.
6. **Test the post hoc readings from my second study** (pump selection, self-similar drainage) before they are used anywhere.

I edited none of the reviewed files, launched no studies and committed nothing.
