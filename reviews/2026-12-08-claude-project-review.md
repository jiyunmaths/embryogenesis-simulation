# Project review, 8 December 2026 (Claude)

Scope: README, `docs/current_state.md`, `docs/live_cavity_module.md`, the 7–8 December
assessments (shell cavity, cavity–identity, ligand compartment, coupled scorecard,
fate timing, Saiz coupled calibration, commitment memory v1/v2), the 8 December
constants check, and my earlier reviews (memory index). No simulations were rerun.
`commitment-graded-v1` was running during the review and is not covered.

## Status by objective

| Objective | Status | Basis |
|---|---|---|
| Signalling symmetry breaking (activator–inhibitor, phase field, histories 1101–1103) | **Established within the model; line essentially complete.** The October concern about the missing basal production term was addressed (claim 5, rho = 0.01, weak-coupling argument). | `fresh_zygote_formation_assessment.md`, `network_continuation_assessment.md` |
| Cell identity (four-variable N/G circuit) | **Conditional.** Opposing profiles form and persist under supplied or shared ligand. In the live coupled model fates settle at t ≈ 11.6–16, before the cavity. Well-mixed ligand still gives 32:32, so position is not needed. Saiz calibration fails: treatment effect 0.525 in every litter, MAE 23.75, against 23.09 for the others-mean baseline. Commitment memory v2 gets 14.43 at best, against 13.78 for exposure-hours. Fates form about one stage early, with no coexpressing phase. | `coupled_objectives_scorecard_assessment.md`, `saiz_coupled_calibration_assessment.md`, `commitment_memory_v2_assessment.md` |
| Shape symmetry breaking | **Negative.** The axis is first-cleavage memory; tension changes tissue shape by at most 0.14%. | `reviews/2026-12-02-claude-shape-symmetry-breaking-deep-review.md` |
| Blastocyst cavity | **Conditional, inside the model.** One cavity requires a 50 nm gap and a pump ramp of about an hour. Position is set by sub-percent seed-size margins. Enclosure rests on an assumed 2.6× tension. Final size comes from the shell envelope law. | Claim 6, `blastocyst_shell_cavity_assessment.md` |
| Contact mechanics (vertex doublets) | **Not coupled.** Only fixed-contact doublets are qualified, and the 16→32 spatial gate failed. | `current_state.md` |

## Main findings

1. **About a month of work is not under version control.** The last commit is 9 Nov.
   About 2,900 paths are untracked, including the current model
   (`embryo/live_cavity.py`, `embryo/pocket_body.py`,
   `benchmarks/blastocyst_dividing_zygote_cavitation.py`) and 773 files under
   `embryo/` and `benchmarks/`. At least three agents edit concurrently. Protocol
   SHA pins point at files that git cannot restore. This is the highest-risk item.

2. **The README no longer describes the model behind the current results.**
   - Its Methods section covers the phase-field activator–inhibitor model only. The
     December studies use the live model: power-cell geometry, the amount-based N/G
     network and lens/pocket hydraulics. That model is documented only in
     `docs/live_cavity_module.md`.
   - The README says no registered study uses the shell law, but `shell-cavity-v1`
     (7 Dec) does.
   - The 7–8 Dec results are absent: Saiz failure, scorecard, commitment memory.
   - `current_state.md` was last edited 20 Nov; plan and ledger date from late November.
   - The header promises "five core claims", while the text lists 1–5, then a
     paragraph, then claim 6.

3. **Individual trajectories in the live model are not robust.**
   - The module notes that the path "is sensitive to last-bit differences".
   - Inner/outer status is not converged with the timestep in histories 1313 and 1314.
   - Cavity position changes with the step, and dt 0.5 (the archived reference) is unusable.
   - Per-history claims are therefore weak evidence: which cells are inside, where the
     cavity sits and which cell becomes which fate. Use ensemble statistics instead
     (≥20 histories, distributions with intervals). The GPU gradient (299 s → 83 s per
     run) makes that affordable.

4. **The live model's time and pressure scales are wrong.**
   - The hydraulic unit is 400 s against about 5,760 s, so the cavity grows roughly
     ×14 too fast in real time.
   - The osmotic coefficient is still the archived 50 Pa, against about 0.7 MPa.
     The six retune items in `RETUNE_WITH_CALIBRATED_OSMOSIS` remain undone.
   - The model cavity opens after fates settle; in the embryo the lumen starts before
     fates resolve (E3.0, under 32 cells).
   - Fates resolve in about 2.4 h, against roughly 20 h of asynchronous resolution.
   - Division stops at 64 cells.
   - Until the time ordering is right, "the objectives are loosely coupled" describes
     the model's timing, not biology (cf. Ryan et al. 2019).

5. **Many registered outcomes are forced by construction.**
   - Earlier reviews found that memory batteries restate the one-cell bistable window,
     division gain is capacity-scaled noise, and N/G steering is forced by sign.
   - Forecast hit rates and Brier scores therefore overstate predictive success.
   - Commitment-memory v2 forecasts were re-made after v1 outcomes (13/13, not blind).
   - Several protocols or scorers were edited after outcomes: power network, moving
     lumen gate, Stage 5 scorer.
   - Before registering a simulation study, write down the reduced prediction (the
     one-cell map, sign argument or containment bound). Run only where that prediction
     is not decisive, and label forced items as such in the scorecard.

6. **The project is too large for anyone to review.**
   - 1,498 docs, 608 tests, 14 GB of archive.
   - Assessments are long and heavily qualified.
   - The volume of verification now exceeds the volume of scientific questions.
     Examples: doublet-mechanics qualification has run for weeks without a coupling
     target, and cavity-site studies tune margins below 1%.

## Strengths

- Independent verification of nearly every result, with failures and negative results
  kept on record. The Saiz failure is reported plainly.
- The October recommendations were acted on: basal production, weak-coupling argument,
  and positive and negative controls.
- The user's direction to couple the three objectives was implemented with neutral
  switches and isolating arms.

## Recommendations, in order

1. **Commit now** in logical chunks (live model code, December protocols and
   assessments, reviews). Keep large outputs out of git. Agree a commit rule between
   the concurrent agents.
2. **Rewrite the README around the live model.** Describe its equations and units in
   Methods. Move the phase-field activator–inhibitor line into one "completed line"
   section. Add the December results, and refresh or retire `current_state.md`.
3. **Fix fate timing before more cavity–identity coupling.**
   - Use measured half-lives (NANOG 2–3 h, GATA6 ~10 min) and asynchronous competence
     over 32–100 cells.
   - Continue division past 64 cells.
   - Retune the hydraulic clock and osmotic constants.
   - Then re-score the early Saiz litters. Keep the late litters closed until early
     ones pass. Their direction is already disclosed in Saiz's body text, so they are
     no longer fully blind.
4. **Move to ensemble claims.** Run ≥20 histories per condition, wire the GPU gradient
   in behind a neutral default, and qualify it against CPU first.
5. **Pause the doublet-mechanics qualification** unless a named coupled result needs it.
6. **Enforce blind forecasts.** Freeze protocol and scorer before outcomes. Any
   post-outcome edit gets a new version name, and only the original is scored.
