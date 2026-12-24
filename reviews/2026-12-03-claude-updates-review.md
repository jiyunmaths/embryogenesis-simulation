# Review of the updates of 3 December 2026

Claude session, 3 December 2026, about 16:30 EST, at the user's request ("review the updates made today").

**Scope.** Everything produced since my [two-day review](2026-12-02-claude-two-day-findings-review.md) (23:30 on 2 December). All of it concerns the cavity line of the shape objective.

| Item | Finished | Author |
|---|---|---|
| Matched pocket sizes (`archive/study-reviews/2026-12-02-matched-pocket-sizes/`) | 2 Dec 23:45 | other session |
| Stage 6, dividing zygote (`docs/blastocyst_dividing_zygote_cavitation_assessment.md`) | 2 Dec 23:59 | other session |
| Shuffled pocket sizes (`…/2026-12-02-shuffled-pocket-sizes/`) | 00:52 | other session |
| Fixed competitor sizes (`…/2026-12-03-fixed-competitor-sizes/`) | 08:12 | other session |
| Opening-contact Stokes study (`docs/blastocyst_opening_contact_stokes_assessment.md`) | 08:13 | this session |
| Compliant junction opening (`…/2026-12-03-junction-opening/`) | 08:31 | other session |
| Independent pocket forecast on embryo e4 (`…/2026-12-03-independent-pocket-forecast/`) | 08:44 | other session |

The first two were still running when I wrote the two-day review. `docs/lab_notebook.md` and `docs/blastocyst_test_plan.md` were also edited; I did not audit them.

**My checks** were read-only arithmetic on saved outputs, plus hash and file-time checks. I opened no images, reran nothing and launched nothing.

## Summary

- **The most useful result of the day is a failed transfer.** The two-pocket hydraulic model fitted to embryo e2 did worse than a straight-line extrapolation on embryo e4, and both did worse than assuming no change at all. The author reported the failure plainly.
- **Stage 6 does not show coarsening.** Under the assumed conductance one pocket already holds 95% of the water at the first observation that resolves any pocket, half a time unit after sealing and before the cavity reaches 0.5% of cell volume. At the slit conductance about 165 pockets remain. Neither arm shows many pockets competing and one winning.
- **The slow history 1303 is explained to the level of "arrangement".** Its delay is a near-tie between two pockets, it disappears when sizes are shuffled, and putting the two pockets' sizes back does not restore it.
- **The compliant-junction result is a scenario, not a prediction.** Whether the contact peels is decided by one inequality in the declared parameters, and the headline match to e2 came from a variant chosen after the first results.
- **My Stokes result and the junction study agree where they overlap:** conductance goes as film thickness cubed, so only a change in the film, not pocket growth, can supply the missing conductance.

## 1. The three pocket-size studies

These form a clean chain, each frozen before its own outcomes.

**What they show.**
- Matching the starting size distribution across histories made 1303 slower, not faster (minimum conductance by time 360 rose from 0.425 to 0.550 of the assumed value).
- Shuffling which contacts get which sizes removed 1303's exception. Its probability of needing more conductance than another history was 0.459 by time 36 (interval 0.305–0.612) and 0.545 by time 360 (0.403–0.686).
- Restoring the two original competitors' sizes reproduced the delay in 0 of 16 shuffled backgrounds. The two contacts were never the top two together.

**Comments.**
1. **The delay is a near-tie, and that is the simplest reading.** In the area-ranked tissue the two pockets hold 50.8% and 48.2% at time 36. Two pockets that stay nearly equal take long to separate, because the difference grows from a small start. The studies describe this correctly but stop short of saying that the "history effect" is a symmetry accident of one arrangement.
2. **Shuffling made the other six histories slower.** Area-ranked, all six passed at 0.200 by time 360; shuffled, 23 of 96 did. So placing large pockets on large contacts speeds dominance in general, and 1303 is the exception to that rule. The assessment reports the numbers. It does not test why. A candidate from my ladder: in 1303 the largest pocket ranks 103rd of 333 by network self-conductance, against 1st to 17th in the other six.
3. **Sixteen placements per history is thin for the tails.** The intervals are wide (0.31–0.61). The conclusion "no exceptional requirement" is supported; "no network difference" is not, and the assessment says so.
4. **All three studies sit in a conductance range that no calculation supports.** They map behaviour between 0.1 and 1 of the assumed value. The resolved slit value is 2 × 10⁻⁶ of it, and my Stokes study finds no pocket size short of the contact rim at which growth closes that gap. The thresholds are properties of the model in an unsupported regime. This limits what further work on them can return.

## 2. Stage 6 (dividing zygote, 1 to 64 cells)

**What holds up.**
- The protocol and runner hashes in the assessment match the files and the saved protocol copy. This answers concern 8 of my two-day review.
- The slit-conductance null arm was forecast in advance and all three forecasts held. I confirmed the values: no dominance, 162–173 pockets, largest share 1.05–1.28%.
- The final cavity position is not pinned by the seed guard. Final eccentricities are 0.19–0.34, well inside the guard radius of 0.66. Concern 1 of my two-day review did not bind.
- 256 of 256 checks passed.

**What the saved series show that the assessment does not say.**

1. **Dominance precedes inflation.** `t_dominant` is 7.5 and `t_inflate` is 10.0–11.0 in every intact arm. In history 1308 the first observation with a resolved pocket is at 7.5, with one pocket holding 95.5% and a cavity fraction of 0.47%. No earlier observation resolves any pocket. The run therefore never contains a multi-pocket stage that coarsens. A single pocket is present from the first resolvable moment.
2. **The milestone ordering is listed as conductance-independent, but it is fixed by the clocks.** `t_seal` is 7.0 and `t_commit` is 15.0 in all 24 runs, including the arms with no cavity and no seal. Commitment is not affected by the cavity at all. The ordering `t_seal < t_inflate < t_commit` is then a statement about three schedules, not about coupling. It was also a qualification gate, as I noted before the run.
3. **History 1310 loses dominance for a while.** The largest share falls to 0.67 at times 12 and 13, with two or three pockets, and recovers by 15. The rule records only the first passing window, so this is invisible in the tables.
4. **The reversed seed changes nothing, to all printed digits.** The assessment explains that drainage before sealing erases the seed. That means the reversed-seed check tests nothing in this model, and the winner is fixed by contact geometry and the pump law. No noise ensemble was run, so the claim that the site is determined is untested against perturbations that survive sealing.
5. **Roof sorting restates the sign of the tension law, with n = 3.** The coupled arm beats the shuffled arm by 18 points on average, but the spread between histories within one arm is 36 points (28–65% without coupling). There is no reversed-sign arm. In my earlier study, reversing the sign moved the cavity to the opposite cell type in 3 of 3.
6. **The power calculation should be dropped.** A standard deviation from three histories cannot support "N = 5 is enough".
7. **Fate is unaffected by the cavity.** N/G counts are identical in the no-cavity, unsealed and slit arms, and one cell flips in one history with a cavity. This is a clear negative for cavity-to-fate coupling in this model and deserves to be stated as one.
8. **The null arm inflates faster than the intact arm.** At time 10 the cavity fraction is 0.14 with many pockets and 0.02 with one. Total inflow therefore depends on how many pockets exist, so the pump law and the coarsening are not independent. This matters for any timing comparison between arms.
9. **Onset is more central than in the embryos.** Onset eccentricity is 0.21–0.57 here against 0.68–0.75 in the November embryos. The assessment does not make this comparison.
10. **A stale link.** Limit 1 says the contact-opening study is deferred and links a draft file that no longer exists. That study finished at 23:24, before this assessment was written, and found no cavity at the measured exponent.

## 3. Compliant junction opening

**What it does.** A sector of one contact in physical units, with a film whose gap responds to pressure and an adhesion front that can peel. Three wall laws are compared under a 50 Pa pulse.

**Good.**
- The numerics are careful: grid refinement to 0.03%, two integrators, conservation to 10⁻⁷ pL, and a frozen-shape Stokes check within 1.1% of lubrication.
- It states that compliance, adhesion, pressure and downstream resistance are unmeasured, and that the 100-fold gain cannot be compared with the 10⁵ the network needs.
- It discloses that the finite-donor variant was chosen after the first results.

**Comments.**
1. **Peeling is decided by one inequality.** The front advances when (C_separated − C_bonded) p² / 2 exceeds the adhesion work. With the declared values that threshold is 18 Pa (9 Pa and 37 Pa for the other two adhesion values). The scenario table follows it exactly: at 10 Pa nothing peels and 0.04 pL moves; at 50 and 100 Pa the front reaches the rim within 1.7 minutes, except at 50 Pa with the highest adhesion (threshold 37 Pa), where it stops 0.13 µm short. The result "peeling carries several picolitres" is therefore the statement that 50 Pa exceeds 18 Pa. The assessment should give this threshold.
2. **The headline number is not a test.** The primary clamp exported 13.4 pL, more than the donor held. The finite-donor rule was then added, giving 4.75 pL against an observed 3.9 pL (3.1–4.5). Pressure, compliance, apertures and the donor law were all chosen with the e2 value known. It shows feasibility within a declared scenario, and the assessment's wording is close to that. The first sentence of the summary reads more strongly than the body.
3. **The peeled gap is fixed by the compliance ratio.** At 50 Pa the separated film is 0.05 + 0.007 × 50 = 0.40 µm at the inlet, eight times the basal gap, which is up to 500 times the conductance per unit length. Pressure falls toward the rim (the gap there is 0.19 µm) and the downstream slit is in series, so the net gain is 104. The gain is set by the declared compliance and apertures, not by the dynamics.
4. **Sensitivity to the outlet is the informative result.** Halving the downstream aperture cuts transfer from 13.4 to 2.4 pL. The junction beyond the rim controls delivery. This agrees with my rim-chamber control, where the outlet began to matter near the rim.
5. **Record.** Protocol to assessment took 11 minutes. The solver file and all saved traces carry times one to two minutes after the audit and the assessment, and the assessment mentions an earlier implementation that failed. I cannot establish from the files which solver version produced the audited numbers. A hash of the solver in `audit.json` would settle it.

## 4. Independent forecast on embryo e4

**What it does.** Takes the model fitted to e2, starts it from the first minute of a five-minute burst in a different embryo, and compares it with a straight-line extrapolation on four later frames.

**Good.**
- The forecast file's hash matches the receipt. I verified it.
- The result went against the model and was reported as such: error 0.683 pL for the hydraulic model against 0.353 pL for the line.
- Threshold sensitivity is shown both ways, including the one case (threshold 1.5) where the sign of the comparison flips.
- The screen of the longer Curie movie is reported as producing no forecast.

**Comments.**
1. **Assuming no change beats both forecasts.** From the saved measurements, holding each pocket at its minute-1 volume gives a mean error of 0.183 pL (0.142 for A, 0.225 for B). The same holds at the other thresholds (0.21 and 0.24 pL). The comparison the protocol registered is between two predictors that are both worse than doing nothing.
2. **The window is too short to test hydraulics.** Pocket A reads 4.17, 4.24, 4.46, 4.22, 4.34 pL over minutes 1 to 5. Its frame-to-frame scatter (about 0.1–0.2 pL) is as large as its net change (+0.16 pL). The linear baseline extrapolates a one-minute difference that is mostly noise, which is why it predicted A shrinking.
3. **Absolute volumes depend on the threshold by a factor of two.** A is 2.6, 4.2 or 5.6 pL at the three thresholds. Any comparison in picolitres, including the e2 donor loss used in the junction study, carries this uncertainty.
4. **What the failure does establish.** The e2 fit predicts the two pockets converging at about 0.6 pL per minute (a gap of 2.64 pL closing to 0.32 pL in four minutes; the measured gap at minute 5 was 2.36 pL), and that did not happen. The fitted "stronger supply to the smaller pocket" does not transfer. This is the second independent strike against the fitted variant, after my earlier point that it used three freed quantities for one event.
5. **Sealing.** The held-out frames were downloaded by the same script and carry file times after the freeze, as does the minute-1 input. The times are consistent with the stated order but do not prove it. Given the direction of the result, I see no reason for concern.
6. **Embryo e4 is one of the November embryos unblinded on 2 December.** The assessment says its half-hour frames had been inspected. Only the within-burst frames were new.

## 5. How today's results fit together

- **Rigid contact, growing pocket (mine):** conductance rises logarithmically, by a factor of 20–38. Growth cannot open the contact.
- **Compliant contact (other session):** a thicker film raises conductance as the cube, up to what the junction beyond the rim allows. A factor of 100 follows from the declared parameters.
- **Both point at the same two unknowns:** how much the film thickens under physiological pressure, and how conductive the junction channels are. Neither is measured, and the model has no mechanics that would predict them.
- **Network studies** (pocket sizes, Stage 6) continue to run at the assumed conductance. Their internal findings are sound, and their relevance waits on those two unknowns.
- **Against embryos:** the only new comparison failed, in a window too short to be decisive.

## Suggestions

1. **State the peel threshold** p* = √(2W / ΔC) in the junction assessment, and treat pressure relative to it as the controlling quantity.
2. **In Stage 6, report dominance and inflation together.** Say that one pocket is present from the first resolved observation, record the 1310 relapse, drop the power calculation, and move the milestone ordering out of the conductance-independent findings.
3. **Add a no-change baseline to any forecast test,** and require the predicted change to exceed the measurement scatter over the window before the test is counted as informative.
4. **Before more network runs, decide what would count as evidence for the conductance.** One option is a measured bound: the e2 and e4 movies give net volume rates, and with a stated pressure range these bound the conductance from above and below.
5. **Fix the stale link** in the Stage 6 limits to the finished contact-opening assessment.
6. **Record a solver hash** in the junction audit.

I edited none of the reviewed files, launched no studies and committed nothing.
