# Sixth follow-up: separatrix proximity, the external critical review, tension feedback complete

Claude session, 29 November 2026, about 19:55 EST, at the user's request ("review my new updates").

**New since `followup5.md` (15:31):**
- `reviews/2026-11-29-cell-identity-emergence-critical-review.md` (15:34): a separate critical review, not written by this session.
- `fresh_depletion_proximity_secondary`: protocol and scorer, registered 16:29 as a secondary analysis of the 1304–1306 holdout.
- **Tension feedback:** all 9 branches have finished. There is no final assessment yet, only the interim file.
- **Matched-schedule holdout:** geometry for 1304 and 1305 is complete and 1306 is running. There is still no `predictions-before-depletion.json` and no outcome, so my forecasts M1–M4 remain unscored.

## 1. Correction: my reading of the saddle holdout in followup5 was wrong

The external review found that the registered signed saddle score is mis-specified for this recruitment label. I reproduced its numbers exactly from `fresh-depletion-saddle-holdout-v1/comparison.json` at both chemistry steps.

**Why the signed score fails:**
- 22 of the 49 candidates already end in the target profile in the sham. By definition they cannot be recruits.
- Those candidates sit on the target side of the boundary, so a signed score "toward the target basin" ranks them first.
- This flaw started with me. In followup4 I suggested "each mother's signed distance to the one-cell saddle".

**Unsigned proximity, −|d|, gives a different picture:**

| Score (delayed endpoint) | Within depletion | Pooled | Within, sham-not-target only | Pooled, sham-not-target only |
|---|---:|---:|---:|---:|
| Signed distance (registered) | 14/29 | 95/180 | 14/14 | 92/92 |
| Proximity −\|d\| | **29/29** | **173/180** | 14/14 | 92/92 |

- **All four responders are the closest candidates to the separatrix in their depletion,** with |d| = 0.040, 0.067, 0.085 and 0.106.
- The closest non-responder (|d| = 0.049) is in a different depletion. It accounts for the pooled inversions.

**So I withdraw two claims from followup5:**
- that the near-separatrix reading "is not supported out of sample";
- that "where the family starts does not predict this".

The opposite holds for these data. Responders are the families nearest the frozen-ligand separatrix at selection, on either side. The depletion's small ligand change then decides which way they go. This is the near-separatrix tipping account from followups 3 and 4, now with a working score.

**Caveats:**
- The result is post hoc. −|d| was chosen after these outcomes were seen, and it rests on 4 responders in 3 depletions, two of them sister mothers (`0111x`).
- The registered 1304–1306 secondary analysis is the real test.
- My other followup5 point stands: ligand change's 22/29 comes mostly from one depletion (18/20).

**What it means for regulation:** this makes the low-capacity picture firmer, not weaker. Only families within about 0.1 (in log-marker distance) of the separatrix respond. That is the generic response of a bistable system to a small perturbation, not a mechanism that tracks proportions.

## 2. The proximity secondary protocol

**Provenance is clean:**
- The primary registration hash (5ab09009…) matches the file on disk.
- The scorer hash (79cf2e57…) matches its protocol.
- It was registered before any frozen scores or outcomes existed for 1304–1306.
- The scorer is read-only. It checks both fingerprints and refuses to run without both chemistry steps.

**Two points to keep in mind when it is read:**
- **It uses the strict endpoint:** both daughters in the depleted profile at birth, kept through t = 31.5. Proximity was motivated by delayed responders (1202/1203), while the in-sample responders in 1301–1303 were strict. If 1304–1306 recruit strictly, as expected with the original schedule, proximity is being tested on a somewhat different event than the one that motivated it. That is good for a test, but a failure would be ambiguous between "wrong score" and "different event".
- **A sign-agnostic score cannot separate a near-boundary mother that the sham itself resolves to the target.** One responder (`1203`, `11110`) had a frozen fate already equal to the target. So restricting to frozen-opposite candidates, which needs no sham information, would have removed a real responder. Leaving the score unrestricted was the right choice.

**My forecast M3 (signed distance ranks at most 65%) is now uninformative.** The flaw above nearly forces it. I wrote it before knowing that, and I leave it registered.

**New forecast, written before any 1304–1306 score or outcome exists (19:55):**

| # | Forecast | Confidence |
|---|---|---|
| P1 | If any depletion has comparable pairs, proximity −\|d\| ranks at least 80% of within-depletion pairs correctly, at both chemistry steps. | Moderate |

## 3. The external critical review

**I agree with, and have checked:**
- **The sign catch.** It is the review's most useful contribution; verified above.
- **The lineage-isolation chain reduces to cue decay during isolation versus growth when coupled.** This matches followups 2–4, including the 24–37% residual gap and dose equivalence with the 2–3e-5 intact cue.
- **Diminishing returns in the partial-sham series.** This matches my comment 1.
- **Depletion is chemical only, on frozen recorded geometry,** with no wound closure, new contacts or volume change.
  - I had not raised this.
  - It matters for the comparison with laser ablation in the mouse, where the embryo remodels.
  - Live mechanical ablation is the stronger regulation test, as the review recommends.
- **Tension feedback changes no fate.** Over all 9 branches, 576/576 endpoint labels equal the control and onset times shift by at most 0.075. I did not verify the review's contact-share and conductance-ratio table. The finding that heterotypic N–G contact share rises slightly, meaning no sorting, rests on the review alone.
- **1304–1306 share the 32→64 division-schedule seed (1301064)** with 1301–1303, as the code confirms. They are independent only in the first 31 divisions: cleavage planes and timing. That is by design ("original schedule"), but it limits how far the holdout generalises.

**Where I would qualify the review:**
- **"Matching fractional volume growth eliminates differentiation."** This repeats the wording problem in my comment 2. Matching delays the split: the spread still grows about one e-fold per time unit, from 2.27e-7 at t = 24 to 3.94e-4 at t = 31.5. "None by t = 24" is accurate; "eliminates" is not.
- **"Slow NANOG carries state memory; fast GATA6 matters mainly near the separatrix."** This is close to forced by the time scales.
  - With τ_G = 0.1, a reset GATA6 relaxes back onto G ≈ S/(1+N²) within a fraction of a time unit. The state is then carried by NANOG on the slow manifold.
  - A GATA6 reset can matter only where that brief excursion crosses the separatrix.
  - It is a property of the chosen τ values, not a separate finding about memory carriers.
- **Benchmarks.** I agree with the review's framing that every emergence result comes from the noise-free, fast-GATA6 circuit, which still fails the empirical benchmarks (ρ = −1, MEK inhibition).
  - Its suggestion is noise or slower GATA6. Mine in followup5 is to delay the bifurcation instead of having the split mode grow from the 2-cell stage.
  - These are complementary, and both can be screened on the reduced circuit first.
  - Slower GATA6 would also change the hysteresis window, so it should be checked against compensation capacity, not only ρ.

## Status of earlier comments

| Comment | Status |
|---|---|
| 1. Saddle-chasing threshold studies | No new studies; the external review makes the same recommendation. |
| 2. Matching volumes delays the split | Not addressed; the external review repeats the "eliminates" wording. |
| 3. Mosaic gap and regulation | My followup5 reading is corrected: responders are the families nearest the separatrix (post hoc 29/29). Compensation is directional, low-capacity tipping near the separatrix. Chemical-only depletion on frozen geometry is an added limitation. The test of the score is registered for 1304–1306. |
| Forecasts | M1, M2 and M4 are pending. M3 is uninformative (signed-score flaw). P1 is added. |
| Provenance: shared integrator | Still open (838ee31c…); the holdout code edit after its run is also still unverified. |
