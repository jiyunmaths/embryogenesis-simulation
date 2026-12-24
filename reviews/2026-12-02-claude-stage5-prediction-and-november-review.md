# Review of Stage 5 predictions, the November held-out movies and the clipping control

Claude session, 2 December 2026, about 08:15 EST, at the user's request ("review my new updates").

**New since my evening review (1 Dec, 19:13):**
- `blastocyst_stage5_prediction`: protocol (19:23), runner, test and assessment (00:39), plus the run in `output/benchmarks/blastocyst-stage5-prediction-v1/` (lock at 23:16, score at 00:33);
- `blastocyst_november_continuity_assessment.md` and its audit in `archive/study-reviews/2026-12-01-november-continuity/`;
- `blastocyst_clipping_assessment.md`, `benchmarks/blastocyst_clipping_control.py`, the run in `output/benchmarks/blastocyst-clipping-control-v1/` (07:47–07:50) and its audit in `archive/study-reviews/2026-12-02-cavity-clipping/`;
- `blastocyst_test_plan.md` (stage 5 paragraph) and two lab-notebook entries.

**Status of the held-out data:** the November `S-BIAD1193` embryos (`201123_e1, e2, e4, e5`) were opened at 23:17 on 1 December. They are no longer held out. I read only derived outputs and the public Dumortier workbook, not the raw TIFFs.

**My checks** were read-only and reused existing outputs. Nothing was launched.

**Not reviewed:** `output/benchmarks/blastocyst-full-depth-mouse-v1/` appeared at 07:57 during this review. It holds a Zenodo record and a download in progress, with no protocol in `docs/` yet. Its intent (a full-depth series) matches suggestion 3 of the clipping assessment.

## Summary

- **The lock was honest.** The protocol copy, locked predictions and receipt hashes all verify. The predictions file (23:16:30) predates the first held-out download (23:17:09). The September segmenter hash at lock equals the current file.
- **The scorer was edited after the data were opened, and the lock-time runner was not kept.** The lock runner hash is `3be17811…`, the score runner `b89d7d33…` (file time 00:23:51, after every November download). The runner is untracked, so the change cannot be diffed.
- **Tier A (mMyh9 chimeras) is a retrospective, near-forced result scored with a metric invented after unblinding.**
  - The workbook has no lumen-side labels. The protocol's own missing-data rule said to record that limitation "without manual guessing or post-hoc re-definition".
  - The model's winner on a mMyh9–mMyh9 contact is fixed by p ∝ γ (28/28 at every α, with or without the area perturbation).
- **Tier C's passes come from the September data, not the model.** The model's own onset eccentricities fail the locked window in 2 of the 4 contained histories, and every November onset lies above every contained-seed model onset.
- **The "~4 h coarsening" agreement compares the data to the simulation horizon,** not to the model's coarsening time, which is about 1.3–1.7 h under the stated time map.
- **The continuity audit and the clipping control are careful and well disclosed.** They make clipping an unlikely explanation for the November inward shift. That shift is a real observation about embryos, but the model imposes it, so it does not test the model.

## 1. Provenance

| Item | Time (1–2 Dec) | Check |
|---|---|---|
| Protocol in `docs/` | 19:23 | Identical to the frozen copy; SHA-256 `630be7b3…` matches the receipt |
| Frozen protocol copy and calibration workbooks | 22:34–22:35 | — |
| `locked_predictions.json` | 23:16:30 | SHA-256 `18584dd7…` matches the receipt |
| Lock receipt | 23:17:08 | `verified_before_unblinding: true` |
| First evaluation download (`mMyh9Chimeras.xlsx`) | 23:17:09 | After the lock |
| November TIFF downloads | 23:28–23:48+ | — |
| Runner file last modified | 00:23:51 | Score runner hash `b89d7d33…` ≠ lock runner `3be17811…` |
| Workbook inventory; score summary | 00:24; 00:33 | Produced by the edited runner |

**What we know changed in the scorer.** The continuity assessment says the final scorer widened the accepted burst interval to 0.05–0.55 h. The earlier exact half-hour rule would have flagged seven timestamps. That change does not enter the migration decision.

**What cannot be checked.** Was the Tier A scoring code (the "cavity-pole dipole" and "raw Mural-TE majority") written before or after the workbook was opened? `benchmarks/blastocyst_stage5_prediction.py` is untracked, and the output folder keeps no copy of the lock-time runner. The receipt pins the runner by hash only, which proves that it changed but not how.

The November segmentation itself is verifiably unchanged:
- the September segmenter hash recorded at lock (`27bcd431…`) equals the current file;
- the continuity audit's replay reproduced the measurement CSV byte for byte.

## 2. Tier A: mMyh9 / WT chimeras

**The workbook does not contain the registered outcome.**
- The protocol's outcome is the lumen-centroid side. Its missing-data rule says that a workbook lacking embryo-linked lumen-side labels should have "that exact limitation" recorded "without manual guessing or post-hoc re-definition".
- `mMyh9Chimeras.xlsx` holds Mural TE, Polar TE and ICM cell counts per clone, not lumen sides.
- The assessment instead defines two new outcomes after opening the file and reports both:
  - a clone-normalized "cavity-pole dipole", M1/N1 > M2/N2;
  - a raw Mural-TE majority, M1 > M2.
- Mural-TE enrichment is a reasonable proxy, and is in fact how Dumortier et al. report the result. Even so, under the registered rule Tier A should read "not scorable as registered; post hoc proxy shown". It should not read "PASS on both". The test plan's own wording ("If public records lack embryo-linked side labels … record that limitation before scoring") points the same way.

**The prediction carries little information beyond the disclosed qualitative fact.**
- The protocol discloses prior knowledge that the lumen forms on the mMyh9 side.
- In this network, pocket pressure scales with γ_p = γ_i + γ_j, so a mMyh9–mMyh9 contact (2α) sits at lower pressure than any other contact and collects the water. The locked outputs show exactly that:
  - the winner is a mMyh9–mMyh9 contact in 28/28 runs at α = 0.38, 0.55 and 0.70;
  - the unperturbed ("spontaneous") runs give the same hemisphere score as the ±1% runs;
  - α = 0.38 and α = 0.55 give identical results (0.9286).
- So the 0.93 is the fraction of mMyh9–mMyh9 winning pockets whose centroid projects onto the mMyh9 founder half. That is a geometric property of the founder split. The independent tension calibration (0.375) has no effect on the primary number.
- The informative baseline is the qualitative rule "lumen on the softer half" (p = 1.0), not the side-blind 0.50. Against the post hoc proxies, that rule has error 0.00 (dipole, 100%) and 0.16 (raw midpoint, 83.9%). The model's errors are 0.07 and 0.09. The model does not clearly beat the fact it was built to reproduce.

**Smaller points:**
- The 3.8–7.0× error ratio is measured against the 0.50 baseline and is therefore uninformative for the same reason.
- The model's clones are equal 32-cell founder halves. The real mMyh9 clones make up 42% of cells (48% in sham), and the model has no counterpart for that.
- The mCdh1 table is an adhesion chimera, which this model does not represent. It is correctly labelled a secondary reference.

## 3. Tier B: grafts, Ouabain and timescale

- **8-cell graft (0/56 graft-distal) and Ouabain ratios:** unscorable from `MOESM21`. This is correctly recorded. The graft prediction is a genuine, sharp model statement (a local drainage halo next to the stiff graft) and would be worth keeping as a registered prediction for a future dataset.
- **Ouabain at J = 0, sealed, gives 0% net gain.** That follows by construction, so the only content is the 500 µM ratio.
- **"~4 h coarsening independently matching" is not a model output.**
  - The time map (36 units ≈ 4 h) was chosen from September growth spans, and 36 is the simulation horizon.
  - The model's coarsening time is its dominance crossing: 11.4–15.6 units in the power-network v3 study. At 6.7 min per unit that is about 1.3–1.7 h, against Schliffka's 4.61 ± 2.68 h (WT) and 3.98 ± 1.67 h (mMyh9).
  - That is within the WT spread but at its short end. It is not a match to "~4 h". The sentence should either compare the dominance time or be removed.

## 4. Tier C: November held-out movies

**The locked windows came from September, not from the model.**

| Criterion | Locked window | Source of the window | Model's own value |
|---|---|---|---|
| Onset eccentricity | [0.40, 0.90] in every embryo | September 0.746, 0.769 | 0.163, 0.288, 0.482, 0.487, 0.503, 0.736, 0.750 (moving-lumen v2) |
| Peak − onset | ≤ −0.10 | Model mean −0.21/−0.25; September −0.48/−0.35 | Imposed by the prescribed growth (my evening review) |
| Burst dominance | ≥ 90% of bursts ≥ 80% share | September 100% | Model endpoint 98.99%; model burst-level time course not computed |

- **The protocol misquotes the model's onset range.** It says "Stage 4b onset range: 0.48–0.75 on peripheral/sub-peripheral seeds". The actual range is 0.163–0.750. h1304 (0.163) and h1306 (0.288) fall below the locked 0.40 floor.
- **The model would fail its own onset rule** ("every embryo") in 2/7 histories, and in 2/4 of the contained histories that the moving-lumen assessment treats as primary.
- **November is further from the model than the summary suggests.** The November onsets (0.666–0.753) exceed every contained-seed model onset (≤ 0.487). They are close only to h1303 and h1307, the two rim-exposed seeds that fail containment.
- So the onset and shift passes show that November reproduces September under the same operator. That is useful, but it is an observation-replication result, not a model validation. The one criterion where the outcome was not guaranteed by September, burst-level dominance, failed (20/23 against the locked 21/23). The report records that honestly.

**Language.** "Confirmed without parameter retuning" (assessment §6) should not cover Tier C. The model contributed neither the windows nor the shift direction.

## 5. Continuity audit and clipping control

**Continuity audit: sound.**
- The e4 → e5 reassignment rests on three independent lines of evidence: OME position, an exact 30-minute cadence and image correlation (24/24 leave-one-out).
- Both assignments are reported, and the decision is unchanged.
- The truncated e5 download was found and repaired with a checksum.
- It states plainly that 0/4 embryos are evaluable under full axial coverage.

**Clipping control: well designed, with appropriate claims.**
- The registered protocol (07:46) predates the runner (07:47) and the outputs (07:48).
- The finer-origin supplemental arm was specified after the primary area-matching shortfall and says so. Its protocol states "Keep the primary result".
- From `results.json` I confirmed:
  - 0 stationary false positives in every arm;
  - imposed shifts of 0.274–0.396;
  - the September e1 reference shift of −0.174, attenuated to between −0.149 and −0.171 under the three November schedules.

**Points for the write-up:**
1. **Lead with the primary result.** The second table leads with the supplemental, finer-origin area-matched counts. The primary whole-section result (area matches on the e2 schedule only, 0/20 evaluable stationary calls) should come first, with the supplemental labelled post-primary.
2. **Scope of the phantom.** It has a fixed envelope, so it rules out truncation of a static embryo. It does not address envelope growth or mural-TE thinning, which move the "filled-cortex centre" in real embryos. That is biology, not artefact, but it means "inward migration" is relative to a changing reference.
3. **The real-image control is short.** It is one early embryo up to 9.3 pL, below the 15 pL gate, and the assessment says so.

**What this means for the model.** The November inward shift now looks like a real feature of the embryos, not a clipping artefact. The model cannot claim it as a prediction, because the moving-lumen study imposes growth of the cavity toward the centre.

## 6. Status of earlier comments

| Comment (1 Dec) | Status |
|---|---|
| Disclose the power-network v1 → v3 history | Not addressed |
| Rerun the backbone at resolved conductances | Not done. Stage 5 reuses `G_PORT = 320π` unchanged. |
| Noise ensemble instead of "spontaneous symmetry breaking" | Not done |
| Sign-reversed N/G and wetting controls | Not done |
| Moving lumen: disclose v1 and the 17:39 protocol edit | Not addressed |
| Moving lumen: drop "consistent with September" | Not addressed. Stage 5 extends the comparison to November. |
| September: untruncated bursts only | Partly addressed by the November coverage audit and the clipping control |
| Pin producer code hashes | Done in Stage 5 for lock and score runners; that is how the change is visible |

## Suggestions

1. **Archive the lock-time runner.** Copy `benchmarks/blastocyst_stage5_prediction.py` into the run folder at lock time, or commit it, and diff it against the score runner in the assessment. Without that, "two-phase" only shows that the predictions were fixed, not that the scoring rules were.
2. **Relabel Tier A** as "registered outcome unavailable; post hoc Mural-TE proxy (retrospective)". Compare it against the qualitative "softer-half" rule as well as against 0.50, and state that the winning contact is fixed by p ∝ γ for every α < 1.
3. **Correct the onset range** in the protocol and assessment to the real 0.163–0.750. Report that the model's contained histories fall outside the locked onset window in 2/4 cases, and that November sits only near the rim-exposed seeds.
4. **Drop "confirmed without parameter retuning" for Tier C.** Describe the November onset and shift results as a replication of September's observation under the same operator, with the dominance miss as the one outcome that tested something new.
5. **Replace the "~4 h" sentence** with a comparison of the model's dominance-crossing time (about 1.3–1.7 h) to the 4.6 ± 2.7 h data, or remove it.
6. **Keep the 8-cell graft "proximal halo" prediction registered** for a future dataset with macroscopic lumen-side labels. It is the one Stage 5 prediction that the model makes non-trivially.
7. **Clipping assessment:** put the primary whole-section result first and label the finer-origin arm as specified after the primary.

I edited none of the reviewed files, launched no studies and committed nothing.
