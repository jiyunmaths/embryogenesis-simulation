# Second review of Codex's progenitor studies, 23 November 2026

Claude session, 23 November 2026, 11:20–11:35. Read-only: no Codex file was edited and no registered study was launched. All
checks are post hoc, with outcomes known. It follows `reviews/2026-11-23-claude-codex-progenitor-chain-review.md` and covers:
- **five new studies** (10:14–11:07): restored-state rechallenge, fresh forecast, snapshot forecast, snapshot noise, known gain;
- **everything listed as "Not recomputed"** in the first review.

Scripts: `archive/study-reviews/2026-11-23-claude-check-of-codex-progenitor-chain/` (cohorts, estimators, erk_recount, rechallenge,
rechallenge_cubic, coupled, switchback, number, area, selection, knowngain).

## Verdict

**The numbers reproduce, and the chain has improved.** The fresh-forecast study froze its rules and stated criteria, then tested
unselected new cells, which is what the first review asked for. It passed. **The weak point is the two measurement-error
studies:** their 1–2% limit belongs to one unregularized estimator, not to the information in the readings.

## What I verified

| Check | Result |
|---|---|
| Registration before output (5 studies) | yes, by 9–50 s; no pilot on the fresh seeds in Codex's session log |
| Pins and seals | unchanged; the snapshot-noise runner and scorer were edited after the seal (both versions archived) |
| Progenitor unit tests | 77 pass |
| Fresh cohort, my own adaptation and follow-up | 115 tags, every count and all three rules exact |
| Snapshot cohort, same | 126 tags, outcome counts exact in all arms |
| Noise study, inferred arm | confusion counts checked at 1%, 2% and 5%: exact |
| ERK shuffle, class protection, ligand replay, matched ERK at 600 | all success counts I recounted from raw end states match |
| Restored-state rechallenge, donor and receiver coupled | 115/115 |
| Double-positive rechallenge (cubic ligand interpolation) | 114/115; the miss is an `intact_late` start that the coupled check reproduces |
| GATA6 maturation | 345/345 |
| Switchback, both donors and receiver coupled | 23/23 brackets |
| Known gain, all four arms at 2%, 5%, 10% (my 16-unit readout on a 0.02 grid) | exact at 2%; within one count in any cell at 5% and 10% |
| Number study | 200 of 1,849 tissues re-integrated: 8,524/8,524 labels; arm counts match |

Not recomputed: bootstrap intervals, the matched-ERK extension past 600, number-study donor selection, and the known-gain levels below 2% and single-source arms.
My checks use the project's published rate function, so they do not test the equations themselves.

Linear interpolation of the five-unit ligand samples changes 7 of 230 rechallenge outcomes. Those cells sit close to a separatrix, so
the saved five-unit samples alone do not determine them. Codex's runs were not affected.

## The new studies

**Restored-state rechallenge: forced.** The 12-unit state equals the intact settled state to 8e-16, so its responses had to equal those
already reported for that state. Half the table repeats an earlier study. It adds no new result.

**Fresh forecast: the best study of the chain.** New seeds, frozen rules, no selection, sealed calls, stated criteria.
- Final input and gain predict all 115 intact and all 115 GATA6-loss outcomes. In the snapshot cohort they predict 126/126 and 121/126.
  Over both cohorts GATA6 loss is 236/241.
- NANOG loss needs the excursion: 16 units below the fold gives 23/23 switches with 7 false alarms (23 under "ever below").
- Limits: the ligand curve is the simulation's own, so the forecast conditions on most of the answer. The forecast stage had already
  integrated the outcomes; the seal protects the calls, not blindness. Codex calls it conditional.
- **A better summary exists (post hoc).** Area below the fold (depth x time), with its cutoff set on the 230 old tags only, gives 45/46
  switches and 0/195 false alarms over the two fresh cohorts. Dwell time with its best training cutoff (19.8) gives 46/46 and 3/195, the
  registered 16 gives 46/46 and 14/195. The candidate list 12, 16, 24 skipped the better value. Codex's own residual explanation (depth
  matters) fits.
- Dual-responsive cells are 3/115 and 0/126 in the fresh cohorts (3/241). The snapshot write-up does not report its zero. The 23
  selected cells of the earlier chain are therefore far from typical.

**Snapshot forecast: correct, but the model predicts itself.** The reduced circuit is the same equations with receptor and ERK at
quasi-steady state, the exact constants and noise-free readings; gain is recovered to 5e-6. What it shows is that receptor and ERK lag
barely matter. Codex discloses this, and that six of the seven avoided false alarms come from errors that cancel.
- Both baselines are weak: constant ligand calls nothing and fixed secretion calls everything a switch. The registered comparison used the
  worse waveform baseline (fixed, 9.71%, against constant, 4.33%). The primary forecast beats either by a wide margin.
- History 57 failed the numerical gate and was rerun at tighter tolerance after the scores were known. The write-up says so. It supplies
  one switch and no false alarm: without it the result is 22/22 and 1/100 over 35 histories.

**Snapshot noise and known gain: the conclusion is too general.** The forecast inverts each cell's gain from two noisy markers with no
bound. At 1% error 14% of inversions hit the edge of the allowed ERK range (18% at 2%), giving gains near zero or very large. The gains
come from a lognormal with 10% spread, known to the modeler as much as the kinetics are. I reran Codex's readings, integrator and rule,
changing only the gain estimate:

| Joint error | Inferred (Codex) | Clipped to 0.78–1.28 | Posterior with 10% prior | All gains 1 |
|---:|---|---|---|---|
| 1% | 96.2% / 7.9% / 1.39% pass | 95.9% / 2.7% / 0.98% pass | 95.4% / 2.1% / 0.81% pass | fail |
| 2% | 96.2% / 30.1% / 3.39% **fail** | 93.2% / 4.4% / 1.76% **pass** | 92.9% / 3.5% / 1.39% **pass** | fail |
| 5% | 94.3% / 40.9% / 6.62% fail | 76.6% / 8.3% / 4.57% fail | 81.2% / 7.2% / 3.49% fail (ligand only) | fail |

(Sensitivity / false-positive rate / early ligand error; all gains 1 gives 21.7% sensitivity at 1–2%.) The limit moves from 1–2% to 2–5%,
where exact gains also pass at 5%. So:
- "Measurement precision limits the forecast" at 1–2% is a property of that estimator.
- "Estimating ERK sensitivity explains most false alarms" holds, but a bound removes 85% of them at 2% (496 to 73) without any new
  measurement. A noisy ERK reading, the proposed next test, should be compared with this baseline.
- Cell-specific gain does matter: ignoring it fails at every level.
- My clip and prior use the generating spread, and the outcomes were known. They show the limit is not fundamental. They do not set a new one.

**Provenance note.** `progenitor_snapshot_noise.py` was edited at 10:48, after its forecasts were sealed at 10:47, so its registered pins no
longer match. The edit only changes pin handling; the original is archived and the output seal names the original registration. The known-gain
study pins the edited version. A scorer export failure was fixed the same way, and is disclosed.

## Corrections to the first review

1. **Selection effect, overstated.** I wrote that the shuffle and class-protection advantage is "largely a selection effect" of cells leaving
   the double-positive state in the sham. Tested per preparation:
   - *unrestricted shuffle:* 50 preparations have draws in which every tagged cell stays double-positive in the sham. Native success there is
     46.0%, shuffled 20.6% in those draws (12.5% in all draws). Gap 25 points (history bootstrap 10–41). Sham exit accounts for about a
     quarter of the gap, not most;
   - *survivor-only shuffle:* 44.9% against 37.9% in staying draws (18.4% in all). Gap 7 points (-11 to 26). Here most of it is sham exit.

   Conditioning on staying selects draws, so neither is a causal split. A cell's input S still decides its outcome, but my statement should
   read "partly".
2. **Not recomputed:** now done, as above.
3. **"No forecasts"** no longer holds: the fresh and snapshot studies state criteria beforehand. Suggested next step 1 (blind one-cell map on fresh
   cells) has been done by Codex, with the caveat that ligand is supplied.
4. **Test coverage:** the new runners have tests (11 in four files). The restored-state rechallenge has none, so six runners now lack them.

## Still open from the first review

- **No physical time.** Sixteen units is about 53 h at NANOG's 2.3 h half-life, longer than the decision window.
- **Speed.** Five studies in 53 minutes (10:14–11:07), each chosen after the last result.
- **Shared equations.** Both solvers, the reduced model and the cohorts use one rate function and one generator. Every positive result says
  the model predicts itself.

## Suggested next step

Stop refining the estimator inside the model. If the forecast question continues, register one test with a regularized gain estimate and the
area rule on new histories, with the limit stated beforehand, and include a mismatch the forecaster does not know (wrong gain spread, kdn not
equal to kdg, or heterogeneous secretion). Otherwise the time scale remains the main obstacle (`docs/commitment_speed_protocol_DRAFT.md`).
