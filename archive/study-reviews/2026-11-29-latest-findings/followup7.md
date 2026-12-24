# Seventh follow-up: the matched-schedule holdout, the final tension comparison, the live-ablation pilot

Claude session, 29 November 2026, about 22:40 EST, at the user's request ("review my new updates").

**New since `followup6.md` (19:49):**
- `fresh_depletion_matched_schedule` (histories 1304–1306): complete, with an assessment. My forecasts M1–M4 and P1 can now be scored.
- `fresh_division_tension_feedback`: final comparison and paired chemistry audit. They were written into the file still named `..._interim.md`.
- `fresh_live_ablation`: protocol and code, registered as a four-case pilot. The first case (1305 G-high) is running.
  - I have not opened its qualification or outcome files.
  - I used `removal.json` only for its code hash.

## 1. Matched-schedule holdout

### The numbers reproduce

I recomputed from `comparison.json` at both chemistry steps; the two steps agree exactly.

| Item | Result |
|---|---|
| Eligible depletions | 13 |
| Candidates | 62 |
| Strict recruits | 5, all in 1305 |
| Depletions with recruitment | 5 |
| Depletions with any lost daughter | 0 |
| Share closer to sham | 4 depletions |

| Score | Within depletion | Pooled |
|---|---:|---:|
| Proximity −\|d\| | 27/31 | 266/285 |
| Signed distance | 17/31 | 126/285 |

**Provenance:**
- The frozen forecasts (982e8545…) were written at 20:19:26, before the first outcome file (20:19:35). Their hash matches the one recorded in `comparison.json`.
- The primary registration hash (5ab09009…) is unchanged.

### Scoring my forecasts

| # | Forecast | Observed | Held? |
|---|---|---|---|
| M1 | No qualified depletion has a nonempty `lost` list | 0/13 | **Yes** |
| M2 | Strict recruits in ≤25% of depletions, and ≥1 history with none | 5/13 (38%); 1304 and 1306 have none | **No** (first part fails) |
| M3 | Signed distance ≤65% within | 17/31 (55%) | Held, but uninformative (withdrawn in followup6) |
| M4 | Share closer to sham in ≤25% of depletions | 4/13 (31%) | **No** |
| P1 | Proximity ≥80% within, both steps | 27/31 (87%), both steps | **Yes** |

**Two of four informative forecasts held.** The two I got wrong both underestimated compensation. History 1305 recruited in 5 of its 6 depletions, more than I expected from the earlier histories.

### Proximity now holds out of sample, with one large caveat

**The pre-registered score passed on fresh histories.**
- It ranks 27/31 within-depletion pairs correctly.
- It also ranks 121/125 pooled pairs when restricted to candidates whose sham daughters do not already have the target profile. I used sham outcomes for that check only.

**But every within-depletion pair comes from history 1305, so the within-depletion test is one history.** The assessment says so.

**Why 1304 and 1306 recruit nobody:**
- All 10 candidates with |d| ≤ 0.110 are in 1305; 1304 and 1306 have none.
- Among their 8 candidates whose sham daughters lack the target profile, the nearest is at |d| = 0.281.
- So proximity "predicts" their zero responses only in the weak sense that they have no candidate near the boundary. That is consistent with the score, but it does not test its ranking.

**Within 1305 the score is sharp:**
- Of the 10 candidates near the boundary, 5 recruited.
- 4 of the 5 that did not would already have had the target profile in the sham.
- The remaining near-boundary non-recruit is `01010` (|d| = 0.053).

**What this establishes:** the families that respond are the ones lying near the frozen-ligand separatrix of the one-cell circuit when the cells are removed. How much an embryo can compensate depends on how many such families it has at that moment: many in 1305, none in 1304 and 1306. This is the near-separatrix tipping account from followups 3, 4 and 6, now confirmed on fresh histories by a score registered before the outcomes.

### Size of the compensation

**Compensation is real, but small:**
- Every recruit adds 2 daughters against 4 removed.
- Over all 13 depletions, the mean error in the depleted profile's share falls from 5.70 percentage points (deletion only) to 3.91. That is about a third of the loss.
- One response overshoots: 1305, N-high, favour 1, with share 0.929 against sham 0.875.

**This is the clearest regulation result so far, and the direction is consistent.** No daughter has been lost from the removed profile in 110 scored depletions. The capacity is set by the number of near-boundary intermediates, not by the size of the loss.

**Remaining limits:**
- Recording geometry: these replays use recorded moving geometry, with no mechanical response to the removal.
- History sample: the division-schedule seed (1301064) is shared with 1301–1303.

## 2. Final tension-feedback comparison

**What I verified:**
- Over all 9 branches, 576/576 endpoint labels equal the control.
- The assessment's onset times and endpoint counts match my tally of the branch `assessment.json` files.

**My reading is unchanged:** at gain 0.25, identity-dependent tension alters contacts by 5–9% and changes no fate.

The heterotypic N–G conductance share *rises* in 8 of 9 branches (+0.10 to +0.41 percentage points). So there is no sorting tendency; if anything there is slight mixing.

**Two points:**
- **The protocol asked for shape, and the assessment does not report it.** The protocol says "Record tension contrast, shape and ligand budgets", but the assessment says cell sphericity is unmeasured. For objective 3 (shape symmetry breaking), shape is the readout that matters. It should be reported from the saved geometry or listed as a deviation from the protocol.
- **The final result is in a file still named `fresh_division_tension_feedback_interim.md`.** A reader following the README or ledger may take it for the interim. A final-named assessment, or a note in the file's heading, would avoid that.

**Objective 3 status:** no shape-asymmetry result yet. The next informative step is the one both reviews suggested:
- add differential adhesion, or a larger tension contrast;
- run a longer post-formation window;
- report a pre-specified sorting or shape metric.

## 3. Live-ablation pilot

**The design is right.** It compares the same four depletion conditions three ways: live physical removal, chemical depletion on recorded geometry, and an undepleted sham.
- Two cases recruited chemically: 1305 G-high and N-high at t = 18.9, with recruits `00010` and `00101`.
- Two did not: 1304 N-high and 1306 G-high.

**Provenance:**
- The registration pins the protocol (6f7813a5…), the prefix code and the matched-schedule inputs.
- The main removal code is pinned per case in `removal.json` (591c807d…, the current file).
- **The scorer `fresh_live_ablation_score.py` (current 4284d091…) is not pinned yet.** Recording its hash before the first comparison is written would close that gap.
- **`registration.json` was rewritten at 22:00:56,** about an hour after the protocol (20:51). It now lists all four cases. If it was rewritten after the first case started, the notebook should say what changed.

**Scope:** the protocol sets no pass criterion for the science; it is a descriptive pilot. That is reasonable for a first live removal, but it means its results should be read as a pilot, not a test.

**My forecasts, written before any live-ablation comparison exists (22:40):**

| # | Forecast | Confidence |
|---|---|---|
| L1 | No live case has a daughter lost from the removed profile relative to deletion alone. | High |
| L2 | The two chemical non-responders (1304 N-high, 1306 G-high) still have no strict recruit under live removal; none of their at-risk candidates is within 0.28 of the separatrix. | Moderate–high |
| L3 | Across the four live cases, strict recruits total at most 4. Chemical depletion gave 2, and mechanical closure should not create new near-boundary families. | Moderate |

**Expected mechanism:** if L2 and L3 hold, wound closure changes contacts but not the capacity limit. Compensation would then still be set by the near-boundary intermediates, and the regulation gap would be in the circuit's fate locking (followup5), not in the missing mechanics.

## Status of earlier comments

| Comment | Status |
|---|---|
| 1. Saddle-chasing threshold studies | No new studies. |
| 2. Matching volumes delays the split | Not addressed. |
| 3. Regulation | Proximity confirmed out of sample (P1 held), within one history. Compensation is directional (0 lost in 110), recovers about a third of the share error, and its capacity is set by near-boundary intermediates. My recruitment forecasts were too low. Live removal is running; L1–L3 registered. |
| Objective 3 (shape) | Tension feedback is final: no fate change, no sorting, and shape not reported despite the protocol. |
| Provenance | Shared integrator still open (838ee31c…). The live-ablation scorer is unpinned. |
