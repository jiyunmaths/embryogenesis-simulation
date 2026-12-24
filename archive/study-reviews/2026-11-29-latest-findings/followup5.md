# Fifth follow-up: critical review of the latest cell identity emergence results

Claude session, 29 November 2026, about 15:45 EST, at the user's request ("critically review the latest cell identity emergence results").

**New since `followup4.md` (11:23):**
- `fresh_depletion_saddle_holdout`: protocol, code, assessment and outputs. This tests the saddle-distance predictor I suggested.
- `fresh_depletion_matched_schedule`: protocol and registration only. It was still generating history 1304 geometry at 15:26 (stage "geometry", no outcomes), so I have not seen any of its outcomes.
- Tension feedback: histories 1301 and 1302 have all three arms; 1303 is still running. There is no new comparison, so I do not review it here.

The second half of this file steps back and assesses the identity-emergence claim as a whole.

## Part A: the saddle-distance holdout

### My predictor failed, and the account in followup4 needs revising

Under the protocol's primary endpoint, **none of the 49 candidates across 7 qualified depletions** recruited (two daughters in the depleted profile at birth, kept through t = 26.5). The primary test could not be evaluated.

On the exploratory "delayed" endpoint (intermediate at birth, depleted profile at the end, sham opposite), the frozen saddle distance ranked 14/29 within-depletion pairs correctly, with a pooled score of 0.528. **That is chance.** Three of the four responders started on the side of the frozen boundary that favours the opposite profile.

So the claim in followup4, that responders "are the intermediates already close to the separatrix", is not supported out of sample. The marker-balance result (16/16) was in-sample and selected using sham outcomes, and it did not hold either (14/29). What remains plausible is the weaker part: the depletion changes the ligand a family senses over the following hours, and that can move a family that is not yet committed. Where the family starts does not predict this.

### "Early ligand change 22/29" rests on one depletion and two sister mothers

I split the within-depletion pairs by depletion (coarser chemistry step; both steps agree):

| Depletion | Responders | Ligand change | Marker balance | Saddle distance |
|---|---|---:|---:|---:|
| 1202, favour 1, lineage 1, N-high | `11110` | 2/4 | 2/4 | 2/4 |
| 1203, favour 0, lineage 0, G-high | `01110`, `01111` | 18/20 | 12/20 | 12/20 |
| 1203, favour 0, lineage 1, N-high | `11110` | 2/5 | 0/5 | 0/5 |

- **18 of the 22 correct pairs come from one depletion.** Its two responders are sister mothers (`0111x`), so they are not independent.
- In the other two depletions the ligand score is at or below chance.
- The assessment's pooled 0.500 already hints at this. It should not be reported as ligand change "performing better".

### The endpoint was timing-dependent, so this was not a clean replication

All four in-sample responders (1301–1303) were strict: already in the depleted profile at birth (`11111` twice, `11110` and `01011`). All four holdout responders were intermediate at birth.

The holdout geometries divide earlier, so depletion falls closer to division and daughters are born undecided. The two sets therefore differ in when the decision happens, not only in which geometry was used. The registered matched-schedule study (1304–1306 with the original division schedule) is the right correction.

### One property is consistent, and I had under-weighted it

I tallied the `recruited` and `lost` lists (daughters moving toward or away from the depleted profile relative to the deletion-only expectation) across every scored depletion:

| Study | Scored depletions | With recruitment | Daughters recruited | Daughters lost |
|---|---:|---:|---:|---:|
| Lineage compensation (reconnected branch) | 22 | 3 | 6 | 0 |
| Double depletion | 40 | 9 | 18 | 0 |
| Intact depletion | 21 | 4 | 8 | 0 |
| Saddle holdout (both steps) | 14 | 6 | 16 | 0 |

**Not one depletion pushed a daughter away from the removed profile.** The response is weak but always in the compensating direction. This is the sign expected from the circuit's ligand feedback (FGF-like signal from N-high cells supports G-high), not random perturbation near a saddle.

The right summary is therefore **directional but low-capacity compensation**. That is a little stronger than "weak, near-saddle tipping".

I also checked a post hoc alternative, the time between depletion and the mother's scheduled division, on the in-sample intact depletion. It ranks only 12/30 pairs correctly, so I do not pursue it.

### Provenance

- **Holdout code changed after its run:** `fresh_depletion_saddle_holdout.py` was 77f2626e… at run time (11:33) and cf843a6f… after an 11:44 edit, which presumably adds matched-schedule support. The matched-schedule preflight reproduced the 1301 replay, but the holdout's own outputs have not been re-verified with the new file.
- **Depletion code:** `fresh_intact_depletion.py` and `fresh_lineage_compensation.py` match the hashes recorded in the holdout registration.
- **Spatial-cue code:** `fresh_spatial_cue_inheritance.py` has a newer timestamp, but its hash is unchanged from its original 1301 entry.
- **Shared integrator:** `zygote_single_cell_pulse.py` is still 838ee31c…. **No reproduction check yet for the ten earlier studies that use it.**
- **Comment 2:** `fresh_zero_cue_volume_assessment.md` is unchanged since 28 Nov 22:25 and still says matching volumes "prevented" the split.

## Forecast for `fresh-depletion-matched-schedule-v1` (written before any outcome exists)

At 15:26 the run status was "geometry", with history 1304 at t = 24.07 and 1305 and 1306 pending. I have not opened any outcome.

| # | Forecast | Confidence |
|---|---|---|
| M1 | No qualified depletion has a nonempty `lost` list. | High |
| M2 | At most 25% of qualified depletions have a strict recruit, and at least one of 1304–1306 has none. | Moderate |
| M3 | Where within-depletion pairs exist, frozen saddle distance ranks at most 65% of them correctly, pooled over histories. | Moderate |
| M4 | The share moves closer to the sham in at most 25% of qualified depletions. | Moderate |

## Part B: where the identity-emergence claim stands

What is established and robust across many studies:
- **Formation:** a bistable NANOG–GATA6 circuit coupled through a shared ligand splits any connected group of cells. It needs exchange between cells.
- **The cue's role:** an early first-cleavage asymmetry decides which lineage becomes which.
- **Memory:** maintenance comes from the circuit's own bistable window.
- **Compensation:** directional, but small.

**The central weakness is one design feature, which explains both the mosaic gap and the weak regulation:** the uniform state is already unstable at the 2-cell stage.
- In the reduced circuit, a coupled pair has a growing split mode (+0.99 per unit) from the start.
- So any 2-cell asymmetry is amplified for about 15 time units before profiles appear (t ≈ 17–18).
- That is why 1e-4 gives a clonal map, why mixing needs a cue below about 4e-5, and why brief isolation acts as a smaller cue.
- By comparison, as I recall (not re-read for this review), mouse ICM cells coexpress NANOG and GATA6 until about the 32-cell stage. The salt-and-pepper decision then follows the onset of FGF4 signalling. That puts the amplification window late, not at the 2-cell stage.

**The same parameters lock fates too firmly for regulation.**
- The bistable window spans a factor of about 2.5 in ligand (2.09–5.17). Once resolved, a cell stays put under any realistic ligand change after a depletion.
- So only the few families still intermediate at depletion can respond: 1–13 per context.
- Weak compensation and strong memory are two sides of the same hysteresis width. In the mouse, ICM cells are reported to stay plastic into the late blastocyst, and the ICM restores its composition after ablation (Saiz et al. 2016, recalled).

**An equation-level change worth testing, in line with the "one early fluctuation, then development" strategy:**
- Keep the uniform state stable (monostable) until a developmental timer moves the circuit through its bifurcation. The timer could be ligand production or receptor level rising with cell number.
- The early fluctuation would then grow only after onset, not from the 2-cell stage.

That gives two clear, falsifiable predictions:
1. The cue needed for a clonal map should rise roughly as e^(λ·T), where λ is the split-mode growth rate and T is how long onset is delayed.
2. The hysteresis width should trade off against compensation capacity: a narrower window gives more recruitment and less memory.

Both can be checked cheaply first on the one-cell and two-cell reduced circuit, before any 3D run.

**Smaller methodological points.**
- **Too few independent units for the claims.** Three or five histories, nested pairs and sister families mean many reported fractions are a few cells. They should be shown per history with counts, not pooled ranks.
- **Endpoints are timing-dependent and were changed after the outcome.** The holdout's main readout became "delayed" after the strict endpoint found nothing. That should be labelled exploratory everywhere it is cited, as the assessment does.
- **Near-saddle threshold studies are still the largest group of results** (partial sham, prefix, prefix reset). They measure distance to a separatrix and numerical spread. I still recommend closing that line.

## Status of earlier comments

| Comment | Status |
|---|---|
| 1. Saddle-chasing threshold studies | No new studies; still recommend closing. |
| 2. Matching volumes delays the split | Not addressed. |
| 3. Mosaic gap and regulation | The mosaic gap is unchanged. Compensation is directional (0 lost daughters in 97 scored depletions) but low-capacity. My saddle-distance predictor failed out of sample. Root cause proposed: the circuit is unstable from the 2-cell stage and has a wide hysteresis window. |
| Provenance: shared integrator | Still open. Holdout code was also edited after its run. |
