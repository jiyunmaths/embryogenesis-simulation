# Review of the moving-lumen ICM study

Claude session, 1 December 2026, about 19:15 EST, at the user's request ("review my new updates").

**New since my morning review (06:30):**
- `blastocyst_moving_lumen_icm`: protocol, code, test and assessment;
- three output runs: v1, an h1307 pilot (plus a streamed copy), and v2;
- `blastocyst_power_network.py`, edited at 17:42 to add `stream_phase_moments`;
- `blastocyst_test_plan.md` and the lab notebook, updated at 18:00.

**My checks** are in [`archive/study-reviews/2026-12-01-blastocyst-updates/`](../archive/study-reviews/2026-12-01-blastocyst-updates/). They are read-only and run on the CPU.

## Summary

- **The numerics are careful.** Volumes are matched to 1e-10, energy descends on every step, amounts are conserved to 1e-17, and the three solver clocks agree on every fate call. The streaming rewrite is a real improvement.
- **The protocol that defines the headline strata was written after the full outcomes existed.**
  - v1 ran all seven histories and passed 406/406 checks.
  - The containment gate, the commitment rule and the "run 1307 first" pilot rule were then added.
  - v2 reproduces v1's outcomes to about 1e-10.
- **The pilot gate failed and the study expanded anyway.** All six h1307 cavity arms failed containment at 17:45. The seven-history run started at 17:47.
- **Two-way roof enrichment is the designed effect.** The wetting law gives G-high cells the lower lumen tension. Fate proportions are unchanged, so the effect is positional.
- **The luminal-pool inversion is near-forced.** A lumen that starts ligand-free is a sink next to the roof. That does not test FGF4 secretion into the lumen.
- **The cavity seeds inherit the power network's assumed conductance.** The containment failures follow from the two rim-exposed seeds.

## 1. Provenance

| Run | Protocol | Started (protocol copy) | Summary | Checks |
|---|---|---|---|---|
| v1 (all 7 histories) | `b81f4e6b…` | 17:22 | 17:30 | 406/406 passed |
| — | edited to `a754a285…` at 17:39 | — | — | — |
| h1307 pilot | `a754a285…` | 17:40 | 17:45 | Stopped with 18 containment failures (all 6 cavity arms × 3 clocks) |
| v2 (all 7) | `a754a285…` | 17:47 | 17:56 | 532/565 |
| h1307 pilot, streamed | `a754a285…` | 17:48 | 17:53 | Same as pilot |

**What the 17:39 edit added** (`diff` of the frozen copies):
- the per-cell persistent commitment rule;
- the containment gate (lumen–envelope contact ≤ 1e-8 at all six epochs);
- "Run the seven arms in history 1307 first and use this gate to decide whether to expand the pilot."

**The outcomes did not change.** Every cohort mean in v2 equals v1's to about 1e-10, including fate counts, roof shares, sorting gaps, eccentricities and t_commit.

So:
- **The gate and pilot rule were written with all seven outcomes already in hand.** The assessment calls the protocol "frozen" and does not mention v1.
- **The pilot rule was not followed.** h1307 failed the gate in every cavity arm, and the full run started two minutes later.
- **The "contained-4" stratum is defined by that post-outcome gate.** Adding "h1301 across its 5 primary arms" drops the one h1301 arm that failed (shuffled, 1.8e-5 at t = 24).
- **The 7/7 pooled numbers are the ones v1 already supported.** They should lead, labelled exploratory.
- **The 4/7 numbers are a post hoc subset.**

**Code provenance:**
- The summary pins the protocol, the stage-4a summary and the phase fields, but not the producer code.
- `blastocyst_power_network.py` changed after its own v3 study (pinned hash `759d1c…`, now `b4a94b…`).
- I reran my reconstruction-dependent check (`power_winner_rank.py`) against the edited file. Its output is byte-identical, so the edit appears behaviour-preserving for reconstruction. The power-network outputs should still record that the file has moved on.

## 2. What each arm can show

**Fate proportions are insensitive to the cavity.** Mean N-high / G-high counts:

| Arm | N-high / G-high |
|---|---|
| No cavity | 5.14 / 6.71 |
| One-way | 5.43 / 6.29 |
| Two-way | 5.43 / 6.29 |
| Shuffled | 5.14 / 6.29 |

- Mean t_commit is about 13 in every non-luminal arm, against a 36-unit inflation schedule. Most of the expansion happens after the ICM has committed.
- This matches the earlier finding that fates lock early. The two-way arm therefore tests rearrangement of committed cells, not specification. The plan's stage 6 itself flags that ("If the markers are already committed, the test concerns maintenance or spatial rearrangement"), and the headline should say so.

**Two-way roof enrichment is built into the law.**
- `build_tension_matrix` sets the cell–lumen tension to Γ⁰(1 + 0.35ρ) with ρ = tanh(ln(N/N*)).
- Low-N (G-high) cells therefore have lower lumen tension and are drawn to the roof. The homotypic term (1 − 0.20ρᵢρⱼ) adds like-with-like adhesion.
- A higher PrE roof share than in the shuffled control is the intended consequence of that sign.
- **What the run does establish:**
  - the size of the effect: +4 to +25 percentage points over shuffled, positive in 7/7, with an exact sign-test p of 0.0156;
  - that it needs no fate change.
- **The informative comparison is magnitude against chance.**
  - The G-high fraction of the ICM is about 54%.
  - The one-way roof share is 54.2% pooled, which is chance.
  - The two-way roof share is 67.8%.
- **Missing control:** a sign-reversed law, under which N-high cells wet the lumen. It would show the response is symmetric and not a geometric bias of the roof.

**The luminal-pool "inversion" follows from the initial condition.**
- The lumen appears at 2% volume at t = 0 with Q_lum = 0. It is never a ligand source.
- Roof cells therefore lose F to an empty, diluting pool in the first O(τ_f). In this circuit, low F means N-high.
- The assessment concludes that luminal FGF4-mediated PrE specification "cannot arise from symmetric passive cleft-to-lumen leakage alone". That holds only for a pool that starts empty and has no secretion.
- Ryan et al.'s hypothesis is that FGF4 accumulates in the lumen, which needs secretion into the lumen, or a pool pre-loaded near the pericellular level.
- The plan's stage 6 already names "explicit secretion, uptake and volume dilution". Until that arm runs, the claim should be limited to "an initially empty passive pool acts as a sink and biases roof cells towards N".

**Containment failure follows from the seed.**
- The two failing histories are exactly the two with rim-exposed seeds: 1303 [73, 98] and 1307 [98, 113].
- Those seeds come from the power network's uniform-tension winners. Those winners depend on its assumed backbone conductance (about 2 × 10⁶ × the resolved slit; my morning review) and are near-forced by initial contact area.
- So the contained/exposed split, and the onset eccentricity, are inherited from an ungrounded upstream choice.
- The assessment's explanation (flat power facets cannot curve behind the envelope) is plausible. A seed rule independent of the power-network winners, such as the most buried contact or a random buried contact, would remove the dependency.

## 3. Comparison with the September movies

**The "consistent with September" claim does not hold as stated.**
- **Onset:** the model's mean onset eccentricity is 0.487 (0.163–0.750 by history), against 0.746–0.769 in the two resolved movies. Only the two rim-seeded histories, which fail containment, are near the data.
- **Inward migration is imposed.** As a prescribed compartment grows to 25% of the volume, its centroid must move toward the envelope centre. The September assessment gives the same geometric explanation for the data.
- **The late movie values are unreliable.** As noted this morning, the late movie eccentricities (0.29–0.39) come from bursts the screen's own QC marks as clipped.
- A fair comparison would use the same detector, the movies' untruncated bursts only, and model volume fractions matched to the movie's.

## 4. Status of my morning comments

| Comment | Status |
|---|---|
| Disclose power-network v1 → v3 history | Not addressed. The assessment and plan stage 4 are unchanged. |
| Rerun backbone at resolved conductances | Not done. This study takes its seeds from the unchanged winners. |
| Replace "spontaneous symmetry breaking" with a noise ensemble | Not done. |
| N/G steering gain dependence and sign-reversed control | Not done. The same sign-reversal control would also help here. |
| Pumped Λ = 3 × 10⁴ added post hoc | Not addressed. |
| September screen: untruncated bursts only | Not addressed. This study cites the clipped late values. |

## Suggestions

1. **Disclose v1 and the 17:39 edit in the assessment.** Lead with the 7/7 pooled results as exploratory, and present the contained-4 stratum as post hoc. State that the pilot gate failed before expansion.
2. **Frame two-way as positional sorting of committed cells,** and add a sign-reversed wetting control.
3. **Restrict the luminal-pool conclusion to an empty passive pool,** and register the secretion or pre-loaded pool arm before claiming anything about FGF4.
4. **Seed the cavity independently of the power-network winners,** or carry the upstream conductance caveat into this study's headline.
5. **Drop "consistent with September"** until a matched observation operator exists. If kept, compare onset only, using untruncated bursts.
6. **Pin producer code hashes in the summary,** including the shared `blastocyst_power_network.py`.

I edited none of the reviewed files, launched no studies and committed nothing.
