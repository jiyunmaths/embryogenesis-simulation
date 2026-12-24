# entry-cue-v1 (two-anchor run by Codex): independent audit

Claude session, 26 November 2026, at the user's request ("Codex runs; you audit").

- **Run:** by Codex, 10:28–12:30, under `docs/entry_cue_two_anchor_registration.json` (sha `a3560f6d…`).
- **Output:** `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/entry-cue-v1`.
- **Audit files:** script, log and outputs in `archive/study-launches/2026-11-26-entry-cue/audit/`. The script was written while the run was still going, and it imports none of Codex's entry-cue modules.

## Verdict

**The run is sound and its numbers reproduce exactly.**
- All 108 replays completed and every registered gate passes.
- My independent replays of 12 arms, using the original archived solver path rather than Codex's streaming adapter, match Codex's saved concentrations **exactly** at all 161 stored times and at the last cleavage. The maximum log difference is 0.
- Independently recomputed labels and items agree with Codex's at t = 24.

**Outcome at t = 24, both clocks agreeing:** E2, E3, E4, E6 and E7 hold; E1, E5 and E8 fail. Brier 0.240.

## Provenance checks

| Check | Result |
|---|---|
| Registration copy in output equals `docs/` file; result carries its hash | yes (`a3560f6d…`) |
| Registered code and input hashes against current files | 0 changed |
| Job manifest equals registration; 108 results; failures | yes; 108; none |
| Every `samples.json` matches its recorded hash | yes |
| Registered gates (numerics, online 3.7e-6, solver 3.9e-6, cue, addresses, both-anchor Radau 1.6e-8) | all pass |

## Independence and order of events (disclosed)

- I drafted the design and wrote the first runner, tests and scorer. Codex then:
  - edited my runner (10:25:58), adding a streaming solver adapter and the last-cleavage anchor;
  - edited the draft (10:27:07);
  - registered the two-anchor version (10:27:07);
  - produced preliminary Runge–Kutta fate maps for every arm (10:27:37–10:28:07);
  - launched the run (10:28:10);
  - **edited my independent scorer at 10:32:19**, so that items where the clocks disagree become "unresolved" and leave the Brier score, as its registration says.
- **That scorer edit came after preliminary maps existed.** It has no effect here: no item disagrees between clocks, and the original rule (an item holds only if it holds on both clocks) gives the same outcome.
- The audit's replays use `archive/study-reviews/2026-10-30-fresh-regulatory-reference/run.py` (solve_ivp dense output), not `embryo/reference_streaming.py`. Exact agreement therefore also checks Codex's adapter on these arms.

## Results

**Fate maps at t = 24 (primary threshold).** Identical across all three histories and both clocks, except where noted:

| Cue ε | Changed cells (+ / −) | Lineage bias (+ / −) | N-high count |
|---|---|---|---|
| 0 | – | −0.50, +0.44, −0.50 (1201, 1202, 1203) | 16, 15, 16 |
| 1e-6 | 0–1 | almost unchanged | 14–16 |
| 1e-4 to 0.3 | 24 / 8 (1201, 1203); 9 / 23 (1202) | **+1.00 / −1.00** | **16** |

**From ε = 1e-4 upward, the fate map is completely clonal.** All 16 descendants of the receiving first daughter are N-high and all 16 of the other are G-high, in every history, on both clocks, at every larger ε. Flipping the side flips the map, so the sign effect is 2.0.

**Earlier identity.** The cue also brings identity forward:

| | ε = 0 | ε = 1e-4 | ε = 0.1 |
|---|---:|---:|---:|
| Sustained coexistence onset | 17.6–18.3 | 16.5–17.0 | 8.9–9.2 (the 8-cell stage) |

At the last cleavage (t ≈ 15.3), no cell is resolved without a cue. With ε ≥ 0.01, the favoured family's 16 cells are already N-high.

| Item | Rule (t = 24) | Outcome | Forecast |
|---|---|---|---:|
| E1 | ε = 1e-6 changes no profile | **fails** (1 cell in 1202 and 1203) | 0.80 |
| E2 | every arm forms both groups | holds | 0.85 |
| E3 | at ε = 0.1, sign effect ≥ 1 in ≥ 2 of 3 | holds (2.0 in all three) | 0.50 |
| E4 | favoured lineage N-rich at ε = 0.1 in all three | holds | 0.60 |
| E5 | ε\* ≥ 1e-3 | **fails** (ε\* = 1e-4 in all three) | 0.65 |
| E6 | changed cells non-decreasing along the ladder | holds | 0.55 |
| E7 | N count 13–19 up to ε = 0.01 | holds | 0.75 |
| E8 | ε = 0.3 moves N count by ≥ 4 | **fails** (always 16) | 0.40 |

At the last-cleavage anchor, which is reported, not the primary one: E1, E3, E4, E5, E6 and E8 hold, and E2 and E7 fail. That is because at ε ≤ 1e-4 no cell is resolved yet (ε\* = 1e-3 there), while at ε ≥ 0.01 exactly one family has become N-high and the other is still intermediate. So the N count moves from 0 to 16.

## Readings (fixed in the draft) and what they mean

- **E3 and E4 hold.** One early fluctuation sets the fate map. In these equations and geometries, identity emerges from the equations plus the initial event, which supports the user's hypothesis.
- **The cue needed is tiny.**
  - ε\* = 1e-4 means a redistribution of 0.01% of N at the first cleavage overrides every asymmetry the embryo's own geometry generates.
  - Between 1e-6 (almost no effect) and 1e-4 (complete takeover) there is a sharp switch.
  - E5's forecast assumed geometry would win up to 1e-3. It does not.
- **E8 fails.** The cue decides *which* cells take each identity, never *how many*. Composition stays exactly 16:16, set by the circuit and the shared pool, not by the cue.
- **Biologically, this is mosaic development: fate decided at the 2-cell stage and inherited.** Mouse embryos are regulative:
  - 2-cell blastomeres are each totipotent;
  - their descendants contribute to both lineages;
  - the epiblast vs primitive endoderm choice comes late, among intermixed inner-cell-mass cells, through FGF4 signalling.
- **So the model, as it stands, is too faithful to inheritance and too weak in cell-to-cell regulation.** Any realistic 2-cell asymmetry, which is likely far above 0.01%, would make fates fully predictable from the 2-cell stage, against lineage-tracing data. That is a clear, falsifiable gap: what changes make the same cue *bias* fates rather than *fix* them?

## Limits

- Feedback-off branch only: identity cannot reshape the embryo, so no sorting.
- Three recorded geometries, one parameter set, 32 cells, t ≤ 24.
- Chemical cue in N only; no noise after it.
- Where the two families sit in space at 32 cells was not checked.
- "Identity" here means chemical profiles. Persistence and context tests have not been done.

## Not done

- No rerun.
- The spatial layout of the families and the biological comparison against lineage-tracing data were not analysed. Both are natural follow-ups.
