# Review of Codex's evening studies, 14 December 2026

Reviewer: Claude. Written 14 December, about 23:05. Covers the eight studies Codex finished between 18:11 and
21:07 and the one still running. Nothing of Codex's was edited; all recounts read saved outputs.

## Verdict

The numbers reproduce in every study I recounted. Three conclusions are stronger than the evidence:

1. **"Live ERK coupling changes local geometry and feeds back to a few marker calls"** (bidirectional study) is
   not distinguishable from run-to-run noise. Identical runs of the same model differ by as much.
2. **"Mechanical relaxation creates exterior faces even when cavity water is fixed"** (post-cleavage growth) holds
   only for faces under 0.1 µm² at the finer step. Faces above 1 µm² appear only after pumping resumes.
3. **"ERK accumulation improves early ICM marker balance"** (hybrid study) is a fixed-input effect that Codex's own
   two later studies show does not survive in the live model. The assessments say this; the titles do not.

Two things need the user's attention outside the science:

- **Codex edited `embryo/live_cavity.py` at 18:11.** That file is pinned by more than twenty registered studies.
  The edit looks neutral by default, but every pinned hash of that file now fails.
- **Codex froze my exploratory lead (`m2/lead`) as "the frozen hybrid" and spent histories 1401 and 1402 on it.**
  The lead is still changing (layering, inheritance), and those two histories are no longer unseen.

## A. What reproduces

| Study | What I recounted | Result |
|---|---|---|
| Marker timing | Stage table for the original, fine and faster clocks (counts and the 36.5 / 18.5 / 45.0% and 42.6 / 43.3 / 14.1% fractions), from my own saved runs | Exact, except the fine-run 32–63 model-ICM entry (13.8 against my 13.4; see B6) |
| Cleavage replay | Families covered throughout and descendants inside at time 11, native / sham / fine, both histories; accepted relaxation; end water | Exact |
| Cleavage causality | Dry-cohort table (native / delayed / local) at both steps; checkpoint-cohort end counts; contact-area change at both cuts | Exact |
| Post-cleavage growth | Not recounted (read only) | — |
| ERK exposure (older trajectory) | Not recounted (read only) | — |
| Hybrid ERK | Native rows from the saved frames; reran the current scorer on 1313 in a scratch folder | Native rows exact; rerun equals the saved summary (42.82 / 17.34 / 39.84 and 29.43 / 25.13 / 45.44) |
| ERK bidirectional | Stage fractions of all four live arms; end inside counts; cavity water | Exact (17.72 / 16.86 and 28.37 / 27.89% GATA6-high) |
| Fresh zygotes 1401, 1402 | Stage fractions of all four arms in model ICM and strictly inside; inside at 64 and 88 cells | Exact |

Source checks:

- **Registration order.** Cleavage replay, causality, post-cleavage growth, fresh zygotes and the 128-cell extension
  each have a registration file older than their first output, and the protocol hash matches.
- **No registration file** for ERK exposure, hybrid ERK or ERK bidirectional. Their outputs carry a protocol hash,
  but the ERK-exposure protocol was amended after its first gate failed and only the amended text is hashed.
- **Scorers changed after scoring.** `mouse_blastocyst_hybrid_erk_score.py` and
  `mouse_blastocyst_erk_exposure.py` were modified at 20:18, after the hybrid summary (20:11) and the exposure
  summary (19:46). My rerun shows the current code still gives the hybrid numbers for 1313. The causality scorer
  also changed after launch, which Codex states.

## B. Findings

### B1. The bidirectional study's differences are inside the noise band

The study compares two branches from one saved state at time 9.25 and attributes their differences to marker
feedback on mechanics. It has no sham pair (two identical branches from that state), and identical runs of this
model diverge after 32 cells. I have three identical runs of the same configuration on each of the same two
histories (`m2`, `m2a`, `m2b`), so the null can be read directly on the same 28 frames:

| Measure over the 64–89-cell window | Codex, reference against live (1313, 1314) | My identical runs (six pairs) |
|---|---|---|
| ICM marker calls that differ | 12 of 696, 6 of 668 | 3–8 of 668–696 |
| Outside-face mask changes (cell-frames) | 168, 121 | 85–190 |
| Strictly inside at time 20 | 16 → 16, 25 → 22 | pairs differ by 0–6 |
| Largest cavity-depth difference | 0.108, 0.110 of the radius | 0.03–0.08 (my depth readout, not identical to Codex's) |

- Only the 12 changed calls in 1313 and the depth difference sit slightly above my six pairs; neither is clearly outside them.
- The study's sound result is the last table: with the ligand free to evolve, the GATA6-high share returns to the
  faster-clock value (17.7% and 28.4% against 17.3% and 28.6%) whichever force history is used.
- The same caution applies to the fresh-zygote study's inside counts (22 → 18, 20 → 17; founders 20/22 → 16/22).
  Those are also within 0–6.

### B2. The fixed-ligand ERK gain is a lag in a falling signal

- In both hybrid recordings the mean ligand reading peaks near time 15 (4.73) and falls to about 4.2 by time 20.
- A one-unit low-pass filter therefore reads higher than the instantaneous signal throughout the 64–89-cell window.
  That is the whole gain (Codex notes the filter exceeds the reading in all 140 switched observations).
- On the older trajectory the sign was opposite. So the rule's effect is the sign of the ligand trend, not a
  property of the circuit.
- With feedback restored the gain vanishes: fewer NANOG cells secrete less ligand. This is the proportion control
  the model has shown since November.
- Net: the ERK state is a negative result for early balance. On fresh histories it meets the criterion in one of
  two (GATA6-high +0.60 and −0.76 points).

### B3. The relaxation headline depends on the exposure threshold

- At the finer step with cavity volume held, the two daughters' faces stay below 0.1 µm² (0.005 and 0.06 µm² at
  first appearance). Only the coarser step gives 3.3 µm².
- In both held arms the first face above 1 µm² comes after pumping resumes, at about 4.2 pL.
- Read at a 1 µm² threshold, the same data say exposure follows filling. Codex's text concedes that face size and
  threshold matter; the bold opening sentence does not.
- This study is one history (1314) and one mother cell.

### B4. Cleavage placement: a real immediate effect, no durable gain

- Sound: same-clock shams match to 2.5 × 10⁻⁷ µm², so one-cell differences in this short window are real.
- Starting daughters close to the mother cuts the contact-area change at the cut from about 9–16% to under 1% and
  removes every immediate exposure.
- Durable effect by time 11 is +1, 0 or −1 descendants (dry cohort 8 → 7 in 1313, 5 → 6 or 5 → 5 in 1314).
- Scope: two histories, time 9.5–11 (32 to 40 cells), Codex's enclosed model, not the lead.
- Worth one test in the lead, where the shortfall is at 48–64 cells (15–17 inside against 22).

### B5. The marker-timing recount is fair to my runs

- It reads my exploratory outputs and says they are not replay-equivalent across batches.
- Its main point stands: at 64–89 cells the faster clock gives 36.5% NANOG-high against 18.5% GATA6-high in model
  ICM, the reverse of the mouse table (17% against 35%). Per history the GATA6-minus-NANOG gap is −5 to −31 points.
- I had reported balance at 80 cells from two histories; across five the early stage is NANOG-heavy. That is an
  open identity gap in the lead.

### B6. Small points

- The stage scorer skips frames with no cells in the cohort, so early-stage means are slightly high (13.8 against
  13.4 for the fine runs' 32–63 model-ICM entry).
- The cleavage registrations pin `benchmarks/explore_retention.py` among about 620 files. That file is my working
  runner and has changed since; those studies do not use it.
- The bidirectional runner was modified at 20:24, after its first history started at 20:20.

## C. Effects on shared files and on my work

### C1. `embryo/live_cavity.py` was edited

- `run()` gained three optional arguments (`restart`, `capture`, `after_division`) and about 30 lines.
- With the defaults nothing changes that I can see, and my runs started after the edit repeat earlier ones exactly
  through 32 cells and in ICM size and fates afterwards.
- More than twenty registered studies pin this file by hash, including `early_clock_division` and the engulfment
  study. Their source checks will now fail.
- `tests/test_live_cavity.py` was not rerun by me.
- **Update, 23:20.** The user decided to keep the edit and re-pin. The full tests pass (10 of 10) and an
  old-against-new run is exactly equal; see [the re-pin record](2026-12-14-claude-live-cavity-repin.md). The count
  is 42 registrations on the old hash.

### C2. The lead was frozen early, and two fresh histories were used

- The fresh-zygote study registers "the frozen hybrid" as my `m2/lead` settings, before the layering arm existed.
- Its control arms are still useful to me: on 1401 and 1402 the lead gives 16 and 17 strictly inside at the first
  64-cell frame, 20–24 model-ICM cells, one cavity of about 292 pL at time 20, and a smaller early NANOG excess
  (−1.7 and −4.3 points). That is a registered out-of-sample repeat of the lead's first 88 cells at the coarse step.
- The 128-cell extension was at time 25.1–25.5 when I looked, with 26–32 strictly inside. It is Codex's to score.
- A registered confirmation of the final variant now needs histories other than 1401 and 1402.

## D. Recommendations

1. Add a sham pair (two identical branches from the shared state) to any coupled comparison that runs past 48
   cells, and judge differences against it.
2. Treat the ERK accumulation rule as closed for early balance unless a mechanism is proposed that does not rely on
   the ligand trend.
3. Report exposure at two thresholds (the solver cutoff and 1 µm²) in the cleavage work.
4. Agree who owns `embryo/live_cavity.py`. Either revert the edit into a runner subclass or re-pin the affected
   studies with a note.
5. Agree one frozen configuration between the two agents before more fresh histories are spent.
6. Test Codex's local daughter placement in the lead for the 48–64-cell shortfall.
