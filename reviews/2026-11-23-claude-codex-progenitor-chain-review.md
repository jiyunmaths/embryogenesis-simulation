# Review of Codex's progenitor studies, 22–23 November 2026

> **Correction, 23 November 2026 (11:35).** See `reviews/2026-11-23-claude-codex-forecast-review.md`. (1) The statement that the
> shuffle and class-protection advantage is "largely a selection effect" was overstated: sham exit explains about a quarter of the
> unrestricted-shuffle gap, and most of the survivor-only gap. (2) The "Not recomputed" items have since been recomputed and reproduce,
> apart from the intervals. (3) Codex has since run a fresh-cell forecast with stated criteria. The text below is unchanged.

Claude session, 23 November 2026. Read-only: no Codex file was edited and no study was launched. Post hoc; all outcomes were
known. Scripts: `archive/study-reviews/2026-11-23-claude-check-of-codex-progenitor-chain/`. Authorship is inferred from
Codex's session logs, which contain these runners. The progenitor-repair runner itself is mine; Codex rescored it.

**Scope:** repair rescoring, matched ERK (and settling), ERK shuffle, class protection, ligand replay, same cell, number, peer
ligand replay, switchback, NANOG challenge, GATA6 maturation, rechallenge, withdrawal, retention, restoration, timed restoration.

## Verdict

**The computations are sound and honestly reported. The scientific content is much smaller than the number of studies
suggests.** Most outcomes after the number study follow from a one-cell state map with one input per cell. They describe the
published circuit, with no new evidence about embryos.

## What I verified

| Check | Result |
|---|---|
| Registration before output (16 studies) | pins precede first output in all 16, often by 10–60 s |
| Pins | unchanged in every set except the superseded shuffle scoring set (2 files; a v2 exists and passes) |
| Codex's tests and older progenitor tests | 66 pass |
| NANOG challenge: my own integrator and equations, Codex's ligand | 207/207 settled classes |
| Timed restoration: my own integration from gain and ligand only | both boundaries of 23/23 cells |
| Withdrawal, retention, restoration: one-cell map, nothing fitted | 1,725/1,725 endpoints |
| Number study headline (23/215 dual after removing peers; 4/230 native) | recounted exactly |
| Retention counts at 87.5% and 75% | recounted exactly |

**Not recomputed:** matched ERK and settling, ERK shuffle, class protection and ligand replay (counts and intervals), switchback and
rechallenge outcomes, GATA6 maturation trajectories, and most of the number study's arms. For these I read the write-ups and, where
stated above, tested the map against saved outcomes. The fold explanation of the shuffle and class-protection results is an
inference from the map, not a rerun. The 16 registrations include progenitor-repair, whose runner is mine.

## Main finding: one number per cell explains most of the chain

With ligand fixed, a cell depends on gain and ligand only through S = gain x F/(F + 2). Its stable states, computed here
independently:

| State | Exists for S |
|---|---|
| double-positive (C) | 0.027952–0.032078 |
| GATA6-high state | above 0.025969; it loses the *marker label* below 0.026979 because NANOG passes its cutoff |
| NANOG-high | up to 0.049048 |

- **Withdrawal, retention, restoration.** Start state plus S predicts every endpoint. At S = 0 only NANOG-high exists, so "every copy
  became NANOG-high" was forced. Codex's common retention interval (0.02697–0.02698) is where the GATA6-high state crosses the NANOG
  cutoff. It is a property of the marker rule, as Codex says. The state itself ends about 3.7% lower in S. "All 17 recover" follows:
  those cells never left the branch.
- **Timed restoration.** The two boundaries are the crossing of two separatrices. They order with intact S at Spearman 0.999 and
  1.000. The 23 cells are samples of one curve.
- **GATA6 maturation.** The three cells that recovered are exactly the three with the highest S (0.0311–0.0317; the next is 0.0306).
  By chance that has probability 1/1,771. Codex's statement that the cell's starting state matters under matched input is right, but
  "harder to redirect as they mature" mainly describes cells with higher S.
- **Who replenishes.** S at final ligand predicts the native sham outcome for 230/230 and the GATA6-loss outcome for 228/230. NANOG-loss
  outcomes need the transient: the minimum-ligand rule catches all 66 NANOG-high outcomes but has 45 false alarms, so duration matters there.
  Of the 23 selected tags' 138 peer-replay outcomes, the ligand extremes predict 136.
- **Why one cell rarely does both.** It must cross both folds, a ligand ratio of 1.148. The ligand's response to the two losses spans
  a median of 1.14 with one double-positive cell, falling to 1.03 with seven. Peers buffer ligand, which is why dual response is
  nearly confined to singletons (end-ligand values).
- **ERK-gain shuffles and class protection.** A cell is double-positive only while its S lies in the window above. Moving its gain
  moves it out, in the intact sham too (978/1,152 unrestricted shams changed class). So the advantage of keeping double-positive
  gains is largely a selection effect from the adaptation step. The matched-sham scoring limits this but does not remove it.

## Concerns, by importance

1. **Selection and reuse.** The 23 cells were picked from 215 because they respond both ways after peers are removed. All eight later
   studies reuse them. Results like "23/23" are conditional on that and cannot be rates. Codex says so in each assessment.
2. **Forced outcomes presented as discoveries.** The zero-ligand and 100% control results had to come out as they did. The 0.01-unit
   pulse effect in the NANOG challenge reflects starting cells at their earliest tested successful exposure, so near a separatrix.
   Codex notes this and leaves the interpretation open.
3. **No forecasts.** I found none in the Codex protocols, so "registered" fixes design but not expected results. The one-cell map would
   have predicted most of them beforehand, and I would treat a prior prediction as required for the next study.
4. **Follow-up speed.** Seven studies (NANOG challenge to timed restoration) ran between 09:16 and 10:15 on 23 November, each built on the last. This is adaptive, and
   each protocol names its parent, but it makes the chain read as more independent evidence than it is.
5. **Time.** Nothing here is in hours. At NANOG's 2.3 h half-life (one unit is 3.3 h, if kd is a protein loss rate), the exposures of
   16–47 units that cells need to commit are 54–155 h. Timed restoration's boundaries are about 20 h and 53 h. My
   overlap-timescale check found the same problem.
6. **Numerical independence.** BDF and Radau share one right-hand side, and the "separate readers" import parts of the study module
   (constants and the cell builder), though they recompute classes themselves. My checks used the same published equations from another
   module, and agree. The ligand-replay study still has two draws failing the 1e-6 trajectory check, one by 0.048; this is disclosed and
   bounded by worst-case assignments.
7. **Test coverage.** 33 tests for 12 Codex runners. Five later runners have no unit tests (peer replay, withdrawal, retention,
   restoration, timed restoration). Existing tests check scoring helpers, sampling and rosters, not the dynamics, which rest on the two
   solvers.

## Suggested next step (if the chain continues)

Stop adding tagged-cell variants. Register a prediction of the one-cell map on **new** cells with no selection (fresh histories, all
double-positive cells), with stated failure rates for the cases it misses (NANOG loss, 45 of 230). Anything beyond the one-cell map
(cell-cell ligand exchange in space, division, or a time scale) would be new information.
