# Audit of the inflow-selection run (`blastocyst-inflow-selection-v1`)

Claude session, 3 December 2026, about 20:40 EST. This audits the run another session registered at 18:57:31 EST and finished at 19:35, using the runner I built. I did not edit any of that session's files.

- **Run archive:** `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-inflow-selection-v1/`
- **Their scripts and assessment:** [archive/study-reviews/2026-12-03-inflow-selection/](../archive/study-reviews/2026-12-03-inflow-selection/assessment.md)
- **Registered protocol:** [docs/blastocyst_inflow_selection_protocol.md](../docs/blastocyst_inflow_selection_protocol.md). My draft with its build record is [the DRAFT file](../docs/blastocyst_inflow_selection_protocol_DRAFT.md).

## Verdict

**The numbers are sound.** All nine forecast outcomes reproduce from the saved endpoints with my own scoring code. A full-vertex re-run of 18 cases, chosen to include every K9 run and the largest-share case, matches the saved endpoints to 3 × 10⁻⁷ of total water with the same leaders. The archive checksums all match.

**Two qualifications on how to read it.**

1. **The runner was changed before registration by someone other than me.** The pinned file is not the one I built. The changes are reasonable and match the registered protocol, but my build record no longer describes the code that ran.
2. **K9's failure is a real result, but not about outer cells.** Under both enrichment rules the leading pocket sits where strong pockets border weak ones, and weak pockets drain into it. That boundary is in the interior under both rules. My forecast assumed the leader would sit among the strong pockets in general.

The main finding stands: at conductances in the embryo bracket, no inflow rule tested gives one dominant pocket in ten hours.

## What changed between my build and the registered runner

I compared the pinned runner (sha `dd4917f0…`) with the last version I wrote in my session. My own later patch (pumped water per pocket in the solver state, the ladder check) is present. Six further changes are not mine:

| Change | Effect |
|---|---|
| Leader gate: the near-tie tolerance (top two shares within 0.01) is removed; the leader must match between clocks at both read times | Stricter. No run failed, so no effect here. |
| New gates: positive volumes, and dominance call agreeing between clocks at both times | Stricter. No effect. |
| Dominance at a readout needs three samples inside the window (`round(t_dom/0.2) + 2 ≤ k`), not just a dominance start before the readout | Stricter. No effect, as nothing became dominant. |
| Rank correlation uses midranks for ties | Correct. My version broke ties by order. |
| K5: runs with an undefined transfer fraction count as missing for the 5% void rule | No effect: none were undefined. |
| K9: the I4 test uses a strict `<` against the median | No effect: 7/7 either way. |

These match the "Locked execution and scoring details" section of the registered protocol. All 17 unit tests still pass on the pinned file. The registered protocol also softened two of my statements about the embryos: the e2 0.32 ratio is now described as a net-loss over net-gain comparison, not a bound on direct transfer, and the e4 coexistence claim was dropped. Both changes are fair.

**Record:** the registered runner and protocol are an edit of my build by another agent, made before any outcome. My build record in the DRAFT file says the near-tie tolerance is in; it is not in the code that ran.

## Order of events

- `prepare.py` 18:55:41, `panel.py` 18:56:57, registration 18:57:31. The solver that produced the outcomes was written before registration.
- First case copied to the archive 19:06, last 19:35.
- `lsoda_check.py` (19:11), `assess.py` (19:16), `verify.py` (19:23) and `report.py` (19:34) were written while cases were running or after. They report and cross-check. **The forecast outcomes come from `mod.score` in the pinned runner, which predates the run**, and my independent rescoring below agrees with them, so the late scripts do not affect the scored result.
- `SHA256SUMS` (1,039 files) verifies.

## Independent rescoring

I recomputed each forecast from the saved case endpoints (`cases/*.npz`: volumes and pumped water at T = 36 and 90) and the geometry files, without `mod.score` or `readouts.csv`. Dominance calls were taken from the case JSON, since endpoints alone cannot show three consecutive samples.

| | Forecast | p | My recomputation | Outcome |
|---|---|---:|---|---|
| K1 | I0, s ≤ 3e-3, pump ×1: share < 2% at T = 90 in all 21 | 0.85 | max 1.16% | held |
| K2 | I1, primary, ×1: no dominance in ≥ 6/7 | 0.80 | 0/7 dominant | held |
| K3 | I1, primary, ×13: dominance in ≤ 1/7 | 0.65 | 0/7 | held |
| K4 | no condition dominant in ≥ 4/7 | 0.55 | no run dominant | held |
| K5 | transfer < 0.32 in every run at s ≤ 3e-3 | 0.80 | 30 of 210 at or above 0.32; max 0.470 | failed |
| K6 | ≥ 2 pockets at ¼ of leader at T = 36, primary | 0.80 | min 58 | held |
| K7 | arm B ×13: leader in top 3 strengths in ≥ 75% | 0.70 | 112/112 (104 rank 1, 8 rank 2) | held |
| K8 | arm B ×13: leader not the initial largest in ≥ 75% | 0.80 | 112/112 | held |
| K9 | I3 above median 7/7 and I4 below in ≥ 6/7 | 0.75 | I3 above 1/7, I4 below 7/7 | failed |

Brier 0.196 over nine, as reported. All 504 runs qualified.

## Reproduction with the full-vertex solver

I re-ran 18 of the 504 cases with the pinned runner's own `solve`, which keeps every channel node and solves the full system (fine clock), and compared the result with the saved endpoints. The cases were all 14 K9 runs (I3 and I4, primary conductance, ×13), the largest-share case (h1304, I4, s = 3e-2, ×1) and three others across the conductance range (h1301 I1 primary ×1, h1305 I2 s = 3e-4 ×13, h1302 I0 s = 4e-5 ×1).

- **Leader:** the same pocket at T = 36 and T = 90 in all 18.
- **Largest share:** differences at most 5.6 × 10⁻¹⁰.
- **Pocket volumes and pumped water:** every pocket within 2.7 × 10⁻⁷ and 6.6 × 10⁻⁸ of starting total water.
- **No transient dominance:** the largest share at any sample up to T = 90 was 21% (the max-share case) and at most 1.9% in the other 17.

So their reduced solver is the full system, as their method note claims, at least on these cases.

Script and numbers: `/tmp/claude-1000/s/634392976510/scratchpad/repro.py` and `repro.json` (scratch, not kept).

## Reading the two failures

**K5 (transfer).** 28 of the 30 misses are at pump ×1 and the primary conductance: all seven histories under I1, I3 and I4, six under I0, one under I2. At ×13 only two runs miss (both I3, max 0.326). At the slow pump, pockets fill slowly, so even the reduced exchange moves a substantial part of the leader's small gain. My reasoning ("exchange is slow at these conductances") held for the embryo-matched pump and failed for the published one. The fraction is relative to the leader's own gain, which is small at ×1 (shares 1–2%), so this does not mean exchange is selecting a cavity.

**K9 (position).** Under I3 at ×13, 175–200 pockets share the top strength (both cells outer), and 79–86% of those lie above the all-contact median in eccentricity. Yet the leader lies below it in 6/7. Among the equally strong pockets, the final volume rank-correlates with how strongly each is coupled through the network to weak pockets (Spearman 0.97–0.98 in all seven histories), and not with starting volume (−0.01 to 0.15) or with the pump's area factor. The leader is in the top 3% of that coupling in every history, and 28–33% of its gain came through its ports. Weak pockets stay small, so their Laplace pressure is higher and they drain into the strong pockets they touch. Under I3 the strong–weak boundary is the inner face of the outer layer, so the leader sits there, usually on a buried contact (5/7). Under I4 the strong pockets are themselves interior. Both rules therefore put the leader near the centre, and the forecast tested the location of the boundary, not the effect of outer pumping.

The protocol notes that I3 and I4 also differ in mean strength (here 0.77–0.82 against 0.43–0.48). That does not explain the K9 result: the stall cap brings total water to about 14.5× under both.

**The ×13 no-stall control** grows to 3,600–6,400× the starting water by T = 90. It was meant as an unbounded control, and nothing scored depends on it except K1, which uses pump ×1 only. It is a control on the law, not a candidate.

**Near-forced items.** K1 was close to a replication of my conductance ladder (disclosed in the build record). K8 follows almost automatically once strength varies by 30% and the size seed is 1%. K7 was nearly as forced: the leader was the single strongest pocket in 104 of 112 runs.

## What this adds

- With exchange in the embryo bracket, neither uniform nor unequal pumping gives one cavity in ten hours. The largest primary-conductance share is 3.5%.
- Unequal pumping does decide *which* pocket leads, almost always the strongest. It does not make that pocket dominant.
- Where strong and weak pumping regions meet, the strong pockets on the boundary collect water from the weak side. A rule that puts the weak cells inside places the leader on the inner face of the outer layer, next to the inner cells. That is roughly where the blastocoel first opens in embryos, but this is post hoc, was not a forecast, and was seen at 1–2% shares only.

## Not verified

- I reproduced 18 of 504 runs with the full-vertex solver, not all.
- I did not check `report.py`'s figure or the tables against the readouts beyond the forecast-relevant numbers.
- I did not re-run `check_solver.py`, `lsoda_check.py` or the reduction gate myself; the reduction gate passed in my own build checks.
