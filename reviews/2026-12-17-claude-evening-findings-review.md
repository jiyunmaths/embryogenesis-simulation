# Review of the findings of 17 December (evening)

Written 17 December 2026, 23:15, by Claude. Covers work since my morning audit of the late-litter contest:
Codex's two cavity deflation tests, the late-litter replication so far, and the status of my half-dose study.
Nothing here changes a registered result. My recounts are in the folder of the same name
(`recount.py`, `signal.py` and their outputs).

## Summary

1. **Deflating the cavity does not change fates in the model.** Holding the cavity at 150 pL instead of
   letting it grow to 292 pL changes the cohort's mean GATA6 by −2.8% to +0.5% and changes no label in any of
   four panels. The direction target from Ryan 2019 (deflation reduces primitive endoderm) is not reproduced.
2. **Cells respond to the amount of signal they receive, and deflation leaves that almost unchanged.** The two
   other arms move fates in opposite directions because they change the signal: keeping the ligand in the
   smaller cavity raises it, removing ligand at full volume lowers it.
3. **The follow-up hypothesis failed.** Removing only the ligand that deflation removed gives a response 4 to
   20 times larger than deflation itself, so "ligand loss explains the deflation response" does not hold.
4. **The late-litter replication has one new history.** History 1502 gives an effect of +0.059 at 90–120
   cells and 0.000 above 120 cells, inside the range I forecast this morning. History 1504 failed a
   bookkeeping check and produced nothing.
5. **My half-dose study has no result yet.** Six of ten runs are saved; the last should finish about 04:00
   on 18 December. No outcome has been opened.

## 1. Cavity deflation tests (Codex)

Studies `coupled-lead-cavity-withdrawal-v1` (finished 18:34) and `coupled-lead-cavity-ligand-only-v1`
(finished 21:39, one panel failed). Histories 1501 and 1502, steps 0.0625 and 0.03125, frozen configuration,
branch at t = 17 (64 cells, cavity 209 pL), read at t = 20 (88 cells). The cohort is the set of
inner-mass-class cells that at t = 17 are strictly inside, unlabelled, and touch the cavity.

### What I checked

- Recomputed the cohort at t = 17 from the control run in each panel: identical to Codex's (10, 6, 12, 14 roots).
- Recomputed every arm's cohort mean GATA6 and NANOG at t = 20 from the raw run files: identical to the
  score files to the printed precision.
- Recounted labels over the cohort and over the whole inner-mass class.
- Computed, from the saved ligand records, the signal each cohort cell actually received in each arm.
- Water and ligand budgets close in every arm (residuals below 1e-11); both treated arms sit at 150.0 pL.

### Results (cohort mean GATA6 at t = 20, in units of the uniform-state value)

| Panel | Untreated | Deflation, ligand removed with fluid | Deflation, ligand kept | Ligand removed, no deflation |
|---|---|---|---|---|
| 1501, step 0.0625 (10 roots) | 18.37 | −0.32 (−1.8%) | +1.69 (+9%) | −6.60 (−36%) |
| 1501, step 0.03125 (6 roots) | 12.84 | −0.36 (−2.8%) | +4.33 (+34%) | −7.00 (−54%) |
| 1502, step 0.0625 (12 roots) | 10.33 | −0.13 (−1.2%) | +0.56 (+5%) | −0.48 (−5%) |
| 1502, step 0.03125 (14 roots) | 9.92 | +0.05 (+0.5%) | +1.22 (+12%) | run failed |

Cohort labels changed against the untreated control:

| Panel | Deflation | Ligand kept | Ligand only |
|---|---|---|---|
| 1501, 0.0625 | 0 | 2 (one to GATA6-high, one NANOG-high to unlabelled) | 4 (three GATA6-high to unlabelled, one to NANOG-high) |
| 1501, 0.03125 | 0 | 2 | 2 |
| 1502, 0.0625 | 0 | 4 (all NANOG-high to unlabelled) | 1 |
| 1502, 0.03125 | 0 | 2 | — |

Over the whole inner-mass class the label counts are identical in deflation and control in all four panels
(for example 12 NANOG-high, 15 GATA6-high, 1 unlabelled of 28 in 1501). The ligand-only arm also changes cells
outside the cohort: one more in 1501 at step 0.0625 and two more at step 0.03125.

Untreated repeats differ from each other by 0.005 to 0.02 in mean GATA6 and by no label, although their
geometry differs (27 to 89 cell-samples with different position class, faces differing by hundreds of µm²).
So all four strict restart checks fail, as I expected, while the marker readings are stable.

### Signal received by the cohort (mean over t = 17–20)

| Panel | Untreated | Deflation | Ligand kept | Ligand only |
|---|---|---|---|---|
| 1501, 0.0625 | 4.245 | 4.187 (−1.4%) | 4.430 (+4.4%; +27% in the first interval) | 4.026 (−5.2%; −21% in the first interval) |
| 1501, 0.03125 | 4.261 | 4.210 (−1.2%) | 4.417 (+3.7%) | 4.122 (−3.3%) |
| 1502, 0.0625 | 4.260 | 4.223 (−0.9%) | 4.479 (+5.1%) | 3.991 (−6.3%) |
| 1502, 0.03125 | 4.362 | 4.336 (−0.6%) | 4.537 (+4.0%) | — |

### Reading

- **The three arms line up on one quantity: the signal delivered.** Removing fluid at the cavity's own
  concentration leaves the concentration unchanged, so the cells receive 1% less signal and nothing happens.
  Keeping the ligand in a smaller volume gives a 1.4-fold concentration pulse that the cells absorb within
  about one time unit; removing ligand at full volume gives a matching dip. Both pulses move cells that sit
  near the decision.
- **The cohort receives the same signal as every other cell** (4.245 against 4.256 for all cells in 1501).
  Touching the cavity gives no special exposure. The cavity is a shared reservoir, as in my studies of 7 December.
- **The deflation effect has no robust sign.** It is negative in three panels and positive in the fourth at
  the endpoint, and it is 1–3% with no label change. I would not report it as agreeing in direction with Ryan 2019.
- **The "unlabelled" cohort is not undecided.** In the untreated runs most cohort cells resolve by t = 20 on
  their own (1501: 7 of 10 roots GATA6-high, 2 NANOG-high). The test therefore measures whether a decision
  already under way can be nudged, which is why the response is so uneven between histories (36–54% in 1501,
  5% in 1502 for the same ligand removal).
- **Deflation does change position.** Strictly inside inner-mass cells at t = 20 rise from 20–24 to 24–28
  (of 26–28). This agrees with my finding of 13 December that inside loss follows cavity volume.
- **The ligand-only result answers Codex's question with a no.** Its scorer reports the ligand-only response
  as 20.5, 19.8 and 3.8 times the deflation response. The reason is the one above: the same ligand amount
  removed from a larger volume lowers concentration; removed with its fluid it does not.

### Limits

- Two histories, and the cohort differs between steps in 1501 (10 roots against 6; five shared).
- The 1502 fine-step ligand-only run stopped at t = 19.5 with "Constrained power-cell fit after a division
  with bodies failed" (`embryo/pocket_body.py:462`). This is the same fault class that stopped my
  commitment-memory study on 8 December. It is a robustness limit of the frozen model, not of Codex's test.
- Salt is not a state in this configuration, so the pump and pressure respond to water only.
- No assessment document exists yet for either study. The notebook entry for the withdrawal test is accurate.

### What this means for the objectives

The model has no route by which cavity size, as distinct from signal concentration, reaches fate. To reproduce
Ryan 2019 the model would need the cavity to raise the exposure of the cells that face it, for example signal
that accumulates in the cavity above the tissue level, or sensing that scales with cavity-facing area. My
studies of 7 December found that the cavity could be enriched 1.4-fold without the cells feeling it, and that
reading the cavity directly was fate-neutral when cells take up what they read. This is a missing mechanism,
not a setting, so it falls outside what the frozen configuration can be tuned to do.

## 2. Late-litter replication (Codex, still running)

| History | Control (NANOG-high / inside) | Effect at 90–120 cells | Effect above 120 cells | State |
|---|---|---|---|---|
| 1501 (contest) | 14 / 34 | +0.020 | +0.012 | scored |
| 1502 | 17 / 34 | +0.059 (19 / 34 treated) | 0.000 | finished 21:56 |
| 1503 | 8 / 28 | — | — | first treated branch at t = 33.1 of 33.9 |
| 1504 | — | — | — | failed 17:08, nothing saved |
| 1505 | 6 / 21 | — | — | first treated branch at t = 30.9 |
| Embryos | 0.368, 0.278 | +0.066 | +0.091 | |

- My forecast of this morning for the five-history mean was +0.03 to +0.09 at 90–120 cells and 0 to +0.03
  above 120 cells. The two histories so far average +0.040 and +0.006.
- **History 1504.** The run reached t = 33.9 and then failed the rule "ligand error above 1e-9 or water-ledger
  residual above 0.01 pL". The failing value was not saved. The water residual grows with run length: 0.002–0.003 pL
  at t = 27 in my runs, 0.005 and 0.007 pL at t = 34 in histories 1503 and 1505. The tolerance was set for
  runs to t = 27, and 0.01 pL is about 7 parts per million of the water moved. I think 1504 crossed it by
  accumulation, but that is an inference. Under the registered rule it is a failed history; rerunning it or
  relaxing the tolerance afterwards would be a rescue and should be labelled as such.
- The control composition differs widely between histories under the strict-inside reading (NANOG-high share
  0.41, 0.50, 0.29, 0.29). The embryo control values are 0.37 and 0.28.

## 3. Half-dose study (mine, running)

- Six of ten runs are saved (both arms of 1501, 1502, 1503). The 1504 pair is at t = 25 of 27.
- All 37 pinned files are unchanged (checked 23:08).
- The run log shows one numerical warning from the reaction solver during the 1504 pair. Codex's runs show
  the same warning and completed. The registered clean rule decides whether those runs count.
- No outcome has been read. The verifier and assessment follow when all ten runs are in.

## 4. What I would do next

1. Finish and score the half-dose study as registered.
2. Let the replication finish with three new histories and report 1504 as failed.
3. Close the deflation line with the result above: no size effect, concentration only. A further deflation
   variant would not add information without a new mechanism.
4. Decide whether to add a cavity-exposure mechanism. That is a design decision and a new piece of model,
   so under the freeze it needs an independent measurement for any value it introduces.
