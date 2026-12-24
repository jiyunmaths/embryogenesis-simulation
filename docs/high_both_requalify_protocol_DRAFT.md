# Requalification of high-both-progenitor-v1 at tighter reference tolerances: DRAFT protocol

> **Superseded by registration, 22 November 2026:** `docs/high_both_requalify_protocol.json`, with runner
> `benchmarks/stage_response/high_both_requalify.py`, after the user's "Yes, defaults". Every open choice was taken at
> its default. The feasibility check (one abrupt batch, histories 0 and 1) printed "equal". Forecasts as in the table
> below, plus R1 and replication as registered. This draft is kept as the design record.

Claude session, 22 November 2026. **Draft: not registered, nothing built or run.** Proposed version name:
`high-both-requalify-v1`. It follows `high-both-progenitor-v1` (`docs/high_both_progenitor_assessment.md`), which
failed one of 13 gates. Precedent: `dose-duration-requalify-v1` (`docs/dose_duration_requalify_protocol.json`).

## Why this study, and what it can and cannot show

**The failure.** v1 failed one gate. In the noise-off gain τ 50 reference, the maximum normalised difference
between BDF and Radau (rtol 1e-9, atol 1e-11, max_step 1) was 1.38e-6, against a limit of 1e-6.
- The other four references were at 0.9–1.3e-8.
- The other 12 gates passed, including Euler against BDF (2.9e-4 against a limit of 2e-3).
- A post hoc diagnostic, run after the outcomes, found the following:
  - the difference exceeds 1e-7 only between t = 324 and 403, while cell 2 commits from coactive to N band;
  - against a tight Radau solve (rtol 1e-12, which agrees with DOP853 to 4e-11), BDF at rtol 1e-9 was off by
    1.38e-6, and Radau at rtol 1e-9 by 3.6e-10.

**Why this study is narrower than the precedent.** In v1, every item comes from the noisy Euler–Maruyama batches.
The solver tolerance enters only the five noise-off references, which check that the Euler integrator matches an
accurate solution. Re-running the noisy batches with their registered seeds should reproduce v1 exactly. So the
only question this study can settle is whether v1's numerical checks pass when the references are solved accurately
enough for the registered 1e-6 gate.

**What it can show:**
- whether every v1 gate passes with accurate references;
- that the noisy batches replicate v1 bit for bit, which would make v1's item outcomes qualified.

**What it cannot show:**
- **It is not a blind test of anything.** All of v1's outcomes are known: S1, H4 and H5 hold; H1, H2, H3, H3b and
  H6 fail; H6 misses by a narrow margin (GATA6 side 73% against 75%); and so on.
- Exact replication means the item outcomes are predetermined. A qualified result would qualify v1's numbers. It
  would not independently confirm them, and it would not change any item from fail to hold.

**Not done, deliberately:**
- **The gates stay as they are.** The 1e-6 solver limit is not loosened, there is no exemption for commitment
  transitions, and the Euler–BDF limit stays at 2e-3. Changing a gate after it failed would be a rescue.
- **The item rules and thresholds carry over unchanged:** HB cutoff 0.8, H1–H6 wording, the 75% and 50%
  thresholds, and H6's threshold, even though H6 missed narrowly.
- **No new arms, τ values, histories or seeds.**

## Design

- **Everything identical to v1** (`docs/high_both_progenitor_protocol.json`, `part_S`, `part_H`): model, start,
  arms, seeds, noise law, timesteps, horizon, classes, operations, the 21 noisy batches of 24 histories, and Part S.
- **The only change: reference solver tolerances rtol 1e-12, atol 1e-14** (were 1e-9 and 1e-11). max_step 1 and the
  five reference cases are unchanged: sync τ 50, sync τ 200, async τ 50, wide τ 50, gain τ 50.
- **Runner:** a new module, `benchmarks/stage_response/high_both_requalify.py`. It imports v1's runner unchanged
  (that file is pinned and is not edited). It adds a copy of `reference` with the tolerances as the only difference
  (tested to match v1's `reference` at v1's tolerances), and a replication check against v1's outputs. Gates, items
  and Part S come from v1's own functions. Its run mode refuses to start without its registered protocol.

## Gates

- **All 13 of v1's gates, with the same limits**, recomputed on this run. reference_solver is computed from the
  tighter references; reference_endpoint compares both Euler levels against the tighter BDF.
- **Added: replication.** In every one of the 21 batches, the case arrays (classes and G, N at every sample, both
  levels) and each row's per-level values are bitwise equal to high-both-progenitor-v1's. Each v1 case file is
  checked against a SHA-256 recorded at registration, so v1's outputs must also be unchanged.
- Before registration, a short feasibility check would rerun one small v1 batch (abrupt, 2 histories) and compare it
  bitwise with v1's file. It would print only "equal" or "not equal" (open choice 3).

## Interpretation, fixed before outcomes

- **S1, H1–H6:** exactly v1's wording and rules (`interpretation_fixed_before_outcomes`), computed by v1's `items`
  and `part_s`.
- **R1, v1 reproduced:** every item's `holds` and its reported values are identical to v1's, at both levels, and
  Part S is identical.
- **R2, the v1 failure was a BDF tolerance error:** this run's largest BDF–Radau difference is ≤ 1e-6 and
  ≤ 0.1 × v1's 1.38e-6.
- **Reading:** if the study qualifies, v1's item outcomes count as qualified outcomes of a numerically checked study,
  labelled "qualified by requalification; not blind". If it fails, both studies stay unqualified, with no further
  requalification of the same failure.

## Draft forecasts (to be fixed at registration; not blind, see above)

| Item | p | Reasoning |
|---|---:|---|
| all gates pass (qualifies) | 0.90 | BDF error should scale with rtol (about 1e-9 expected). Risks: BDF at rtol 1e-12 failing or stalling during transitions; non-bitwise replication |
| replication gate | 0.93 | Same machine and pinned numpy/scipy; per-(history, cell) seeded streams; batches independent of worker order (tested in v1) |
| R1 v1 reproduced | 0.93 | Follows from exact replication |
| R2 largest pair ≤ 1.38e-7 | 0.85 | Radau already at 3.6e-10 of a tight solve at rtol 1e-9 |
| S1 | 0.98 | v1 held |
| H1 | 0.02 | v1 failed |
| H2 | 0.02 | v1 failed |
| H3 | 0.02 | v1 failed |
| H3b | 0.02 | v1 failed |
| H4 | 0.98 | v1 held |
| H5 | 0.98 | v1 held |
| H6 | 0.02 | v1 failed (narrowly, but replication is exact) |

## Open choices (defaults in bold)

1. **Tolerances: rtol 1e-12, atol 1e-14** (as in the precedent). The alternative, 1e-11 and 1e-13, is cheaper but
   leaves less margin.
2. **Scope: full rerun with the replication gate** (about 4.1 CPU h, about 70 min wall on 4 workers, plus the
   references). The alternative reruns only the five references and reuses v1's noisy outputs, checked by hash. That
   takes minutes, but it leans entirely on v1's files and does not test that the runner reproduces them.
3. **Feasibility: run the one-batch bitwise check before registration**, printing only equal or not equal, and
   disclose it. Without it, a replication failure would be found only in the run.
4. **Reference cases: the five as in v1.** The alternative adds τ 200 references for async, wide and gain, which v1
   did not check. It would be a stricter gate than v1's, so it is not a pure requalification.

## Pre-registration disclosures (draft)

- Every outcome of high-both-progenitor-v1 is known, including its gate values and the post hoc diagnostic above.
- That post hoc diagnostic ran Radau and DOP853 at rtol 1e-12 on the gain τ 50 reference. BDF at rtol 1e-12 has not
  been run on any case.
- While drafting I read v1's wall and CPU times (69 min, 4.1 h) and its case-file sizes (21 files, 179 MB). Nothing
  new has been integrated.

## Resources (expected)

CPU only, nice 19, 4 workers, OMP, OpenBLAS and MKL threads 1, no GPU. About 4.3 CPU h and about 75 min wall with
the default scope; timeout 4 h. Output:
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/high-both-requalify-v1`.

## Stop

One run. No change to tolerances, rules, gates or criteria after any outcome.
