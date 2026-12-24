# Whole-generation formation pilot: interrupted at 61 cells

Reviewed 4 November 2026. **The 32-to-64 experiment is not qualified.**
The service failed during a GPU allocation at the next birth, rather than
completing with a negative biological outcome. The registered
[protocol](whole_generation_formation.md) and
[launch record](whole_generation_formation_launch.json) remain unchanged.
Evidence and reconstruction are saved in the
[read-only review](../archive/study-reviews/2026-11-04-whole-generation/review.json)
and its [script](../archive/study-reviews/2026-11-04-whole-generation/review.py).

## Completion and numerical acceptance

The coordinator stopped at **12:07:35 EST**, after **4 h 17 min 39 s**.
Two of four GPU paths and eight of sixteen CPU chemistry references completed.
Both completed paths belong to the no-division control. Their branch audit and
exact reproduction of the original trajectories passed. The fine division
path stopped at t=20.30015625, with **29 of 32 scheduled new births completed**;
the tissue had reached **61 completed cells**. The refined division path never
started. No overall assessment or accepted division result was produced.

| Evidence | Status |
| --- | --- |
| Source validation and exact original continuation | Passed at both clocks |
| No-division paths through t=24 | Both passed; endpoint 16 N-high / 16 G-high |
| No-division chemistry references and solver comparisons | 8 references and 12 comparisons passed |
| No-division individual-cell timestep comparison | Passed; maximum log discrepancy 0.009642, below 0.01 |
| Fine division path and whole 32-to-64 wave | Interrupted before completion |
| Refined division path | Not run |
| Division chemistry references and solver comparisons | Not run: 8 references and 12 comparisons missing |
| Serial division checkpoint/original-force probes | Not run; scheduled after trajectory completion |
| Complete delayed daughter outcomes and division audit | Missing |

The saved-data review verifies **213 pinned artifacts (5.54 GB)** and reconstructs both
completed control paths and their timestep comparison. For the partial division
path it reclassifies the saved raw concentrations, checks amount/concentration
consistency, budgets, connected conservative transport, graph spectra and
Moran statistics, and checks all sixty completed birth maps, including the
original thirty-one. Passing those checks does not replace the missing
reference integrations, second clock, complete generation or late observations.
The replication unit remains **one reused developmental history, 1203**.

## Failure and its implications

The primary error is `torch.OutOfMemoryError` in
`DevelopmentGpu._allocate`, while allocating the updated phase-field buffer
inside the attempted **61-to-62 birth**. The request was 410 MiB, with
273.19 MiB device memory free. PyTorch reported 7.66 GiB allocated and
2.80 GiB reserved but unallocated. This is consistent with allocator pressure
and fragmentation during repeated births; the precise contribution requires
a measured allocation/replay test.

The error handler then attempted to checkpoint the interrupted object and
received `ValueError: Missing living addresses`. The base birth operation had
already changed mechanical IDs/fields, while the regulatory adapter had not
finished updating its matching state. This second error does not explain the
initial stop. No `failure.npz` was produced, and the partially mutated object
must not be used as a restart state.

The synthetic preflight did complete a 63-to-64 birth and eight steps, at
8.943 GB peak allocated memory. It tested a fresh allocator and one synthetic
birth, rather than the allocation history of a full asynchronous wave. Its
success therefore did not establish production capacity under repeated births.
Keep that preflight result and this coverage limitation together.

## What the partial observations suggest

The last saved observation is t=20.25, with 61 cells and three active furrows.
Primary-threshold counts are **24 N-high, 32 G-high and 5 intermediate**;
SD(log N) is 1.6373. These are chemical expression profiles, not established
cell identities.

| Profile thresholds | First sustained coexistence | One-unit persistence confirmed | New births in that interval |
| --- | ---: | ---: | ---: |
| Loose: 0.25 / 0.75 | 17.25 | 18.30 | 10 |
| Primary: 0.20 / 0.80 | 17.55 | 18.60 | 10 |
| Strict: 0.15 / 0.85 | 18.00 | 19.05 | 11 |

At all three thresholds, the onset and confirmation observations lie inside
active cytokinesis, before the last completed birth. Primary timing matches
the no-division control. This is encouraging evidence that formation can
overlap a broad division wave on the fine path, but **not an accepted
whole-generation finding**: timing and daughter outcomes still need the
registered second clock and chemistry/restart checks.

At t=20.25 the axis ratio is 1.08054, **5.88% lower** than the matched
no-division control's 1.14801. Moran's I excluding sisters is +0.22907,
versus -0.06572 in that control. The tissue is rounder by this axis measure;
neither an emerging axis nor sorting is established. These are incomplete,
single-clock observations at different cell counts, without the registered
late outcome or an accepted paired division comparison. No inheritance rate
or autonomous identity conclusion is accepted from this interrupted path.

## Recovery prerequisite

The newest saved complete-state candidate is **`count56.npz`**, at
**t=19.700390625, 56 cells**, with 55 total completed births. It is newer
than `latest.npz` at t=19.2 with 50 cells. CPU decoding checks its regulatory
schema, amounts/corrections/budgets, native geometry history, clocks and IDs;
stored fields and metadata match the saved live-state fingerprints.
**GPU restoration, eight-step exact replay and the original-force probe
remain unperformed**, so this is an intact candidate, not yet a qualified
recovery checkpoint.

The next priority is to measure and reduce birth-allocation memory pressure,
then validate actual-state recovery and the repeated 56-to-64 birth sequence
with the existing equations, precision, clocks and gates. Preserve the failed
run and the accepted no-division controls. Only after that prerequisite should
the missing division trajectories, references and audits be completed. Do not
infer a biological failure, relax the generation requirement or select only
successful families. This review changes no simulation code and launches no
recovery run.
