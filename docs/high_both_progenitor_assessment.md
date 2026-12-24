# high-both-progenitor-v1: assessment

> **Requalified 23 November 2026** by `high-both-requalify-v1` (`docs/high_both_requalify_assessment.md`). All 14
> gates passed with reference rtol 1e-12, and the noisy batches replicated bit for bit. The outcomes below now count as
> qualified, labelled "qualified by requalification; not blind". The original verdict is kept below unchanged.

Run 22 November 2026, 18:52–20:02 (wall 69 min, CPU 4.1 h; 4 workers, nice 19, no GPU), after the user's go-ahead "Yes, run it". Pins checked before launch (38 files, 0 changed). Protocol: `docs/high_both_progenitor_protocol.json`. Output: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/high-both-progenitor-v1/` (`result.json`, `score.txt`). Scored with the pinned scorer `archive/study-launches/2026-11-22-high-both-progenitor/design/score_high_both.py`. One run; nothing rescued or rerun.

## Verdict: unqualified (1 of 13 gates failed)

| Gate | Value | Limit | Pass |
|---|---|---|---|
| reference_solver (BDF vs Radau) | 1.38e-6 (gain, tau 50) | 1e-6 | **no** |
| reference_endpoint (Euler vs BDF) | 2.9e-4 | 2e-3 | yes |
| budget | 1.07e-11 | 1e-10 | yes |
| projection hits / rate | 0.0073 / 2.3e-4 | 0.05 / 0.005 | yes |
| fine/coarse end fractions, noise-end fractions | 0.013, 0.013 | 0.03 | yes |
| fine/coarse mean G, N | 0.0049 | 0.03 | yes |
| replay identity, constant last 100, start, complete | — | — | yes |

The other four references had BDF vs Radau differences of 0.9–1.3e-8. Under the registered rule the study is unqualified, and the items below are reported as unqualified outcomes.

**Post hoc diagnostic (after outcomes; does not change the verdict).** Script: `archive/study-launches/2026-11-22-high-both-requalify/design/posthoc_gain_ref_v1.py`. Follow-up registered as `high-both-requalify-v1` (`docs/high_both_requalify_protocol.json`). The largest difference is at t = 332 in cell 2's R, while that cell moves from coactive to N band. The difference exceeds 1e-7 only between t = 324 and 403. Against a tight Radau solve (rtol 1e-12, which agrees with DOP853 to 4e-11), BDF at rtol 1e-9 is off by 1.38e-6, while Radau at rtol 1e-9 is off by only 3.6e-10. So the failure is a BDF tolerance error during a fast commitment transition. It is about 200 times smaller than the Euler error the endpoint gate accepts. The gate was set before outcomes, and the verdict stands.

## Items (fine level; coarse agrees on every item)

| Item | Result | Holds | Forecast |
|---|---|---|---|
| S1 latent separation | latent AUC 1.0 (min) in all 133 populations | yes | 0.85 |
| H1 HB robust (sync, A = 0.6) | min HB fraction 0.125 (needed ≥ 0.75 in every population) | no | 0.05 |
| H2 ordering in HB phase (A = 0.7) | 39.6% of populations with ρ > −0.5 (needed 75%); mean ρ −0.515 | no | 0.40 |
| H3 coexistence, wide vs sync | wide 31%, sync 0% (needed wide ≥ 50%, sync < 10%) | no | 0.25 |
| H3b coexistence, async CV 0.30 | 0% | no | 0.03 |
| H4 both lineages form | 100% of shams in each of sync, async, wide, gain | yes | 0.75 |
| H5 compensation, async | remove_N2 85%, remove_G2 81% of 48 evaluable (needed 75%) | yes | 0.40 |
| H6 compensation, wide | remove_N2 77%, remove_G2 73% of 48 evaluable | no (G2 short) | 0.35 |
| gates pass | — | no | 0.85 |

Brier 0.168 over nine entries. The largest penalties were gates (0.72), H5 (0.36), H2 (0.16) and H6 (0.12). No treated run had a t_op different from its sham's. At the coarse level, t_op differed from the fine level in 1.4% of runs.

## Readouts (reported, not scored)

- **Part S, noisy AUCs** (medians over populations). With the unit map, data-log noise SD 0.3 gives AUC(N band > C on N) 0.81 and AUC(G band > C on G) 0.84; SD 0.6 gives 0.68 and 0.69. The already-seen littermate values, 0.63 and 0.74, fall between those noise levels. With the anchor map, GATA6 is much more sensitive (G > C 0.64 at SD 0.3) than NANOG (0.89). Coactive cells stay fully above low-class cells (≥ 0.99) at every noise level.
- **HB-phase levels** (sync, A = 0.6): median N/ref 0.79 (quartiles 0.71–0.88), G/ref 0.93 (0.84–1.03). NANOG sits around the 0.8 cutoff, as the design-stage cap near 0.83 predicted, which is why H1 failed.
- **High-both cells alongside committed cells** (any sample with ≥ 2 HB and ≥ 2 committed cells): wide 81% of shams; sync, async and gain 0%.
- **First lineage to commit**: N in sync 48/48, async 46/48 and gain 45/48; in wide, G 34/48 and N 14/48.

## Correction, 23 November 2026 (post hoc; no registered verdict changes)

- **Overlap noise range was wrong.** The readout and reading say the littermate AUCs (NANOG 0.63, GATA6 0.74) fall between the SD 0.3 and 0.6 results. Under the unit map, GATA6 does (0.84 to 0.69), but NANOG does not: 0.63 is below the SD 0.6 median of 0.68 (5th percentile across populations 0.63). Under the anchor map, GATA6 0.74 lies between SD 0.1 (0.85) and 0.3 (0.64), while NANOG 0.63 is below SD 0.6 (0.74). So no tested shared SD matches both markers. Marker-specific SDs were not tested.
- **The comparison is not like for like.** Data classes were assigned after measurement noise (k-means); model classes were assigned before noise was added. Latent AUC 1.0 is also close to forced by the class definitions. S1 therefore does not show that the data's overlap needs a high-both state or a particular noise level.
- **H6 missed by one observation:** 35/48 for remove_G2, where 36/48 was needed. The 48 are 24 histories at two tau values, so they are not independent. H5 (39/48) and H6 are not shown to differ. The statement that compensation "falls just short" under wide release should not be read as a release effect.
- **Directional specificity** (saved data): the opposite class gained cells in 0/48, 0/48 (async), 2/48 and 0/48 (wide, N2 and G2 removal). Paired mean changes were about +1 in the lost class and -1 in the opposite class, so one cell typically switches outcome. No neutral-removal control was run.
- **Time scale:** kdg = kdn = 1, so one model unit is one GATA6 or NANOG lifetime. The first population with 2 N-band and 2 G-band cells appears at a median of 115 (gain, tau 50) to 989 (wide, tau 200) lifetimes. No clock is calibrated, but unless the lifetimes are minutes long this exceeds a decision lasting one or two days.

## Reading (by the registered interpretation, qualified only by the failed solver gate)

- **S1 holds.** Cell-to-cell differences in ERK gain alone do not make coactive cells overlap lineage-high cells in rank. Overlap like the data's needs measurement-scale noise (data-log SD about 0.3–0.6 under the unit map), or something else not modelled.
- **H1 fails, as forecast.** On the pool-coupled branch, the high-both phase is marginal in NANOG.
- **H3 fails in both forms.** Spreading release over the whole commitment window lets high-both cells sit alongside committed cells for some time in most wide-arm populations (81%). But at the first sample with 2 N-band and 2 G-band cells, ≥ 2 high-both cells remain in only 31%. Synchronous or modestly staggered release gives no coexistence at all.
- **Release timing reverses which lineage commits first.** With wide release, GATA6-high cells usually commit first; otherwise NANOG-high cells do. This is descriptive and was not scored.
- **H4 holds.** The drive pre-phase does not stop either lineage forming.
- **Compensation.** It holds in the async arm (H5). In the wide arm it falls just short (H6: G-band 73% against the 75% threshold). Uncommitted cells do compensate for removed committed cells at the decision itself, in most histories under both release schemes.

## Limits

Phenomenological drive, 16 cells, mean-field pool, uncalibrated Ω, every population starting high-both. Part S, H2 and H3 relate only descriptively to already-seen data. No held-out Saiz data, reserved NG-1/3 arrays or quarantined NG-6 were opened.
